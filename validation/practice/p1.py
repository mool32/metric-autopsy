"""P1: the engine on real cases whose answer is known (validation/practice/plan_p1.md).

Subcommands:
  cards      the 25 cards, as JSON (the workflow's matrix)
  extract    (v1's selection environment) OneK1K's cells of the cards' cell types from the CELLxGENE Census (release
             2025-11-08), every gene, the donors W3's DNA call names, at least 50 and at most 200 cells per donor: one
             npz and one obs table per cell type
  run        (the engine of 5a89f98 installed apart) one card: (a) the test over cells, (d) the engine, (b) the test over
             donors at the engine's effective SESOI; its JSON and the engine's full report
  report     every card's calls scored against the known answers, and the plan's reading
  synthetic  the whole path on a fabricated dataset (SYNTHETIC: the dry run)

The analyses are level B's (validation/level_b/runs.py): `comparators.py` for (a) and (b), `run_autopsy` for (d).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import sys
import time
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "prereg_v2"))
import comparators as C  # noqa: E402  engine-independent: numpy and num only
import exchange as E  # noqa: E402

RELEASE = "2025-11-08"
DATASET = "3faad104-2ab8-4434-816d-474d8d2641db"
ENGINE_VERSION = "0.4.0.dev0"
# The wrap-up (2026-12-21) named the same engine 0.4.0 and changed only its version string (WRAPUP.md; JOURNAL P1-4).
ENGINE_VERSIONS = (ENGINE_VERSION, "0.4.0")
TYPES = {"mono": "CD14-positive monocyte", "nk": "natural killer cell",
         "cd4": "naive thymus-derived CD4-positive, alpha-beta T cell"}
MIN_CELLS, CAP = 50, 200
LOY_AT, NO_LOY_AT = 0.10, 0.02
SESOI, N_PERM, N_PERM_CELLS = 0.1, 1000, 999
SPLITS = (1, 2, 3)
KEY = 20261213
PAIR = ("RPS4Y1", "DDX3Y")
CALL_DETECT = "effect"


# --------------------------------------------------------------------------- #
# the cards (plan_p1.md, "The cards")
# --------------------------------------------------------------------------- #
def cards() -> list[dict]:
    pos = [
        dict(id="P1a", kind="pair", genes=list(PAIR), metric="mi_3bin", type="mono", groups=["none", "loy"],
             direction="increase", truth="detect"),
        dict(id="P1b", kind="pair", genes=list(PAIR), metric="norm_pearson", type="mono", groups=["none", "loy"],
             direction="increase", truth="blind"),
        *[dict(id=f"P2_{t}", kind="marker", genes=["RPS4Y1"], metric="marker_log1p_cp10k", type=t,
               groups=["none", "loy"], direction="decrease", truth="detect") for t in ("mono", "nk", "cd4")],
        dict(id="P3a", kind="marker", genes=["XIST"], metric="marker_log1p_cp10k", type="mono",
             groups=["men", "women"], direction="increase", truth="detect"),
        dict(id="P3b", kind="marker", genes=["RPS4Y1"], metric="marker_log1p_cp10k", type="mono",
             groups=["men", "women"], direction="decrease", truth="detect"),
    ]
    by_id = {c["id"]: c for c in pos}
    nulls = []
    for s in SPLITS:
        for base in ("P1a", "P1b", "P2_mono", "P2_nk", "P2_cd4"):
            c = dict(by_id[base], id=f"N1_s{s}_{base}", groups=["half1", "half2"], truth="null", split=s,
                     split_of="none", base=base)
            nulls.append(c)
        nulls.append(dict(by_id["P3a"], id=f"N2_s{s}_P3a", groups=["half1", "half2"], truth="null", split=s,
                          split_of="women", base="P3a"))
    return pos + nulls


# --------------------------------------------------------------------------- #
# the donors: W3's DNA call and the Census's sex
# --------------------------------------------------------------------------- #
def dna_table(samples: pd.DataFrame) -> pd.DataFrame:
    """Each individual's primary genotype sample: f_DNA, male by DNA, mLRR-Y, GEO's gender."""
    s = samples.copy()
    s["primary"] = s["primary"].astype(str).str.lower().isin(["true", "1"])
    s = s[s["primary"] & (s["individual"].astype(str) != "")]
    s["male_by_dna"] = s["male_by_dna"].astype(str).str.lower().isin(["true", "1"])
    s["f_dna"] = pd.to_numeric(s["f_dna"], errors="coerce")
    s["mlrr_y"] = pd.to_numeric(s["mlrr_y"], errors="coerce")
    return s.set_index(s["individual"].astype(str))[["f_dna", "male_by_dna", "mlrr_y", "gender"]]


def roles(donor_sex: dict, dna: pd.DataFrame) -> dict:
    """Each donor's role: 'loy', 'none' or 'between' for a man whose Census sex, GEO gender and DNA agree (his f_DNA at
    >= 0.10, <= 0.02 or between); 'woman' for a woman whose three agree; '' otherwise."""
    out = {}
    for d, sex in donor_sex.items():
        if d not in dna.index:
            out[d] = ""
            continue
        r = dna.loc[d]
        if sex == "male" and r["gender"] == "Male" and bool(r["male_by_dna"]) and np.isfinite(r["f_dna"]):
            f = float(r["f_dna"])
            out[d] = "loy" if f >= LOY_AT else "none" if f <= NO_LOY_AT else "between"
        elif sex == "female" and r["gender"] == "Female" and (not bool(r["male_by_dna"])) and \
                np.isfinite(r["mlrr_y"]) and float(r["mlrr_y"]) < -1:
            out[d] = "woman"
        else:
            out[d] = ""
    return out


def split(donors: list, s: int) -> dict:
    """A random half of `donors` (sorted) by the key (KEY, s): {donor: 'half1' | 'half2'}."""
    donors = sorted(donors)
    perm = np.random.default_rng([KEY, int(s)]).permutation(len(donors))
    first = {donors[i] for i in perm[: len(donors) // 2]}
    return {d: "half1" if d in first else "half2" for d in donors}


def card_groups(card: dict, obs: pd.DataFrame) -> dict:
    """The card's donors and their group: {donor: group}."""
    role = obs.groupby("donor")["role"].first().to_dict()
    g0, g1 = card["groups"]
    if card["truth"] == "null":
        pool = [d for d, r in role.items() if r == ("none" if card["split_of"] == "none" else "woman")]
        return split(pool, card["split"])
    if (g0, g1) == ("none", "loy"):
        return {d: r for d, r in role.items() if r in ("none", "loy")}
    if (g0, g1) == ("men", "women"):
        return {d: ("women" if r == "woman" else "men") for d, r in role.items() if r in ("loy", "none", "between", "woman")}
    raise ValueError(f"no rule for the groups {card['groups']}")


def cap_cells(obs: pd.DataFrame, key: str) -> np.ndarray:
    """The rows kept: each donor's cells if at least MIN_CELLS, at most CAP of them drawn by the key (KEY, key, donor)."""
    keep = []
    for d, idx in obs.groupby("donor").indices.items():
        if len(idx) < MIN_CELLS:
            continue
        if len(idx) > CAP:
            seed = int.from_bytes(hashlib.sha256(f"{KEY}|{key}|{d}".encode()).digest()[:8], "little")
            idx = np.sort(np.random.default_rng(seed).choice(idx, CAP, replace=False))
        keep.append(np.sort(idx))
    return np.sort(np.concatenate(keep)) if keep else np.array([], dtype=int)


def unique_names(genes: list) -> list:
    """Gene names made unique as AnnData's var_names_make_unique (level B's `runs.unique_names`)."""
    taken = {str(g) for g in genes}
    seen, last, out = set(), {}, []
    for g in genes:
        g = str(g)
        if g in seen:
            k = last.get(g, 0) + 1
            while f"{g}-{k}" in taken:
                k += 1
            last[g] = k
            taken.add(f"{g}-{k}")
            out.append(f"{g}-{k}")
        else:
            seen.add(g)
            out.append(g)
    return out


# --------------------------------------------------------------------------- #
# extract: the Census
# --------------------------------------------------------------------------- #
def save_type(out: Path, key: str, X, obs: pd.DataFrame, names: list):
    from scipy import sparse
    X = sparse.csr_matrix(X)
    np.savez_compressed(out / f"{key}.npz", data=X.data, indices=X.indices, indptr=X.indptr,
                        shape=np.array(X.shape), names=np.array(names, dtype=object).astype(str))
    obs.to_csv(out / f"{key}_obs.csv.gz", index=False, compression="gzip")


def load_type(data: Path, key: str):
    from scipy import sparse
    z = np.load(data / f"{key}.npz", allow_pickle=False)
    X = sparse.csr_matrix((z["data"], z["indices"], z["indptr"]), shape=tuple(z["shape"]))
    obs = pd.read_csv(data / f"{key}_obs.csv.gz", dtype={"donor": str, "role": str}, keep_default_na=False)
    return X, obs, [str(x) for x in z["names"]]


def extract(dna_path: Path, out: Path, say=print) -> dict:
    import cellxgene_census
    from scipy import sparse
    out.mkdir(parents=True, exist_ok=True)
    dna = dna_table(pd.read_csv(dna_path, sep="\t", dtype=str, keep_default_na=False))
    census = cellxgene_census.open_soma(census_version=RELEASE)
    rec = {}
    try:
        hs = census["census_data"]["homo_sapiens"]
        obs = hs.obs.read(value_filter=f"dataset_id == '{DATASET}' and is_primary_data == True",
                          column_names=["soma_joinid", "donor_id", "sex", "cell_type"]).concat().to_pandas()
        for c in ("donor_id", "sex", "cell_type"):
            obs[c] = obs[c].astype(str)
        sex_of = obs.groupby("donor_id")["sex"].first().to_dict()
        role = roles(sex_of, dna)
        obs["donor"] = obs["donor_id"]
        obs["role"] = obs["donor"].map(role)
        say("roles:", pd.Series(role).value_counts().to_dict())
        for key, ct in TYPES.items():
            wanted = ("loy", "none", "between", "woman") if key == "mono" else ("loy", "none")
            sub = obs[(obs["cell_type"] == ct) & obs["role"].isin(wanted)].sort_values("soma_joinid").reset_index(drop=True)
            rows = cap_cells(sub, key)
            sub = sub.iloc[rows].reset_index(drop=True)
            ad = cellxgene_census.get_anndata(census, "Homo sapiens", X_name="raw",
                                              obs_coords=sub["soma_joinid"].to_numpy(),
                                              obs_column_names=["soma_joinid"],
                                              var_column_names=["soma_joinid", "feature_name"])
            order = np.argsort(ad.obs["soma_joinid"].to_numpy(), kind="mergesort")
            X = sparse.csr_matrix(ad.X)[order]
            if not np.array_equal(ad.obs["soma_joinid"].to_numpy()[order], sub["soma_joinid"].to_numpy()):
                raise RuntimeError("the extracted cells are not the cells asked for, in order")
            names = unique_names(list(ad.var["feature_name"].astype(str)))
            sub["f_dna"] = sub["donor"].map(lambda d: float(dna.loc[d, "f_dna"]) if d in dna.index else float("nan"))
            save_type(out, key, X, sub[["soma_joinid", "donor", "sex", "role", "f_dna", "cell_type"]], names)
            rec[key] = dict(cell_type=ct, cells=int(X.shape[0]), genes=int(X.shape[1]), nnz=int(X.nnz),
                            donors=int(sub["donor"].nunique()),
                            by_role=sub.groupby("role")["donor"].nunique().to_dict())
            say(key, json.dumps(rec[key]))
            del X, ad
    finally:
        census.close()
    (out / "extract.json").write_text(json.dumps(dict(release=RELEASE, dataset=DATASET, types=rec), indent=1))
    return rec


# --------------------------------------------------------------------------- #
# run: one card
# --------------------------------------------------------------------------- #
def marker_log1p_cp10k(data, *, genes) -> float:
    """A marker's metric, passed to the engine as a user passes one: the mean over the cells of log1p(count /
    total x 10^4) of the gene, the total over every gene (comparators' `marker_log1p_cp10k`, the same arithmetic)."""
    X = data.X
    names = list(data.var_names)
    j = names.index(genes[0])
    if hasattr(X, "tocsr") and not isinstance(X, np.ndarray):
        tot = np.asarray(X.sum(axis=1), dtype=float).ravel()
        col = np.asarray(X[:, j].toarray(), dtype=float).ravel()
    else:
        X = np.asarray(X, dtype=float)
        tot, col = X.sum(axis=1), X[:, j]
    if len(tot) == 0:
        return float("nan")
    tot = np.where(tot == 0, 1.0, tot)
    return float(np.mean(np.log1p(col / tot * 1e4)))


def engine_module():
    import metric_autopsy as m
    if m.__version__ not in ENGINE_VERSIONS:
        raise SystemExit(f"the engine is {m.__version__}, not one of {', '.join(ENGINE_VERSIONS)}")
    return m


def engine_run(m, X, names: list, obs: pd.DataFrame, card: dict, *, n_perm: int = N_PERM, out: Path | None = None):
    """(d): `run_autopsy` with the plan's settings."""
    from scipy import sparse
    data = m.SimpleData(sparse.csr_matrix(X), obs[["group", "donor"]].astype(str), names)
    genes = card["genes"]
    if card["kind"] == "pair":
        fn = getattr(m.metrics, card["metric"])
        metric = partial(fn, gene_a=genes[0], gene_b=genes[1])
        kw = dict(gene_pair=tuple(genes), pair_metric=fn,
                  signal_test=m.injected_signal.named("coupling", gene_pair=tuple(genes)))
    else:
        metric = partial(marker_log1p_cp10k, genes=list(genes))
        kw = dict(gene_metric=marker_log1p_cp10k,
                  signal_test=m.injected_signal.named("module", module_genes=list(genes)))
    # the judgment gates resolved (JOURNAL P1-2): as validation v1's panel ran the engine; the default would hold every
    # detected effect at INCONCLUSIVE (judgment_pending)
    prereg = dict(estimand="composition", direction=card["direction"], sesoi=SESOI, claim=card["id"],
                  dataset="OneK1K", plan="validation/practice/plan_p1.md", judgment_pending=False)
    a = m.run_autopsy(metric, data, group_col="group", groups=tuple(card["groups"]), within=(),
                      replicate_col="donor", prereg=prereg, seed=0, n_perm=n_perm, log_path="off", **kw)
    a.metric_name = card["metric"]
    rep = a.to_dict()
    if out is not None:
        (out / f"{card['id']}_engine.json").write_text(json.dumps(rep, indent=1, default=str) + "\n")
    eff = (a.effect.detail if a.effect is not None else {}) or {}
    try:
        call = E.engine_call(a.verdict, a.cause)
    except ValueError as e:
        call = f"rule violation: {e}"
    return dict(verdict=a.verdict, cause=a.cause, call=call,
                effective_sesoi_raw=(float(eff["effective_sesoi_raw"]) if eff.get("effective_sesoi_raw") is not None
                                     else None),
                gates={r.gate: r.status.value for r in a.results})


def _plain(x):
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def run_card(card: dict, X, names: list, obs: pd.DataFrame, *, engine, out: Path, n_perm: int = N_PERM,
             n_perm_cells: int = N_PERM_CELLS, say=print) -> dict:
    """(a), (d) and (b) of one card (plan_p1.md, "The analyses")."""
    out.mkdir(parents=True, exist_ok=True)
    grp = card_groups(card, obs)
    rows = obs["donor"].isin(grp).to_numpy()
    obs = obs[rows].reset_index(drop=True)
    X = X[np.where(rows)[0]]
    obs["group"] = obs["donor"].map(grp)
    g0, g1 = card["groups"]
    res = dict(card=card, cells=int(len(obs)),
               donors={g: int(obs.loc[obs["group"] == g, "donor"].nunique()) for g in (g0, g1)})
    missing = [g for g in card["genes"] if g not in set(names)]
    if missing:
        res.update(error=f"genes not in the data: {missing}")
        return res
    cells = C.PerCell.from_matrix(X, names, card["genes"])
    metric = C.Metric(card["metric"])
    in_first = (obs["group"] == g0).to_numpy()
    t0 = time.time()
    rng_a = np.random.default_rng([KEY, int.from_bytes(hashlib.sha256(card["id"].encode()).digest()[:4], "little")])
    res["a"] = _plain(C.cell_test(metric, cells, in_first, direction=card["direction"], n_perm=n_perm_cells, rng=rng_a))
    say(f"{card['id']}: (a) {res['a']['call']} est {res['a']['est']} p {res['a']['p']} ({time.time() - t0:.0f} s)")
    t0 = time.time()
    res["d"] = _plain(engine_run(engine, X, names, obs, card, n_perm=n_perm, out=out))
    say(f"{card['id']}: (d) {res['d']['verdict']} ({res['d']['cause']}) ({time.time() - t0:.0f} s)")
    donors = sorted(obs["donor"].unique())
    design = C.Design("nested", donors, first=set(obs.loc[in_first, "donor"]))
    vals = C.donor_values(metric, cells, obs["donor"].to_numpy(), in_first, design)
    margin = res["d"].get("effective_sesoi_raw")
    b = C.donor_test(vals, design, direction=card["direction"], margin=margin if margin else None,
                     margin_source="declared" if margin else None, rng=np.random.default_rng([KEY, 2]))
    raw = b["call"]
    if not margin and raw == "absent":
        b["call"] = "none"  # no margin from (d): (b) claims no absence (level B's rule)
    b.update(raw_call=raw, values={k: v for k, v in vals.items()})
    res["b"] = _plain(b)
    say(f"{card['id']}: (b) {res['b']['call']} est {res['b'].get('est')} tier {res['b'].get('tier')}")
    return res


# --------------------------------------------------------------------------- #
# report: the scoring and the reading
# --------------------------------------------------------------------------- #
def correct(truth: str, call: str) -> bool:
    """plan_p1.md: a positive to detect is right only when detected in its direction; the blind metric (P1b) only
    with no detection and no absence; a null with no detection either way."""
    if truth == "detect":
        return call == CALL_DETECT
    if truth == "blind":
        return call == "none"
    if truth == "null":
        return call in ("none", "absent", "below")
    raise ValueError(truth)


def score(results: list[dict]) -> dict:
    rows, tally = [], {a: dict(detect=0, detect_of=0, null_false=0, null_of=0, blind=None) for a in ("a", "b", "d")}
    for r in sorted(results, key=lambda x: x["card"]["id"]):
        c = r["card"]
        row = dict(id=c["id"], truth=c["truth"], type=c["type"], metric=c["metric"], genes=c["genes"],
                   groups=c["groups"], donors=r.get("donors"), cells=r.get("cells"), error=r.get("error"))
        for an in ("a", "b", "d"):
            call = (r.get(an) or {}).get("call", "none") if not r.get("error") else "none"
            row[an] = call
            row[an + "_ok"] = correct(c["truth"], call) if not str(call).startswith("rule") else False
            t = tally[an]
            if c["truth"] == "detect":
                t["detect_of"] += 1
                t["detect"] += int(call == CALL_DETECT)
            elif c["truth"] == "null":
                t["null_of"] += 1
                t["null_false"] += int(call in ("effect", "against"))
            else:
                t["blind"] = call
        row["d_verdict"] = (r.get("d") or {}).get("verdict")
        row["d_cause"] = (r.get("d") or {}).get("cause")
        # what the engine's default (the judgment gates pending) would have made of it: a SUPPORTED is INCONCLUSIVE
        row["d_default"] = ("INCONCLUSIVE (judgment_pending)" if row["d_cause"] in ("replicated", "provisional")
                            else str(row["d_verdict"]).split(" — ")[0])
        row["b_conclusion"] = (r.get("b") or {}).get("tier")
        rows.append(row)
    d = tally["d"]
    works = bool(d["detect"] >= 5 and d["blind"] != CALL_DETECT and d["null_false"] <= 1 and d["detect_of"] == 6
                 and d["null_of"] == 18)
    return dict(rows=rows, tally=tally, engine_works=works)


def report(results_dir: Path, out: Path) -> dict:
    results = [json.loads(p.read_text()) for p in sorted(results_dir.rglob("*_card.json"))]
    sc = score(results)
    out.mkdir(parents=True, exist_ok=True)
    t = sc["tally"]
    md = ["# P1: the engine on real cases whose answer is known — the report (`plan_p1.md`)", "",
          "Exploratory: a handful of real cases with known answers, not rates. Every number is read from the run's "
          "card files by `p1.py report`.", "",
          "| Analyzer | detections on the 6 positives | P1b (blind metric) | false detections on the 18 nulls |",
          "|---|---|---|---|"]
    names = {"a": "(a) test over cells", "b": "(b) test over donors", "d": "(d) the engine"}
    for an in ("a", "b", "d"):
        md.append(f"| {names[an]} | {t[an]['detect']} of {t[an]['detect_of']} | {t[an]['blind']} | "
                  f"{t[an]['null_false']} of {t[an]['null_of']} |")
    md += ["", f"**The plan's reading:** the engine works on these cases (at least 5 of 6 detected, P1b not detected, "
               f"at most 1 false detection on 18 nulls): **{'yes' if sc['engine_works'] else 'no'}**.", "",
           "The engine runs with the judgment gates resolved (`JOURNAL.md` P1-2); with its default (pending) each "
           "SUPPORTED below would be INCONCLUSIVE (judgment_pending).", "",
           "| Card | answer | type | metric | donors | (a) | (b) | (d) verdict (cause) |", "|---|---|---|---|---|---|---|---|"]
    for r in sc["rows"]:
        dn = ", ".join(f"{k} {v}" for k, v in (r["donors"] or {}).items())
        md.append(f"| {r['id']} | {r['truth']} | {r['type']} | {r['metric']} | {dn} | {r['a']}{'' if r['a_ok'] else ' ✗'}"
                  f" | {r['b']}{'' if r['b_ok'] else ' ✗'} | {str(r['d_verdict']).split(' — ')[0]} ({r['d_cause']})"
                  f"{'' if r['d_ok'] else ' ✗'} |")
    md += ["", "## Each card's numbers", "",
           "| Card | (a) est, p | (b) est, margin, tier | (d) the engine's verdict in full |", "|---|---|---|---|"]
    by = {r["card"]["id"]: r for r in results}
    num = lambda v: "-" if v is None else (f"{v:.4g}" if isinstance(v, (int, float)) else str(v))  # noqa: E731
    for cid in sorted(by):
        r = by[cid]
        a, b, d = r.get("a") or {}, r.get("b") or {}, r.get("d") or {}
        verdict = str(d.get("verdict", "-")).replace("|", "/")
        md.append(f"| {cid} | {num(a.get('est'))}, {num(a.get('p'))} | {num(b.get('est'))}, {num(b.get('margin'))}, "
                  f"{b.get('tier', '-')} | {verdict} |")
    (out / "report.md").write_text("\n".join(md) + "\n")
    (out / "report.json").write_text(json.dumps(sc, indent=1, default=str))
    return sc


# --------------------------------------------------------------------------- #
# synthetic: a fabricated dataset (SYNTHETIC)
# --------------------------------------------------------------------------- #
def synthetic_data(out: Path, seed: int = 3, n_genes: int = 120, cells: int = 70):
    """Three cell types; 14 men without LOY, 8 with (f 0.3), 12 women; RPS4Y1, DDX3Y (absent from a man's cells
    without Y, and from women), XIST (women), and other genes at three levels."""
    rng = np.random.default_rng(seed)
    out.mkdir(parents=True, exist_ok=True)
    donors = ([(f"m{i}", "male", 0.0) for i in range(14)] + [(f"l{i}", "male", 0.3) for i in range(8)]
              + [(f"w{i}", "female", 0.0) for i in range(12)])
    genes = ["RPS4Y1", "DDX3Y", "XIST"] + [f"G{i}" for i in range(n_genes - 3)]
    base = np.concatenate([[8.0, 2.0, 4.0], rng.choice([0.3, 1.5, 6.0], n_genes - 3)])
    for key in TYPES:
        Xs, rows = [], []
        for d, sex, f in donors:
            size = np.exp(rng.normal(0, 0.3, cells))
            z = rng.normal(0, 0.4, cells)
            lam = size[:, None] * base[None, :] * np.exp(rng.normal(0, 0.3, (cells, n_genes)))
            lam[:, :2] *= np.exp(0.5 * z)[:, None]
            if sex == "male":
                lam[:, 2] = 0.0
                lam[rng.random(cells) < f, :2] = 0.0
            else:
                lam[:, :2] = 0.0
            Xs.append(rng.poisson(lam))
            role = ("loy" if f >= LOY_AT else "none") if sex == "male" else "woman"
            rows += [dict(soma_joinid=len(rows) + k, donor=d, sex=sex, role=role, f_dna=f, cell_type=TYPES[key])
                     for k in range(cells)]
        save_type(out, key, np.vstack(Xs).astype(float), pd.DataFrame(rows), genes)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("cards")
    a = sub.add_parser("extract")
    a.add_argument("--dna", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("run")
    a.add_argument("--card", required=True)
    a.add_argument("--data", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("report")
    a.add_argument("--results", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("synthetic")
    a.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    if args.cmd == "cards":
        print(json.dumps([c["id"] for c in cards()]))
    elif args.cmd == "extract":
        extract(args.dna, args.out)
    elif args.cmd == "run":
        card = next(c for c in cards() if c["id"] == args.card)
        X, obs, names = load_type(args.data, card["type"])
        args.out.mkdir(parents=True, exist_ok=True)
        res = run_card(card, X, names, obs, engine=engine_module(), out=args.out)
        (args.out / f"{card['id']}_card.json").write_text(json.dumps(_plain(res), indent=1, default=str) + "\n")
    elif args.cmd == "report":
        sc = report(args.results, args.out)
        print((args.out / "report.md").read_text())
        print("engine works:", sc["engine_works"])
    elif args.cmd == "synthetic":
        print("SYNTHETIC: a fabricated dataset, nothing real")
        synthetic_data(args.out / "data")
        m = engine_module()
        for cid in ("P1a", "P2_mono", "P3a", "N1_s1_P1a"):
            card = next(c for c in cards() if c["id"] == cid)
            X, obs, names = load_type(args.out / "data", card["type"])
            res = run_card(card, X, names, obs, engine=m, out=args.out / "cards", n_perm=200, n_perm_cells=199)
            (args.out / "cards").mkdir(parents=True, exist_ok=True)
            (args.out / "cards" / f"{cid}_card.json").write_text(json.dumps(_plain(res), indent=1, default=str) + "\n")
        sc = report(args.out / "cards", args.out / "report")
        print((args.out / "report" / "report.md").read_text())


if __name__ == "__main__":
    main()
