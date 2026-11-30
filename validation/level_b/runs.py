#!/usr/bin/env python3
"""Level B: the runs on the engine of 5a89f98 (`plan_runs.md`, written before any run; `JOURNAL.md`, J33).

    python -I validation/level_b/runs.py claims --out validation/level_b/runs_claims.json
    python -I validation/level_b/runs.py run --spec data_specs/<name>.json --files DIR --claims runs_claims.json --out DIR
    python -I validation/level_b/runs.py controls --data DIR --claims-json claims.json --out DIR

`claims` writes the claims run, each with its datasets, its primary dataset, its groups (reference, condition) and
direction (plan_runs.md, section 2). `run` reads one dataset as S5 read it (its spec, its loader), keeps at most
1,000 cells per donor and group (a generator keyed on 20261129 and the dataset's name), and gives every claim on it
(a) the test over cells, (b) the test over donors (`../prereg_v2/comparators.py`) and (d) the engine's verdict
(`run_autopsy` of the installed engine, which must be v0.4.0.dev0). `controls` does (b) and (d) on S6's controls.
`report` (runs_report.py) gathers the results. Every setting is one rule for all claims; nothing is fitted to one.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import sys
import time
import zlib
from functools import partial
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "prereg_v2"))
import comparators as C  # noqa: E402  engine-independent: numpy and num only
import data_checks as D  # noqa: E402
import data_run as R  # noqa: E402

SEED = 20261129
CAP = 1000                      # cells per donor and group (plan_runs.md, section 1)
SESOI = 0.1                     # on the construct's scale (section 2)
N_PERM_CELLS = 999
ENGINE_VERSION = "0.4.0.dev0"   # installed from the commit 5a89f98
NOT_RUN = {"R00765:1": "the paper lists no genes (Dozer-A3 is shown in figures only): the metric cannot be computed",
           "R00765:2": "its data (Jerber et al. 2021) have no public counts",
           "R00653:3": "the same genes as R00653:1 (J28, J33): run as R00653:1, listed by both passes",
           "R00653:4": "the same genes as R00653:2 (J28, J33): run as R00653:2, listed by both passes"}
MERGED = {"R00653:1": "R00653:3", "R00653:2": "R00653:4"}
CONDITION = {"R00189": ["Involved"], "R00653": ["COVID"], "R01225": ["tumour"], "R01795": ["COVID"],
             "R01962": ["Post-treatment"], "R02175": ["T2D", "type II diabetes mellitus"], "R02693": ["Disease"]}
DIRECTION = {"R00189": "increase", "R00653": "increase", "R01225": "increase", "R01795": "two-sided",
             "R01962:1": "increase", "R01962:2": "decrease", "R02175": "decrease", "R02693": "decrease"}
PRIMARY = {"R02175": "R02175_emtab", "R01795:2": "R01795_b"}
FLAGS = {"R00189": "the authors' cells (absorptive enterocytes) not identifiable from the deposit: every ileal cell",
         "R02175": "the authors' beta cells not identifiable from the deposit: every cell",
         "R02175_d2": "RPKM, not counts: fails the check of origin",
         "R01962": "the paper's stated filter gives 10 patients and 17,461 cells, not its 8 and 5,018 (J19)"}
SET_CAVEATS = ("v1 does not cover a set's path (set_norm_pearson with the coupling_set probe)",
               "the set's definition was not checked against Levy et al. 2020")


def _json(p: Path):
    return json.loads(Path(p).read_text())


def _key_rng(*parts) -> np.random.Generator:
    return np.random.default_rng([SEED, *[zlib.crc32(str(p).encode()) for p in parts]])


# --------------------------------------------------------------------------- #
# the claims run (plan_runs.md, section 1)
# --------------------------------------------------------------------------- #
def claims_table(root: Path = HERE) -> dict:
    kept = _json(root / "amendment1" / "kept_claims.json")
    specs = {p.stem: _json(p) for p in sorted((root / "data_specs").glob("R*.json"))}
    out, not_run = [], []
    for p in kept["papers"]:
        rid = p["rid"]
        by_id = {str(c["id"]): c for c in p["claims"]}
        for c in p["claims"]:
            key = f"{rid}:{c['id']}"
            if key in NOT_RUN:
                not_run.append(dict(claim=key, why=NOT_RUN[key]))
                continue
            datasets = [n for n, s in specs.items() if (n == rid or n.startswith(rid + "_"))
                        and str(c["id"]) in {str(x["id"]) for x in s.get("claims", [])}]
            passes = sorted(set(c["passes"]) | (set(by_id[MERGED[key].split(":")[1]]["passes"]) if key in MERGED else set()))
            direction = DIRECTION.get(key, DIRECTION.get(rid))
            primary = PRIMARY.get(key, PRIMARY.get(rid, datasets[0] if len(datasets) == 1 else None))
            if primary not in datasets:
                raise ValueError(f"{key}: primary {primary!r} not among {datasets}")
            out.append(dict(claim=key, rid=rid, id=str(c["id"]), kind=c["kind"], genes=list(c["genes"]),
                            set_name=c.get("set_name"), passes=passes, merged_from=MERGED.get(key),
                            condition=CONDITION[rid], direction=direction, datasets=datasets, primary=primary,
                            one_pass=len(passes) == 1))
    return dict(plan="validation/level_b/plan_runs.md", sesoi=SESOI, sesoi_scale="construct", cap=CAP, seed=SEED,
                claims=out, not_run=not_run)


# --------------------------------------------------------------------------- #
# a dataset as S5 read it, with the compute bound
# --------------------------------------------------------------------------- #
def cap_cells(obs: pd.DataFrame, name: str, cap: int = CAP) -> np.ndarray:
    """The positions (into `obs`) of at most `cap` cells per donor and group, drawn without replacement by a generator
    keyed on SEED and the dataset's name, in a fixed order of the (donor, group) cells; every cell where fewer."""
    rng = _key_rng("cap", name)
    keep = []
    pos = np.arange(len(obs))
    for (_, _), idx in sorted(obs.assign(_p=pos).groupby(["donor", "group"])["_p"], key=lambda kv: (str(kv[0][0]), str(kv[0][1]))):
        idx = np.sort(idx.to_numpy())
        keep.append(idx if len(idx) <= cap else np.sort(rng.choice(idx, cap, replace=False)))
    return np.sort(np.concatenate(keep)) if keep else np.zeros(0, int)


def unique_names(genes: list) -> tuple[list, dict]:
    """Gene names made unique as AnnData's `var_names_make_unique` does: a later duplicate gets the first of "-1",
    "-2", ... that is no name already (the list itself may hold "SNORD115-1": J34); and the duplicated names with their
    count."""
    taken = {str(g) for g in genes}
    seen, last, out, dup = set(), {}, [], {}
    for g in genes:
        g = str(g)
        if g in seen:
            k = last.get(g, 0) + 1
            while f"{g}-{k}" in taken:
                k += 1
            last[g] = k
            taken.add(f"{g}-{k}")
            out.append(f"{g}-{k}")
            dup[g] = dup.get(g, 1) + 1
        else:
            seen.add(g)
            out.append(g)
    return out, dup


def _paths(spec: dict, files: Path) -> dict:
    paths = {}
    for key, url in spec["files"].items():
        urls = url if isinstance(url, list) else [url]
        ps = [files / u.rsplit("/", 1)[-1] for u in urls]
        paths[key] = ps if isinstance(url, list) else ps[0]
    return paths


def mtx_obs(files: dict) -> tuple[pd.DataFrame, list, int]:
    """A genes-by-cells MatrixMarket deposit's cells (barcodes, their library's characteristics) and gene symbols,
    without reading the matrix (as `data_run.stream_mtx_libraries` joins them)."""
    feats = [ln.split("\t") for ln in gzip.decompress(files["features"].read_bytes()).decode().splitlines() if ln.strip()]
    symbols = [f[1] if len(f) > 1 else f[0] for f in feats]
    bcd = [ln for ln in gzip.decompress(files["barcodes"].read_bytes()).decode().splitlines() if ln.strip()]
    samples = pd.concat([R.series_samples(p) for p in files["series"]], ignore_index=True)
    lib = [b.rsplit("_", 1)[0] for b in bcd]
    obs = pd.DataFrame(dict(cell=bcd, library=lib)).merge(samples.rename(columns={"title": "library"}), on="library",
                                                          how="left")
    if len(obs) != len(bcd):
        raise ValueError("a library's characteristics name it twice")
    return obs, symbols, len(bcd)


def stream_mtx_cells(path: Path, n_genes: int, n_cells: int, cells: np.ndarray, log):
    """The given cells' columns of a genes-by-cells MatrixMarket file, every gene, read in chunks: a CSR matrix of
    cells (in the order given) by genes."""
    from scipy import sparse
    at = np.full(n_cells, -1, dtype=np.int64)
    at[cells] = np.arange(len(cells))
    rows, cols, vals, header, n = [], [], [], None, 0
    for chunk in pd.read_csv(path, sep=" ", comment="%", header=None, chunksize=20_000_000, dtype=np.float64):
        a = chunk.to_numpy()
        if header is None:
            header, a = a[0], a[1:]
            if int(header[0]) != n_genes or int(header[1]) != n_cells:
                raise ValueError(f"the matrix is {header[:2]}, the features {n_genes} and barcodes {n_cells}")
        n += len(a)
        c = at[a[:, 1].astype(np.int64) - 1]
        sel = c >= 0
        rows.append(c[sel])
        cols.append(a[sel, 0].astype(np.int64) - 1)
        vals.append(a[sel, 2])
        log(f"  {n:,} entries read")
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(len(cells), n_genes))


def load_dataset(spec: dict, name: str, files: Path, log) -> tuple:
    """X (cells x genes, CSR), unique gene names and the cells' obs (group, donor, source, sex_label), as S5's
    `data_run.py` reads and assigns them, after the compute bound; and what was left out."""
    from scipy import sparse
    paths = _paths(spec, files)
    args = spec.get("loader_args") or {}
    if spec["loader"] == "mtx_libraries":
        obs, symbols, n_cells = mtx_obs(paths)
        R.add_tables(obs, spec, paths, log)
        missing = R.without_donor(obs, spec)
        obs, left = R.min_cells_filter(R.assign(obs, spec), spec)
        keep = cap_cells(obs, name)
        obs = obs.iloc[keep]
        X = stream_mtx_cells(paths["matrix"], len(symbols), n_cells, obs.index.to_numpy(), log)
        genes = symbols
    else:
        X, genes, obs = R.LOADERS[spec["loader"]](paths, args, log)
        R.add_tables(obs, spec, paths, log)
        missing = R.without_donor(obs, spec)
        obs, left = R.min_cells_filter(R.assign(obs, spec), spec)
        keep = cap_cells(obs, name)
        obs = obs.iloc[keep]
        X = sparse.csr_matrix(X)[obs.index.to_numpy()]
    names, dup = unique_names(genes)
    obs = obs.reset_index(drop=True)
    obs.index = [f"c{i}" for i in range(len(obs))]
    return X.astype(np.float64), names, obs, dict(without_donor=missing, donors_left_out=left, duplicated_genes=dup)


def renamed(genes: list, names: list, table: dict) -> tuple[list, dict]:
    """A set's symbols, each absent one replaced by its one previous HGNC symbol present (`renamed_symbols.json`)."""
    have = set(names)
    out, done = [], {}
    for g in genes:
        if g in have:
            out.append(g)
            continue
        prev = [p for p in table.get(g, {}).get("prev_symbol", []) if p in have]
        if len(prev) == 1:
            out.append(prev[0])
            done[g] = prev[0]
        else:
            out.append(g)
    return out, done


def strata(obs: pd.DataFrame, spec: dict, groups: tuple) -> tuple[list, str]:
    """`within` (plan_runs.md, section 2): the sex label where the spec names one, every donor run has one (one per
    donor) and each group holds both sexes; else none, with why."""
    if not spec.get("sex_label"):
        return [], "no sex label in the spec"
    lab = obs[["donor", "group", "sex_label"]].astype(str)
    bad = lab["sex_label"].isin(["-", "nan", "none", ""])
    if bad.any():
        return [], "a donor without a sex label"
    per = lab.groupby("donor")["sex_label"].nunique()
    if (per > 1).any():
        return [], "a donor with two sex labels"
    for g in groups:
        if lab.loc[lab["group"] == g, "sex_label"].nunique() < 2:
            return [], f"the group {g} holds one sex"
    return ["sex_label"], "by sex"


# --------------------------------------------------------------------------- #
# the metric for (a) and (b): comparators' arithmetic, a set's pairs at once
# --------------------------------------------------------------------------- #
class Fast:
    """`comparators.Metric` for `norm_pearson` and `set_norm_pearson`, a set's pairs computed together from cell sums
    (the same arithmetic: the log1p of CP10k on each pair's co-detected cells, NaN below 20 of them or without
    variance; checked against `comparators.Metric` in the tests)."""

    def __init__(self, name: str, min_codetected: int = C.MIN_CODETECTED):
        if name not in ("norm_pearson", "set_norm_pearson"):
            raise ValueError(name)
        self.name, self.min = name, min_codetected
        self.slow = C.Metric(name, min_codetected=min_codetected)

    def __call__(self, cells: C.PerCell) -> float:
        if self.name == "norm_pearson" or cells.counts.shape[1] <= 2:
            return self.slow(cells)
        c = np.asarray(cells.counts, float)
        tot = np.where(cells.totals == 0, 1.0, cells.totals)
        Y = np.log1p(c / tot[:, None] * 1e4)
        Dm = (c > 0).astype(float)
        N = Dm.T @ Dm
        iu = np.triu_indices(c.shape[1], 1)
        if (N[iu] < max(3, int(self.min))).any():
            return float("nan")
        S = Y.T @ Dm                         # S[i, j]: the sum of y_i over the cells where j (so both) is detected
        Q = (Y * Y).T @ Dm
        P = Y.T @ Y                          # y_i y_j is nonzero only where both are detected
        cov = N * P - S * S.T
        vi = N * Q - S * S
        vj = vi.T
        scale = np.maximum(N * Q, 1e-300)
        if ((vi[iu] <= 1e-12 * scale[iu]) | (vj[iu] <= 1e-12 * scale.T[iu])).any():
            return float("nan")              # no variance among the co-detected cells (ptp 0), as comparators
        r = cov[iu] / np.sqrt(vi[iu] * vj[iu])
        return float(np.mean(r))


# --------------------------------------------------------------------------- #
# the three analyses of one claim on one dataset
# --------------------------------------------------------------------------- #
def design_of(obs: pd.DataFrame, groups: tuple, within: list) -> C.Design:
    d = D.donors_check(obs, "donor", "group", groups)["design"]
    donors = sorted(obs["donor"].astype(str).unique())
    sex = obs.groupby(obs["donor"].astype(str))["sex_label"].first().astype(str).to_dict() if within else {}
    if d in ("paired", "mixed"):  # mixed: the donors in both groups, paired (the others left out of (b))
        both = [x for x in donors if set(obs.loc[obs["donor"].astype(str) == x, "group"]) >= set(groups)]
        return C.Design("paired", both, stratum={x: sex.get(x, "") for x in both})
    first = set(obs.loc[obs["group"] == groups[0], "donor"].astype(str))
    return C.Design("nested", donors, first=first, stratum={x: sex.get(x, "") for x in donors})


def analyses(X, names: list, obs: pd.DataFrame, claim: dict, spec: dict, name: str, *, engine, log,
             out: Path | None = None) -> dict:
    """(a), (b) and (d) of one claim on one dataset (plan_runs.md, section 2)."""
    values = [str(v) for v in spec["groups"]["values"]]
    cond = [v for v in values if v in claim["condition"]]
    if len(cond) != 1:
        raise ValueError(f"{claim['claim']} on {name}: the condition {claim['condition']} among {values}")
    groups = (next(v for v in values if v != cond[0]), cond[0])
    table = _json(HERE / "runs_plan" / "renamed_symbols.json")["previous"]
    genes, ren = renamed(claim["genes"], names, table) if claim["kind"] == "set" else (claim["genes"], {})
    missing = [g for g in genes if g not in set(names)]
    within, why = strata(obs, spec, groups)
    res = dict(claim=claim["claim"], dataset=name, primary=claim["primary"] == name, kind=claim["kind"],
               genes=genes, renamed=ren, missing=missing, groups=list(groups), direction=claim["direction"],
               within=within, within_why=why, cells=int(len(obs)),
               cells_per_group={str(k): int(v) for k, v in obs["group"].value_counts().items()},
               flag=FLAGS.get(name), one_pass=claim["one_pass"],
               caveats=list(SET_CAVEATS) if claim["kind"] == "set" else [])
    if missing:
        res.update(a=None, b=dict(call="none", conclusion="cannot run", why=f"genes not in the data: {missing}"),
                   d=dict(verdict="NOT RUN", cause="genes_missing", call="none"))
        return res
    cells = C.PerCell.from_matrix(X, names, genes)
    metric = Fast("norm_pearson" if claim["kind"] == "pair" else "set_norm_pearson")
    in_first = (obs["group"] == groups[0]).to_numpy()
    t0 = time.time()
    res["a"] = C.cell_test(metric, cells, in_first, direction=claim["direction"], n_perm=N_PERM_CELLS,
                           rng=_key_rng("a", claim["claim"], name))
    log(f"  (a) {res['a']['call']} est {res['a']['est']:.4g} p {res['a']['p']:.3g} ({time.time() - t0:.0f} s)")
    # (d) first: (b)'s margin is (d)'s effective SESOI in the metric's units (v2's Q2)
    t0 = time.time()
    res["d"] = engine_run(X, names, obs, genes, claim, groups, within, name, engine=engine, out=out)
    log(f"  (d) {res['d']['verdict']} ({res['d']['cause']}) ({time.time() - t0:.0f} s)")
    design = design_of(obs, groups, within)
    vals = C.donor_values(metric, cells, obs["donor"].astype(str).to_numpy(), in_first, design)
    margin = res["d"].get("effective_sesoi_raw")
    b = C.donor_test(vals, design, direction=claim["direction"], margin=margin if margin else None,
                     margin_source="declared" if margin else None, rng=_key_rng("b", claim["claim"], name))
    raw_call = b["call"]
    if not margin and raw_call == "absent":
        b["call"] = "none"           # no margin from (d): (b) claims no absence (plan_runs.md, section 2)
    b.update(raw_call=raw_call, values={k: (None if not np.isfinite(v) else float(v)) for k, v in vals.items()},
             design=design.kind, conclusion=conclusion(b, design))
    res["b"] = _plain(b)
    log(f"  (b) {res['b']['call']} ({res['b']['conclusion']}) est {b['est']:.4g} tier {b['tier']}")
    return res


def conclusion(b: dict, design: C.Design) -> str:
    """12.3's reading of (b): supports, does not, or cannot run."""
    if b["tier"] == "insufficient":
        return "cannot run"
    return "supports" if b["call"] == "effect" else "does not"


def engine_run(X, names, obs, genes, claim, groups, within, name, *, engine, out: Path | None) -> dict:
    """(d): `run_autopsy` with the plan's settings; its verdict, cause, call and effective SESOI in the metric's units;
    the full report saved beside."""
    from scipy import sparse
    m = engine
    data = m.SimpleData(sparse.csr_matrix(X), obs[["group", "donor", "sex_label"]].astype(str), names)
    if claim["kind"] == "pair":
        a, b = genes
        metric = partial(m.metrics.norm_pearson, gene_a=a, gene_b=b)
        kw = dict(gene_pair=(a, b), pair_metric=m.metrics.norm_pearson,
                  signal_test=m.injected_signal.named("coupling", gene_pair=(a, b)))
    else:
        metric = partial(m.metrics.set_norm_pearson, genes=list(genes))
        kw = dict(gene_metric=m.metrics.set_norm_pearson,
                  signal_test=m.injected_signal.named("coupling_set", set_genes=list(genes), couple="all"))
    prereg = dict(estimand="composition", direction=claim["direction"], sesoi=SESOI,
                  claim=claim["claim"], dataset=name, plan="validation/level_b/plan_runs.md")
    a = m.run_autopsy(metric, data, group_col="group", groups=tuple(groups), within=tuple(within),
                      replicate_col="donor", prereg=prereg, seed=0, n_perm=1000, log_path="off", **kw)
    a.metric_name = "norm_pearson" if claim["kind"] == "pair" else "set_norm_pearson"
    rep = a.to_dict()
    if out is not None:
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{claim['claim'].replace(':', '_')}.json").write_text(json.dumps(rep, indent=1) + "\n")
    eff = (a.effect.detail if a.effect is not None else {}) or {}
    import exchange as E
    try:
        call = E.engine_call(a.verdict, a.cause)
    except ValueError as e:
        call = f"rule violation: {e}"
    return dict(verdict=a.verdict, cause=a.cause, call=call,
                effective_sesoi_raw=(float(eff["effective_sesoi_raw"]) if eff.get("effective_sesoi_raw") is not None
                                     else None),
                fields={k: (None if v is None else v.status) for k, v in a.fields().items()},
                gates={r.gate: r.status.value for r in a.results})


def _plain(d: dict) -> dict:
    out = {}
    for k, v in d.items():
        if isinstance(v, (np.floating, float)):
            out[k] = None if not np.isfinite(v) else float(v)
        elif isinstance(v, (np.integer,)):
            out[k] = int(v)
        elif isinstance(v, (np.bool_,)):
            out[k] = bool(v)
        elif isinstance(v, tuple):
            out[k] = [None if (isinstance(x, float) and not np.isfinite(x)) else (float(x) if isinstance(x, (np.floating, float)) else x)
                      for x in v]
        elif isinstance(v, dict):
            out[k] = _plain(v)
        else:
            out[k] = v
    return out


def engine_module():
    """The installed engine; it must be v0.4.0.dev0 installed apart (not this checkout's src)."""
    import metric_autopsy as m
    if m.__version__ != ENGINE_VERSION:
        raise SystemExit(f"the engine is {m.__version__}, not {ENGINE_VERSION}")
    return m


def engine_fingerprint(m) -> dict:
    root = Path(m.__file__).resolve().parent
    h = hashlib.sha256()
    for p in sorted(root.glob("*.py")):
        h.update(p.name.encode() + b"\0" + p.read_bytes())
    return dict(version=m.__version__, path=str(root), py_sha256=h.hexdigest())


# --------------------------------------------------------------------------- #
# the subcommands
# --------------------------------------------------------------------------- #
def run(spec_path: Path, files: Path, claims_path: Path, out: Path, *, engine=None) -> int:
    spec = _json(spec_path)
    name = spec_path.stem
    out.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    m = engine or engine_module()
    fp = engine_fingerprint(m)
    log(f"# Level B, the runs: {name} ({spec.get('accession', '-')}); engine {fp['version']} at {fp['path']} "
        f"(its .py SHA256 {fp['py_sha256']})")
    claims = [c for c in _json(claims_path)["claims"] if name in c["datasets"]]
    X, names, obs, left = load_dataset(spec, name, files, log)
    log(f"{len(obs)} cells after the bound of {CAP} per donor and group; {X.shape[1]} genes")
    results = []

    def flush():  # after every claim: a run stopped by its time limit keeps what it did (J35)
        (out / "results.json").write_text(json.dumps(dict(dataset=name, engine=fp, cap=CAP, cells=int(len(obs)),
                                                          left=left, results=results), indent=1, default=str) + "\n")
        (out / "run.log").write_text("\n".join(lines) + "\n")

    for c in claims:
        log(f"## {c['claim']} ({c['kind']}, {len(c['genes'])} genes, {c['direction']})")
        try:
            results.append(analyses(X, names, obs, c, spec, name, engine=m, log=log, out=out / "engine"))
        except Exception as e:  # a claim that cannot run is recorded and the dataset goes on
            log(f"  failed: {type(e).__name__}: {e}")
            results.append(dict(claim=c["claim"], dataset=name, error=f"{type(e).__name__}: {e}"))
        flush()
    flush()
    return 0


def load_npz(path: Path) -> tuple:
    from scipy import sparse
    z = np.load(path, allow_pickle=False)
    if "X_data" in z.files:
        X = sparse.csr_matrix((z["X_data"].astype(np.float64), z["X_indices"], z["X_indptr"]), shape=tuple(z["X_shape"]))
    else:
        X = sparse.csr_matrix(z["X"].astype(np.float64))
    obs = pd.DataFrame({k[4:]: z[k] for k in z.files if k.startswith("obs_")})
    return X, [str(g) for g in z["genes"]], obs


def controls(data: Path, claims_json: Path, out: Path, *, engine=None, only: str | None = None) -> int:
    """(b) and (d) on S6's controls (plan_runs.md, section 3): N1–N3's claims (paired by donor, conditions A and B,
    each claim's direction its `higher_in`) and K1's (stimulated against control); `only` one of them (a job each:
    J35), the results written after every claim."""
    ctl = _json(claims_json)
    m = engine or engine_module()
    out.mkdir(parents=True, exist_ok=True)
    lines = []

    def log(s=""):
        print(s, flush=True)
        lines.append(s)

    results = []
    sets = [(n["id"], data / f"{n['id']}.npz", n["npz_sha256"], n["claims"], ("A", "B")) for n in ctl["negative"]]
    sets += [("K1", data / "K1.npz", p["npz_sha256"], p["claims"], ("ctrl", "stim")) for p in ctl["positive"]]
    if only:
        sets = [x for x in sets if x[0] == only]
        if not sets:
            raise SystemExit(f"no control {only!r}")

    def flush():
        (out / "results.json").write_text(json.dumps(dict(engine=engine_fingerprint(m), results=results), indent=1,
                                                      default=str) + "\n")
        (out / "run.log").write_text("\n".join(lines) + "\n")

    for cid, path, sha, cls, gnames in sets:
        got = R.sha256(path)
        if got != sha:
            raise SystemExit(f"{path.name}: SHA256 {got}, not {sha}")
        X, genes, obs = load_npz(path)
        names, dup = unique_names(genes)
        obs = obs.copy()
        if "ind" in obs.columns:  # Kang et al.: the donor `ind`, the condition `stim` (ctrl, stim)
            obs["donor"], obs["group"] = obs["ind"].astype(str), obs["stim"].astype(str)
        else:                     # the Census's: the donor `donor_id`, the condition `group` (A, B)
            obs["donor"], obs["group"] = obs["donor_id"].astype(str), obs["group"].astype(str)
        obs["sex_label"] = obs["sex"].astype(str).str.lower() if "sex" in obs.columns else "-"
        obs.index = [f"c{i}" for i in range(len(obs))]
        spec = dict(groups=dict(values=list(gnames)), sex_label="sex" if "sex" in obs.columns else None)
        log(f"# {cid}: {len(obs)} cells, {len(genes)} genes, groups {sorted(obs['group'].unique())}")
        for c in cls:
            higher = c.get("higher_in")
            # the claim: higher in `higher_in`; groups (reference, condition) = (the other, higher_in), increase
            ref = next(g for g in gnames if g != higher)
            claim = dict(claim=f"{cid}:{c['id']}", kind=c["kind"], genes=list(c["genes"]), condition=[higher],
                         direction="increase", primary=cid, one_pass=False)
            sp = dict(spec, groups=dict(values=[ref, higher]))
            log(f"## {claim['claim']} ({c['kind']}, higher in {higher})")
            try:
                r = analyses(X, names, obs, claim, sp, cid, engine=m, log=log, out=out / "engine")
                r["truth"] = "effect" if cid == "K1" else "null"
                results.append(r)
            except Exception as e:
                log(f"  failed: {type(e).__name__}: {e}")
                results.append(dict(claim=claim["claim"], dataset=cid, error=f"{type(e).__name__}: {e}"))
            flush()
    flush()
    return 0


def check_files(files_tsv: Path, name: str, list_json: Path) -> list:
    """The files fetched for a run against S5's (the list's report of the dataset): the same names and SHA256."""
    got = pd.read_csv(files_tsv, sep="\t", dtype=str)
    want = {}
    for p in _json(list_json)["papers"]:
        if name in p["data"]:
            want = {f["file"]: f["sha256"] for f in p["data"][name]["report"]["files"]}
    if not want:
        return [f"{name}: no S5 report in the list"]
    have = dict(zip(got["file"], got["sha256"]))
    return [f"{f}: {have.get(f)} fetched, {h} in S5" for f, h in want.items() if have.get(f) != h]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    sub = ap.add_subparsers(dest="mode", required=True)
    c = sub.add_parser("claims")
    c.add_argument("--out", type=Path, required=True)
    f = sub.add_parser("check-files")
    f.add_argument("--files-tsv", type=Path, required=True)
    f.add_argument("--name", required=True)
    f.add_argument("--list", type=Path, default=HERE / "amendment1" / "list" / "list.json")
    r = sub.add_parser("run")
    r.add_argument("--spec", type=Path, required=True)
    r.add_argument("--files", type=Path, required=True)
    r.add_argument("--claims", type=Path, required=True)
    r.add_argument("--out", type=Path, required=True)
    k = sub.add_parser("controls")
    k.add_argument("--data", type=Path, required=True)
    k.add_argument("--claims-json", type=Path, required=True)
    k.add_argument("--out", type=Path, required=True)
    k.add_argument("--only", help="one control (N1, N2, N3, K1)")
    a = ap.parse_args(argv)
    if a.mode == "claims":
        t = claims_table()
        a.out.write_text(json.dumps(t, indent=1) + "\n")
        print(f"{len(t['claims'])} claims run, {len(t['not_run'])} not run")
        return 0
    if a.mode == "check-files":
        bad = check_files(a.files_tsv, a.name, a.list)  # recorded, not a stop: a repository may rewrite a file's header
        print("\n".join(f"DIFFERS: {b}" for b in bad) if bad else f"{a.name}: every file as S5's")
        return 0
    if a.mode == "run":
        return run(a.spec, a.files, a.claims, a.out)
    return controls(a.data, a.claims_json, a.out, only=a.only)


if __name__ == "__main__":
    sys.exit(main())
