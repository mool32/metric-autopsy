"""runs.py: the runs' rules on fabricated data (no network; the engine is the installed one, v0.4.0.dev0)."""
from __future__ import annotations

import gzip
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "prereg_v2"))
import comparators as C  # noqa: E402
import exchange as E  # noqa: E402
import runs  # noqa: E402

sparse = pytest.importorskip("scipy.sparse")


def _cells(rng, n=400, k=6, low=False):
    lam = rng.gamma(2.0, 0.5 if low else 3.0, size=(n, k))
    shared = rng.gamma(2.0, 1.0, size=(n, 1))
    counts = rng.poisson(lam * shared)
    totals = counts.sum(axis=1) + rng.integers(500, 2000, n)
    return C.PerCell(counts.astype(float), totals.astype(float))


def test_the_fast_set_metric_is_comparators_arithmetic():
    rng = np.random.default_rng(1)
    for trial in range(6):
        cells = _cells(rng, k=3 + trial, low=trial == 5)
        slow = C.Metric("set_norm_pearson")(cells)
        fast = runs.Fast("set_norm_pearson")(cells)
        assert (np.isnan(slow) and np.isnan(fast)) or abs(slow - fast) < 1e-9
    # a pair below 20 co-detected cells: NaN in both
    cells = _cells(rng, n=25, k=4, low=True)
    assert np.isnan(C.Metric("set_norm_pearson")(cells)) == np.isnan(runs.Fast("set_norm_pearson")(cells))


def test_the_compute_bound_is_keyed_and_bounded():
    obs = pd.DataFrame(dict(donor=np.repeat(["d1", "d2", "d3"], [1500, 20, 1200]), group=["A"] * 1520 + ["B"] * 1200))
    k1, k2 = runs.cap_cells(obs, "X"), runs.cap_cells(obs, "X")
    assert np.array_equal(k1, k2) and not np.array_equal(k1, runs.cap_cells(obs, "Y"))
    kept = obs.iloc[k1].groupby(["donor", "group"]).size().to_dict()
    assert kept == {("d1", "A"): 1000, ("d2", "A"): 20, ("d3", "B"): 1000}


def test_names_symbols_and_strata():
    names, dup = runs.unique_names(["A", "B", "A", "", "", "A"])
    assert names == ["A", "B", "A-1", "", "-1", "A-2"] and dup == {"A": 3, "": 2}
    # a name the list already holds is skipped (the Census's genes hold SNORD115 twice and SNORD115-1: J34)
    names, dup = runs.unique_names(["SNORD115", "SNORD115-1", "SNORD115", "SNORD115-2", "SNORD115"])
    assert names == ["SNORD115", "SNORD115-1", "SNORD115-3", "SNORD115-2", "SNORD115-4"] and len(set(names)) == 5
    table = dict(WARS1=dict(prev_symbol=["IFI53", "WARS"]), CCN1=dict(prev_symbol=["IGFBP10", "CYR61"]))
    genes, done = runs.renamed(["WARS1", "CCN1", "STAT1"], ["WARS", "STAT1", "CYR61", "IGFBP10"], table)
    assert genes == ["WARS", "CCN1", "STAT1"] and done == {"WARS1": "WARS"}  # CCN1: two previous symbols present
    obs = pd.DataFrame(dict(donor=["a", "b", "c", "d"], group=["H", "H", "C", "C"], sex_label=["f", "m", "f", "m"]))
    assert runs.strata(obs, dict(sex_label="sex"), ("H", "C")) == (["sex_label"], "by sex")
    obs.loc[3, "sex_label"] = "f"
    assert runs.strata(obs, dict(sex_label="sex"), ("H", "C"))[0] == []
    assert runs.strata(obs, {}, ("H", "C")) == ([], "no sex label in the spec")


def test_the_claims_run():
    t = runs.claims_table()
    by = {c["claim"]: c for c in t["claims"]}
    assert len(by) == 30 and {x["claim"] for x in t["not_run"]} == {"R00765:1", "R00765:2", "R00653:3", "R00653:4"}
    assert by["R00653:1"]["passes"] == [1, 2] and by["R00653:1"]["merged_from"] == "R00653:3"
    assert by["R02175:1"]["primary"] == "R02175_emtab" and len(by["R02175:1"]["datasets"]) == 3
    assert by["R01795:2"]["primary"] == "R01795_b" and by["R01795:1"]["direction"] == "two-sided"
    assert by["R01962:2"]["direction"] == "decrease" and sum(c["one_pass"] for c in t["claims"]) == 6


def test_the_streamed_cells_of_a_matrix_market(tmp_path):
    rng = np.random.default_rng(3)
    M = rng.poisson(0.7, size=(7, 9))  # genes x cells
    r, c = np.nonzero(M)
    lines = ["%%MatrixMarket matrix coordinate integer general", f"{M.shape[0]} {M.shape[1]} {len(r)}"]
    lines += [f"{i + 1} {j + 1} {M[i, j]}" for i, j in zip(r, c)]
    p = tmp_path / "m.mtx.gz"
    p.write_bytes(gzip.compress(("\n".join(lines) + "\n").encode()))
    cells = np.array([8, 2, 5])
    X = runs.stream_mtx_cells(p, 7, 9, cells, lambda s: None)
    assert np.array_equal(X.toarray(), M[:, cells].T)


def _dataset(rng, effect=0.0, n_donor=4, n_cell=120, n_genes=40):
    rows, obs = [], []
    for g, grp in enumerate(["ctrl", "case"]):
        for d in range(n_donor):
            depth = rng.uniform(0.8, 1.2)
            lat = rng.normal(size=(n_cell, 1))
            base = rng.gamma(3.0, 1.0, size=n_genes)
            lam = np.outer(np.full(n_cell, depth), base)
            k = 0.4 + (effect if grp == "case" else 0.0)
            lam[:, :6] *= np.exp(k * lat)  # genes 0-5 share a factor: their coordination
            rows.append(rng.poisson(lam))
            for _ in range(n_cell):
                obs.append(dict(group=grp, donor=f"{grp}{d}", sex_label="f" if d % 2 else "m"))
    X = sparse.csr_matrix(np.vstack(rows).astype(float))
    obs = pd.DataFrame(obs)
    obs.index = [f"c{i}" for i in range(len(obs))]
    return X, [f"G{i}" for i in range(n_genes)], obs


def test_the_three_analyses_of_a_pair_and_a_set(tmp_path):
    m = pytest.importorskip("metric_autopsy")
    if m.__version__ != runs.ENGINE_VERSION:
        pytest.skip("another engine")
    rng = np.random.default_rng(7)
    X, names, obs = _dataset(rng, effect=0.6)
    spec = dict(groups=dict(values=["case", "ctrl"]), sex_label="sex")
    logs = []
    pair = dict(claim="T:1", kind="pair", genes=["G0", "G1"], condition=["case"], direction="increase", primary="T",
                one_pass=False)
    r = runs.analyses(X, names, obs, pair, spec, "T", engine=m, log=logs.append, out=tmp_path)
    assert r["groups"] == ["ctrl", "case"] and r["within"] == ["sex_label"]
    assert r["a"]["call"] in E.CALLS and r["b"]["call"] in E.CALLS and r["d"]["verdict"]
    assert r["b"]["design"] == "nested" and set(r["b"]["values"]) == set(obs["donor"])
    assert (tmp_path / "T_1.json").exists()
    rep = json.loads((tmp_path / "T_1.json").read_text())
    assert rep["prereg"]["sesoi"] == runs.SESOI and rep["params"]["groups"] == ["ctrl", "case"]
    # (b)'s margin is (d)'s effective SESOI in the metric's units, where (d) gives one
    if r["d"]["effective_sesoi_raw"]:
        assert abs(r["b"]["margin"] - r["d"]["effective_sesoi_raw"]) < 1e-12
    st = dict(claim="T:2", kind="set", genes=["G0", "G1", "G2", "G3"], condition=["case"], direction="two-sided",
              primary="T", one_pass=True)
    r2 = runs.analyses(X, names, obs, st, spec, "T", engine=m, log=logs.append, out=tmp_path)
    assert r2["caveats"] == list(runs.SET_CAVEATS) and r2["d"]["verdict"]
    miss = dict(st, claim="T:3", genes=["G0", "NOPE"])
    r3 = runs.analyses(X, names, obs, miss, spec, "T", engine=m, log=logs.append)
    assert r3["missing"] == ["NOPE"] and r3["b"]["conclusion"] == "cannot run"


def test_the_report_from_fabricated_results(tmp_path):
    import runs_report as RR
    claims = dict(claims=[dict(claim="P1:1", rid="P1", kind="pair", one_pass=False, primary="D1", datasets=["D1", "D2"]),
                          dict(claim="P1:2", rid="P1", kind="pair", one_pass=False, primary="D1", datasets=["D1"]),
                          dict(claim="P2:1", rid="P2", kind="set", one_pass=True, primary="D3", datasets=["D3"])],
                  not_run=[dict(claim="P3:1", why="no data")])
    (tmp_path / "claims.json").write_text(json.dumps(claims))
    res = tmp_path / "res"
    row = lambda c, d, b, dd, concl: dict(claim=c, dataset=d, a=dict(call="effect"), b=dict(call=b, conclusion=concl),  # noqa: E731
                                          d=dict(call=dd, verdict="X", cause="y"))
    for name, rows in (("D1", [row("P1:1", "D1", "effect", "none", "supports"), row("P1:2", "D1", "effect", "none", "supports")]),
                       ("D2", [row("P1:1", "D2", "none", "none", "does not")]),
                       ("D3", [row("P2:1", "D3", "absent", "absent", "does not")])):
        (res / name).mkdir(parents=True)
        (res / name / "results.json").write_text(json.dumps(dict(results=rows)))
    ctl = [dict(row(f"N1:{i}", "N1", "effect" if i == 0 else "none", "none", "x"), truth="null") for i in range(4)]
    ctl += [dict(row("K1:1", "K1", "effect", "none", "x"), truth="effect")]
    (res / "controls").mkdir()
    (res / "controls" / "results.json").write_text(json.dumps(dict(results=ctl)))
    R = RR.report(res, tmp_path / "claims.json")
    fq = R["first_question"]
    assert fq["per_paper"]["P1"] == dict(claims=2, compared=2, changed=2, paper_changed=True)
    assert fq["per_paper"]["P2"]["paper_changed"] is False and fq["changed"] == 1 and not fq["judged"]
    assert R["count_b"]["claims"] == 2 and R["count_b"]["of"] == 4 and R["count_b"]["papers"] == ["P2", "P3"]
    ex = R["controls"]
    assert ex["r"] == 0.25 and ex["l"] == 1.0 and ex["wrong_b"] == 1 and ex["wrong_d"] == 0
    md = RR.markdown(R)
    assert "| P1:1 | pair | effect | effect (supports) | X (y) | yes |" in md and "not judged" in md
    # the judgment gates: a detection held at INCONCLUSIVE by the default (cause judgment_pending) is an effect when
    # they are resolved (J38); the as-run reading is unchanged
    assert RR.resolved_call(dict(call="none", cause="judgment_pending")) == "effect"
    assert RR.resolved_call(dict(call="against", cause="opposite_direction")) == "against"
    ctl[1]["d"] = dict(call="none", verdict="INCONCLUSIVE", cause="judgment_pending")
    (res / "controls" / "results.json").write_text(json.dumps(dict(results=ctl)))
    R2 = RR.report(res, tmp_path / "claims.json")
    assert R2["controls"]["wrong_d"] == 0 and R2["controls_resolved"]["wrong_d"] == 1
    assert R2["summary"]["negatives_effect_d"] == 0 and R2["summary"]["negatives_effect_d_resolved"] == 1
    assert R2["summary"]["judgment_held_controls"] == ["N1:1"]
    assert "with the judgment gates resolved" in RR.markdown(R2)


def test_a_dataset_run_end_to_end_on_fabricated_files(tmp_path):
    """`run` on a CSV deposit as a spec names it: read, assigned, bounded, every claim's three analyses written."""
    m = pytest.importorskip("metric_autopsy")
    if m.__version__ != runs.ENGINE_VERSION:
        pytest.skip("another engine")
    rng = np.random.default_rng(11)
    X, names, obs = _dataset(rng, effect=0.5, n_cell=60, n_genes=30)
    cells = [f"cell{i}" for i in range(X.shape[0])]
    files = tmp_path / "files"
    files.mkdir()
    pd.DataFrame(X.toarray().T.astype(int), index=names, columns=cells).to_csv(files / "counts.csv.gz")
    pd.DataFrame(dict(state=obs["group"].to_numpy(), patient=obs["donor"].to_numpy()), index=cells).to_csv(files / "meta.csv.gz")
    spec = dict(rid="TST", organism="homo_sapiens", loader="csv_counts",
                files=dict(counts="https://example.org/counts.csv.gz", meta="https://example.org/meta.csv.gz"),
                groups=dict(column="state", values=["case", "ctrl"]), donor="patient", source=None, sex_label=None,
                claims=[dict(id="1", genes=["G0", "G1"]), dict(id="2", genes=["G0", "G1", "G2", "G3"])])
    (tmp_path / "TST.json").write_text(json.dumps(spec))
    claims = dict(claims=[dict(claim="TST:1", rid="TST", id="1", kind="pair", genes=["G0", "G1"], condition=["case"],
                               direction="increase", datasets=["TST"], primary="TST", one_pass=False),
                          dict(claim="TST:2", rid="TST", id="2", kind="set", genes=["G0", "G1", "G2", "G3"],
                               condition=["case"], direction="increase", datasets=["TST"], primary="TST", one_pass=False)],
                  not_run=[])
    (tmp_path / "claims.json").write_text(json.dumps(claims))
    assert runs.run(tmp_path / "TST.json", files, tmp_path / "claims.json", tmp_path / "out", engine=m) == 0
    res = json.loads((tmp_path / "out" / "results.json").read_text())
    assert res["cells"] == X.shape[0] and [r["claim"] for r in res["results"]] == ["TST:1", "TST:2"]
    assert all("error" not in r and r["b"]["design"] == "nested" and r["within"] == [] for r in res["results"])
    assert (tmp_path / "out" / "engine" / "TST_1.json").exists() and (tmp_path / "out" / "run.log").exists()


def test_one_control_per_job_with_its_results_after_every_claim(tmp_path):
    """`controls --only`: one control's claims (J35); the npz as S6 wrote them; the results written after each claim."""
    m = pytest.importorskip("metric_autopsy")
    if m.__version__ != runs.ENGINE_VERSION:
        pytest.skip("another engine")
    sys.path.insert(0, str(HERE.parent / "prereg"))
    import panel as P
    rng = np.random.default_rng(5)
    X, names, obs = _dataset(rng, effect=0.0, n_cell=50, n_genes=25)
    # the Census's shape: donors in both conditions A and B (paired), its columns
    obs = obs.assign(donor_id=obs["donor"].str[-1], group=np.where(obs["group"] == "ctrl", "A", "B"),
                     sex="female", unit=lambda o: o["donor"].str[-1] + " | " + o["group"])
    data = tmp_path / "npz"
    data.mkdir()
    P.save_npz(data / "N1.npz", X, obs[["unit", "group", "donor_id", "sex"]].astype(str), names)
    kobs = pd.DataFrame(dict(ind=obs["donor"].str[-1], stim=np.where(obs["group"] == "A", "ctrl", "stim")))
    P.save_npz(data / "K1.npz", X, kobs.astype(str), names)
    claims = dict(negative=[dict(id="N1", npz_sha256=P.sha256(data / "N1.npz"),
                                 claims=[dict(id="N1p01", kind="pair", genes=["G0", "G1"], higher_in="A"),
                                         dict(id="N1p02", kind="pair", genes=["G2", "G9"], higher_in="B")])],
                  positive=[dict(npz_sha256=P.sha256(data / "K1.npz"),
                                 claims=[dict(id="K1p1", kind="pair", genes=["G0", "G1"], higher_in="stim")])])
    (tmp_path / "claims.json").write_text(json.dumps(claims))
    assert runs.controls(data, tmp_path / "claims.json", tmp_path / "n1", engine=m, only="N1") == 0
    res = json.loads((tmp_path / "n1" / "results.json").read_text())["results"]
    assert [r["claim"] for r in res] == ["N1:N1p01", "N1:N1p02"] and all(r["truth"] == "null" and "error" not in r for r in res)
    assert all(r["b"]["design"] == "paired" for r in res)
    assert runs.controls(data, tmp_path / "claims.json", tmp_path / "k1", engine=m, only="K1") == 0
    res = json.loads((tmp_path / "k1" / "results.json").read_text())["results"]
    assert [r["claim"] for r in res] == ["K1:K1p1"] and res[0]["truth"] == "effect" and res[0]["groups"] == ["ctrl", "stim"]
