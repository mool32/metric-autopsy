"""Tests of W3's code (validation/prereg_v2/plan_w3.md): `w3_loy.py` (LOY in OneK1K called from DNA) and `w3_tms.py`
(the Tabula Muris Senis mice shared by FACS and droplet), on fabricated inputs only: nothing is fetched, no Census is
opened. Neither file imports the engine (checked below).
"""
from __future__ import annotations

import ast
import gzip
import math
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import truth as T  # noqa: E402
import w3_loy as L  # noqa: E402
import w3_report as R  # noqa: E402
import w3_tms as M  # noqa: E402

ALLOWED = {
    "w3_loy.py": {"__future__", "argparse", "gzip", "hashlib", "io", "json", "math", "sys", "time", "zlib", "pathlib",
                  "numpy", "pandas", "comparators", "truth", "urllib.request", "cellxgene_census", "scipy"},
    "w3_tms.py": {"__future__", "argparse", "hashlib", "json", "re", "pathlib", "pandas", "cellxgene_census"},
    "w3_report.py": {"__future__", "argparse", "hashlib", "json", "pathlib"},
}


@pytest.mark.parametrize("name", sorted(ALLOWED))
def test_w3_files_import_neither_the_engine_nor_anything_else(name):
    seen = set()
    for node in ast.walk(ast.parse((HERE / name).read_text())):
        if isinstance(node, ast.Import):
            seen |= {a.name for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            seen.add(node.module)
    assert seen <= ALLOWED[name], seen - ALLOWED[name]
    assert not any("metric_autopsy" in s for s in seen)


@pytest.fixture(scope="module")
def fab(tmp_path_factory):
    out = tmp_path_factory.mktemp("w3")
    truth = L.synthetic_inputs(out / "inputs")
    return out, truth


# --------------------------------------------------------------------------- #
# fetch-report: the stream, resumed and filtered, checked against the header
# --------------------------------------------------------------------------- #
def test_the_report_is_filtered_the_same_with_and_without_a_dropped_connection(fab):
    out, _ = fab
    src = out / "inputs" / "report.txt.gz"
    a = L.fetch_report("file", out / "a.tsv.gz", opener=L._file_opener(src), chunk=1 << 12, say=lambda *x: None)
    b = L.fetch_report("file", out / "b.tsv.gz", opener=L._file_opener(src, fail_at=src.stat().st_size // 2),
                       chunk=1 << 12, say=lambda *x: None)
    assert a["retries"] == 0 and b["retries"] == 1
    assert a["data_lines"] == a["expected_lines"] == b["data_lines"]
    assert gzip.open(out / "a.tsv.gz").read() == gzip.open(out / "b.tsv.gz").read()
    text = gzip.open(out / "a.tsv.gz", "rt").read().splitlines()
    assert text[0].startswith("SNP Name\t") and all(x.startswith(("Y:", "21:")) for x in text[1:])
    assert a["kept_lines"] == len(text) - 1


def test_a_truncated_or_multi_member_report(tmp_path, fab):
    out, _ = fab
    raw = gzip.open(out / "inputs" / "report.txt.gz").read()
    cut = tmp_path / "cut.gz"
    cut.write_bytes(gzip.compress(raw[: len(raw) * 2 // 3]))
    with pytest.raises(RuntimeError):
        L.fetch_report("file", tmp_path / "c.tsv.gz", opener=L._file_opener(cut), say=lambda *x: None)
    half = raw.index(b"\n", len(raw) // 2) + 1
    multi = tmp_path / "multi.gz"
    multi.write_bytes(gzip.compress(raw[:half]) + gzip.compress(raw[half:]))
    rec = L.fetch_report("file", tmp_path / "m.tsv.gz", opener=L._file_opener(multi), chunk=1 << 10,
                         say=lambda *x: None)
    assert rec["data_lines"] == rec["expected_lines"]


# --------------------------------------------------------------------------- #
# dna: the call against the planted shares
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def dna(fab):
    out, truth = fab
    L.fetch_report("file", out / "kept.tsv.gz", opener=L._file_opener(out / "inputs" / "report.txt.gz"),
                   say=lambda *x: None)
    return L.dna_call(L.read_kept_rows(out / "kept.tsv.gz"), L.read_series_matrix(out / "inputs" / "series_matrix.txt.gz"))


def test_the_series_matrix_and_the_primary_samples(fab):
    """GEO lists a second genotyping ('1_2') without an individual id or gender, its characteristics in other rows:
    each sample's are read by key, and the second genotyping is taken as sample 1's individual."""
    out, _ = fab
    raw = L.read_series_matrix(out / "inputs" / "series_matrix.txt.gz")
    assert raw.set_index("sample_id").loc["1_2", ["individual", "gender"]].tolist() == ["", ""]
    assert raw.set_index("sample_id").loc["1", ["individual", "gender"]].tolist() == ["1_1", "Male"]
    s = L.primary_samples(raw)
    assert set(s.columns) >= {"gsm", "sample_id", "individual", "gender", "primary", "inferred_from"}
    twice = s[s["individual"] == "1_1"]
    assert sorted(twice["sample_id"]) == ["1", "1_2"]
    assert twice.loc[twice["primary"], "sample_id"].tolist() == ["1"]
    assert twice.set_index("sample_id").loc["1_2", "inferred_from"] == "1"


def test_the_dna_call_finds_the_planted_shares(fab, dna):
    _, truth = fab
    s = dna["samples"]
    prim = s[s["primary"]].set_index("individual")
    err = []
    for ind, f in truth["f_true"].items():
        if truth["gender"][ind] == "Male":
            assert prim.loc[ind, "male_by_dna"]
            err.append(prim.loc[ind, "f_dna"] - f)
        else:
            assert not prim.loc[ind, "male_by_dna"]
    # the fabricated noise gives f an SD of about 0.011 (probes' SD 0.05; 60 MSY and 120 chromosome 21 probes)
    assert abs(np.mean(err)) < 0.006 and np.std(err) < 0.02 and np.max(np.abs(err)) < 0.06
    sm = dna["summary"]
    assert sm["sex_concordance_all_primary"] == 1.0 and sm["n_duplicate_men"] == 3
    assert sm["duplicates_male_sd"] < 0.02
    kept = dna["probes"].loc[dna["probes"]["kept"], "snp"]
    pos = kept.str.extract(r":(\d+)", expand=False).astype(int)
    assert len(kept) == 60 and (pos < 20_000_000).all()  # the X-homologous probes (present in women) are dropped
    assert sm["n_msy_probes"] == 68  # the 60 MSY and 8 X-homologous probes; the PAR's are outside the window


def test_f_from_mlrr_is_danielssons():
    for f in (0.0, 0.1, 0.3, 0.6):
        m = 0.5 * math.log2(1 - f)
        assert 1 - 2 ** (2 * m) == pytest.approx(f, abs=1e-12)


# --------------------------------------------------------------------------- #
# the premise: a share f of cells without Y raises the construct as L = -log(1 - f)
# --------------------------------------------------------------------------- #
def test_a_share_without_y_adds_minus_log_one_minus_f_to_the_moments():
    rng = np.random.default_rng(3)
    n = 200_000
    tot = rng.integers(3000, 9000, n).astype(float)
    s = tot / tot.mean()
    z = rng.standard_normal((n, 2)) @ np.linalg.cholesky(np.array([[0.25, 0.05], [0.05, 0.2]])).T
    lam = s[:, None] * np.exp(np.log([6.0, 2.0]) + z)
    y = rng.poisson(lam).astype(float)
    base_c = T.log_covariance(y[:, 0], y[:, 1], tot)
    base_v = T.biological_log_variance(y[:, 0], tot)
    for f in (0.1, 0.3):
        keep = rng.random(n) >= f
        yf = y * keep[:, None]
        L_ = -math.log(1 - f)
        assert T.log_covariance(yf[:, 0], yf[:, 1], tot) - base_c == pytest.approx(L_, abs=0.02)
        assert T.biological_log_variance(yf[:, 0], tot) - base_v == pytest.approx(L_, abs=0.03)


def test_ranks_spearman_and_the_permutation_tests():
    x = np.array([1.0, 2.0, 2.0, 3.0, 5.0])
    assert L.ranks(x).tolist() == [1.0, 2.5, 2.5, 4.0, 5.0]
    rng = np.random.default_rng(1)
    a = rng.normal(size=60)
    assert L.spearman(a, 2 * a + 1) == pytest.approx(1.0)
    assert L.perm_spearman(a, a + rng.normal(0, 0.3, 60), n_perm=500)["p"] < 0.01
    assert L.perm_spearman(a, -a, n_perm=500)["p"] > 0.9
    assert L.perm_difference(a + 2, a, n_perm=500)["p"] < 0.01
    assert L.perm_difference(a, a + 2, n_perm=500)["p"] > 0.9


# --------------------------------------------------------------------------- #
# analyse: the pass, on the fabricated cohort and where the call cannot be matched
# --------------------------------------------------------------------------- #
@pytest.fixture(scope="module")
def cells(fab):
    out, _ = fab
    return (pd.read_csv(out / "inputs" / "cells.csv.gz", dtype={"donor_id": str}),
            pd.read_csv(out / "inputs" / "donors.csv", dtype={"donor_id": str}))


def test_the_fabricated_cohort_passes_in_every_type(dna, cells):
    res = L.analyse(dna["samples"], dna["summary"], cells[0], cells[1], say=lambda *x: None, n_perm=500)
    assert res["check_i"]["passes"] and res["check_i"]["match_rate"] == 1.0
    assert res["anchors"] == list(L.TYPES)
    for ct, t in res["types"].items():
        assert t["loy"] >= L.MIN_GROUP and t["none"] >= L.MIN_GROUP
        assert t["dose_response"]["rho"] > 0.5 and t["groups"]["diff"] > 0
        assert t["detection"]["loy"]["DDX3Y"] < t["detection"]["none"]["DDX3Y"]
    assert res["expression_call"]["spearman_with_f_dna"] > 0.5


def test_no_anchor_where_the_men_cannot_be_matched(dna, cells):
    c, d = cells
    d2 = d.assign(donor_id="x" + d["donor_id"])
    res = L.analyse(dna["samples"], dna["summary"], c.assign(donor_id="x" + c["donor_id"]), d2,
                    say=lambda *x: None, n_perm=100)
    assert not res["check_i"]["passes"] and res["check_i"]["match_rate"] == 0.0 and res["anchors"] == []


def test_no_anchor_without_a_premise(dna, cells):
    """Cells whose Y genes are present in every cell whatever f: the design holds, the premise does not."""
    c, d = cells
    rng = np.random.default_rng(5)
    c2 = c.copy()
    for g in L.PAIR:
        c2[g] = rng.poisson(np.where(g == "RPS4Y1", 6.0, 1.5) * c2["raw_sum"] / c2["raw_sum"].mean())
    res = L.analyse(dna["samples"], dna["summary"], c2, d, say=lambda *x: None, n_perm=300)
    assert res["check_i"]["passes"] and res["anchors"] == []
    assert all(t["design_passes"] and not t["premise_passes"] for t in res["types"].values())


# --------------------------------------------------------------------------- #
# w3_tms
# --------------------------------------------------------------------------- #
def test_tms_ids_are_parsed_in_both_formats():
    assert M.parse_id("24_58_M") == [(24, 58, "M")] and M.parse_id("24-M-58") == [(24, 58, "M")]
    assert M.parse_id("3_10_M/3_11_M") == [(3, 10, "M"), (3, 11, "M")]
    assert M.parse_id("mouse X") == [] and M.parse_id("3_10_M/x") == []
    assert M.stage_agrees(24, "20 month-old stage and over") and not M.stage_agrees(18, "20 month-old stage and over")
    assert M.stage_agrees(3, "3 month-old stage") and M.stage_agrees(3, "embryonic stage") is None


def test_tms_shared_mice_and_the_pass():
    res = M.analyse(M.synthetic_counts(), say=lambda *x: None)["outcome"]
    assert res["shared"] == 4 and res["shared_qualifying"] == 3 and res["passes"]
    assert res["passing_groups"] == ["18 to 30 months", "24 months"]
    assert [x["donor_id"] for x in res["unparsed"]] == ["mouse X"]
    assert [x["donor_id"] for x in res["mismatched"]] == ["21-F-55"]
    none = M.synthetic_counts()
    none = none[~((none["assay"] == M.DROPLET) & none["donor_id"].str.startswith("24-"))]
    res = M.analyse(none, say=lambda *x: None)["outcome"]
    assert not res["passes"] and res["shared_qualifying"] == 0


# --------------------------------------------------------------------------- #
# w3_report: the results branches read, checked against SHA256SUMS
# --------------------------------------------------------------------------- #
def _branch(root, files: dict):
    import hashlib
    import json
    for name, obj in files.items():
        p = root / name
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(obj, default=float) if not isinstance(obj, str) else obj)
    lines = [f"{hashlib.sha256((root / n).read_bytes()).hexdigest()}  ./{n}" for n in sorted(files)]
    (root / "SHA256SUMS").write_text("\n".join(lines) + "\n")


def test_the_report_reads_both_branches_and_refuses_a_changed_file(tmp_path, dna, cells):
    ana = L.analyse(dna["samples"], dna["summary"], cells[0], cells[1], say=lambda *x: None, n_perm=200)
    fetch = dict(bytes=1000, retries=0, data_lines=10, expected_lines=10, kept_lines=4, sha256_of_bytes="ab")
    loy, tms = tmp_path / "loy", tmp_path / "tms"
    _branch(loy, {"fetch.json": fetch, "dna/dna.json": dna["summary"],
                  "analysis/outcome.json": {k: v for k, v in ana.items() if k != "men"}, "README.md": "x"})
    t = M.analyse(M.synthetic_counts(), say=lambda *x: None)["outcome"]
    _branch(tms, {"analysis/outcome.json": t, "README.md": "y",
                  "census/census.json": dict(release="SYNTHETIC", datasets=2, primary_cells=10)})
    R.main(["--loy", str(loy), "--tms", str(tms), "--out", str(tmp_path / "w3")])
    text = (tmp_path / "w3" / "report.md").read_text()
    assert "**Anchors:** natural killer cell" in text and "passes** (18 to 30 months, 24 months)" in text
    (loy / "README.md").write_text("changed")
    with pytest.raises(SystemExit):
        R.main(["--loy", str(loy), "--out", str(tmp_path / "w3b")])


def test_positions_are_read_from_both_name_forms_and_a_false_duplicate_is_refused(fab):
    out, _ = fab
    rows = L.read_kept_rows(out / "kept_for_names.tsv.gz") if (out / "kept_for_names.tsv.gz").exists() else None
    if rows is None:
        L.fetch_report("file", out / "kept_for_names.tsv.gz", opener=L._file_opener(out / "inputs" / "report.txt.gz"),
                       say=lambda *x: None)
        rows = L.read_kept_rows(out / "kept_for_names.tsv.gz")
    y = rows[rows["chrom"] == "Y"]
    assert y["snp"].str.contains("-T-C").any() and y["pos"].notna().all()
    assert set(rows.loc[rows["chrom"] == "21", "pos"].dropna().astype(int)) == {10_000_000 + 1000 * k for k in range(120)}
    # a second genotyping whose genotypes are another individual's: not counted as the same individual
    swapped = rows.copy()
    s12 = swapped["sample_id"] == "1_2"
    other = rows[rows["sample_id"] == "40"].set_index("snp")["baf"]
    swapped.loc[s12, "baf"] = swapped.loc[s12, "snp"].map(other).to_numpy()
    res = L.dna_call(swapped, L.read_series_matrix(out / "inputs" / "series_matrix.txt.gz"))
    pair = next(x for x in res["summary"]["duplicates"] if "1_2" in x["samples"])
    assert not pair["same_individual"] and pair["agreement"] < 0.95
    assert res["summary"]["n_duplicate_men"] == 2
