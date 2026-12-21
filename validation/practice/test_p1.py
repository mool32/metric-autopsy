"""Tests of P1's code (validation/practice/plan_p1.md) on fabricated data: the cards, the donors' roles and halves, the
cells kept, the marker metric against comparators', the scoring and the report, and two cards end to end with the
engine of 5a89f98 where it is installed."""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import p1 as P  # noqa: E402

sys.path.insert(0, str(HERE.parent / "prereg_v2"))
import comparators as C  # noqa: E402


def test_the_cards():
    cs = P.cards()
    assert len(cs) == 25 and len({c["id"] for c in cs}) == 25
    truths = [c["truth"] for c in cs]
    assert truths.count("detect") == 6 and truths.count("blind") == 1 and truths.count("null") == 18
    assert {c["direction"] for c in cs if c["id"].startswith("P2")} == {"decrease"}
    p1b = next(c for c in cs if c["id"] == "P1b")
    assert p1b["metric"] == "norm_pearson" and p1b["groups"] == ["none", "loy"] and p1b["direction"] == "increase"
    n = next(c for c in cs if c["id"] == "N1_s2_P2_nk")
    assert n["split"] == 2 and n["split_of"] == "none" and n["type"] == "nk" and n["truth"] == "null"


def test_roles_and_halves():
    dna = pd.DataFrame({"f_dna": [0.3, 0.0, 0.05, np.nan, 0.0, 0.0], "male_by_dna": [True, True, True, False, False, True],
                        "mlrr_y": [-0.25, 0.01, -0.03, -3.2, -3.4, 0.0],
                        "gender": ["Male", "Male", "Male", "Female", "Female", "Female"]},
                       index=["a", "b", "c", "d", "e", "f"])
    sex = {"a": "male", "b": "male", "c": "male", "d": "female", "e": "male", "f": "female", "g": "male"}
    r = P.roles(sex, dna)
    assert r == {"a": "loy", "b": "none", "c": "between", "d": "woman", "e": "", "f": "", "g": ""}
    donors = [f"d{i}" for i in range(11)]
    h1, h1b, h2 = P.split(donors, 1), P.split(donors[::-1], 1), P.split(donors, 2)
    assert h1 == h1b and h1 != h2 and sorted(h1.values()).count("half1") == 5


def test_card_groups_and_cells_kept():
    obs = pd.DataFrame({"donor": ["a"] * 60 + ["b"] * 250 + ["c"] * 40 + ["d"] * 80,
                        "role": ["loy"] * 60 + ["none"] * 250 + ["none"] * 40 + ["woman"] * 80})
    rows = P.cap_cells(obs, "mono")
    kept = obs.iloc[rows]
    assert kept["donor"].value_counts().to_dict() == {"b": 200, "d": 80, "a": 60}
    assert np.array_equal(rows, P.cap_cells(obs, "mono")) and not np.array_equal(rows, P.cap_cells(obs, "nk"))
    cs = {c["id"]: c for c in P.cards()}
    assert P.card_groups(cs["P1a"], kept) == {"a": "loy", "b": "none"}
    assert P.card_groups(cs["P3a"], kept) == {"a": "men", "b": "men", "d": "women"}
    assert set(P.card_groups(cs["N2_s1_P3a"], kept)) == {"d"}


def test_the_marker_metric_is_comparators():
    from scipy import sparse
    rng = np.random.default_rng(1)
    X = rng.poisson(2.0, (50, 6)).astype(float)
    X[3] = 0
    names = [f"g{i}" for i in range(6)]

    class D:
        pass
    for mat in (X, sparse.csr_matrix(X)):
        d = D()
        d.X, d.var_names = mat, names
        ours = P.marker_log1p_cp10k(d, genes=["g2"])
        theirs = C.Metric("marker_log1p_cp10k")(C.PerCell.from_matrix(mat, names, ["g2"]))
        assert ours == theirs


def test_the_scoring_and_the_report(tmp_path):
    assert P.correct("detect", "effect") and not P.correct("detect", "none")
    assert P.correct("blind", "none") and not P.correct("blind", "absent") and not P.correct("blind", "effect")
    assert P.correct("null", "absent") and not P.correct("null", "against")
    cs = P.cards()
    for c in cs:
        call = "effect" if c["truth"] == "detect" else "none"
        res = dict(card=c, donors={c["groups"][0]: 10, c["groups"][1]: 10}, cells=100, a=dict(call=call),
                   b=dict(call=call, tier="permutation"),
                   d=dict(call=call, verdict="SUPPORTED (provisional until replicated)" if call == "effect" else "X",
                          cause="provisional" if call == "effect" else "effect_inconclusive"))
        (tmp_path / f"{c['id']}_card.json").write_text(json.dumps(res))
    sc = P.report(tmp_path, tmp_path / "out")
    assert sc["engine_works"] and sc["tally"]["d"] == dict(detect=6, detect_of=6, null_false=0, null_of=18, blind="none")
    assert "**yes**" in (tmp_path / "out" / "report.md").read_text()
    assert next(r for r in sc["rows"] if r["id"] == "P1a")["d_default"] == "INCONCLUSIVE (judgment_pending)"


def test_two_cards_end_to_end_with_the_engine(tmp_path):
    m = pytest.importorskip("metric_autopsy")
    if m.__version__ not in P.ENGINE_VERSIONS:
        pytest.skip("another engine")
    P.synthetic_data(tmp_path / "data", n_genes=60, cells=60)
    X, obs, names = P.load_type(tmp_path / "data", "mono")
    cs = {c["id"]: c for c in P.cards()}
    for cid in ("P3a", "N2_s1_P3a"):
        res = P.run_card(cs[cid], X, names, obs, engine=m, out=tmp_path / "cards", n_perm=100, n_perm_cells=99,
                         say=lambda *x: None)
        assert set(res) >= {"a", "b", "d"} and (tmp_path / "cards" / f"{cid}_engine.json").exists()
    assert res["donors"] == {"half1": 6, "half2": 6}
