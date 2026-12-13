"""Tests of validation v2's second step (v2.md section 11, W2): `truth.py`, the truth about a metric
independent of GATE 4 (v2.md section 3.3, "T1 and T2 as W2 codes them").

`truth.py` never imports the engine (checked below); this file does, to check that T1's construct is the
engine's: GATE 4's estimator of the construct's variance and its mean over units, and the doses of the
coupling probes. The fits are checked against simulations of known models written here, apart from
`truth.py`; the programs against the construct they must move by the SESOI; the truth about metrics against
what each must give (a pair's metric responds to a coupling, a useless one and a marker's metric do not; a
marker's metric responds to a marker's fold); T2's construct against the mixture of the two states.
"""
from __future__ import annotations

import ast
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import comparators as C  # noqa: E402
import truth as T  # noqa: E402

from metric_autopsy import gates as engine_gates  # noqa: E402
from metric_autopsy import injected_signal as engine_signal  # noqa: E402

ALLOWED_IMPORTS = {"__future__", "hashlib", "math", "dataclasses", "numpy", "comparators", "num"}


def test_truth_imports_neither_the_engine_nor_anything_else():
    tree = ast.parse((HERE / "truth.py").read_text())
    seen = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.Import):
            seen |= {a.name for a in node.names}
        elif isinstance(node, ast.ImportFrom):
            seen.add(node.module)
    assert seen <= ALLOWED_IMPORTS, seen - ALLOWED_IMPORTS
    assert not any("metric_autopsy" in s for s in seen)


# --------------------------------------------------------------------------- #
# known models, simulated here (not by truth.py)
# --------------------------------------------------------------------------- #
def simulate_pln(rng, m, s2, tau2, R, donors, cells, depth=5000.0, depth_sd=0.3, prefix="d"):
    """Poisson-lognormal counts of k genes: per donor u ~ N(0, tau2), per cell a size factor and
    eps ~ N(0, D R D); each cell's total is a Poisson rest at the cell's depth plus its counts of the genes."""
    m, s2, tau2 = (np.asarray(x, float) for x in (m, s2, tau2))
    k = len(m)
    Lc = np.linalg.cholesky(np.asarray(R, float) * np.outer(np.sqrt(s2), np.sqrt(s2)))
    Y, tot, don = [], [], []
    for d in range(donors):
        u = rng.normal(0, np.sqrt(tau2))
        size = np.exp(rng.normal(0, depth_sd, cells))
        eps = rng.standard_normal((cells, k)) @ Lc.T
        y = rng.poisson(size[:, None] * np.exp(m + u + eps))
        Y.append(y)
        tot.append(rng.poisson(depth * size) + y.sum(axis=1))
        don += [f"{prefix}{d}"] * cells
    return np.vstack(Y).astype(float), np.concatenate(tot).astype(float), np.array(don)


KNOWN = dict(m=np.log([3.0, 1.0, 6.0]), s2=np.array([0.30, 0.15, 0.50]), tau2=np.array([0.10, 0.05, 0.20]),
             R=np.array([[1.0, 0.5, 0.2], [0.5, 1.0, -0.3], [0.2, -0.3, 1.0]]))
GENES = ("A", "B", "C")


@pytest.fixture(scope="module")
def known_data():
    rng = np.random.default_rng(20261212)
    return simulate_pln(rng, KNOWN["m"], KNOWN["s2"], KNOWN["tau2"], KNOWN["R"], donors=60, cells=300)


@pytest.fixture(scope="module")
def model(known_data):
    Y, tot, don = known_data
    return T.fit_type(Y, tot, don, genes=GENES, name="known")


# --------------------------------------------------------------------------- #
# the construct is the engine's
# --------------------------------------------------------------------------- #
def test_the_biological_log_variance_is_gate_4s():
    rng = np.random.default_rng(1)
    for _ in range(40):
        n = int(rng.integers(3, 300))
        tot = rng.integers(200, 20000, n).astype(float)
        tot[rng.random(n) < 0.05] = 0.0
        lam = tot / tot.mean() * rng.uniform(0.05, 20) * np.exp(rng.normal(0, rng.uniform(0, 1.2), n))
        y = rng.poisson(lam)
        ours, theirs = T.biological_log_variance(y, tot), engine_signal.biological_log_variance(y, tot)
        assert (math.isnan(ours) and math.isnan(theirs)) or ours == theirs
    for y, t in (([1, 2], [10, 10]), ([0, 0, 0], [5, 5, 5]), ([1, 2, 3], [0, 0, 0])):
        assert math.isnan(T.biological_log_variance(y, t)) and math.isnan(engine_signal.biological_log_variance(y, t))


def test_the_fit_s_variance_is_gate_4s_mean_over_units(known_data, model):
    """GATE 4 doses from the mean over a group's units of the estimator (`gates._bio_variances`); T1's
    sigma2 is that mean over the donors."""
    Y, tot, don = known_data
    X = np.column_stack([Y, tot - Y.sum(axis=1)])  # the item's genes and the rest: the same totals
    donors = sorted(set(don))
    units = SimpleNamespace(kind="nested", n_units=len(donors), cells=[np.where(don == d)[0] for d in donors],
                            rep_first=[1] * len(donors), unit_rep=list(range(len(donors))))
    gate4 = engine_gates._bio_variances(X, [0, 1, 2], units, 0)
    assert list(model.bio_var) == gate4


def test_the_doses_are_the_engines_above_its_floor():
    for va, vb in ((0.01, 0.01), (0.05, 0.3), (0.5, 0.02), (1.2, 2.5)):
        for S in (0.02, 0.1, 0.3, 0.7):
            ours = T.coupling_dose(S, [va, vb])
            assert ours["v"] == engine_signal.coupling_strength_for(S, va, vb)["added_variance"]
            assert abs(ours["rise"] - S) < 1e-12
    rng = np.random.default_rng(2)
    for k in (3, 5, 8):
        var = list(rng.uniform(0.01, 2.0, k))
        for S in (0.05, 0.2):
            assert T.coupling_dose(S, var)["v"] == engine_signal.coupling_set_strength_for(S, var)["added_variance"]
            assert T.coupling_dose(S, var)["n_pairs"] == k * (k - 1) // 2
    # below the engine's floor the model's own variances set the dose (the engine floors its estimates)
    ours, theirs = T.coupling_dose(0.1, [0.001, 0.2]), engine_signal.coupling_strength_for(0.1, 0.001, 0.2)
    assert ours["v"] < theirs["added_variance"]
    assert abs(T.coupling_rise(ours["v"], [0.001, 0.2]) - 0.1) < 1e-12
    assert abs(T.coupling_rise(theirs["added_variance"], [0.001, 0.2]) - 0.1) > 1e-3
    for bad in ((0.0, [0.1, 0.1]), (1.0, [0.1, 0.1]), (0.1, [0.1]), (0.1, [0.0, 0.0]), (0.1, [0.1, float("nan")])):
        with pytest.raises(ValueError):
            T.coupling_dose(*bad)


# --------------------------------------------------------------------------- #
# T1's fit
# --------------------------------------------------------------------------- #
def test_the_fit_recovers_a_known_model(known_data, model):
    Y, tot, don = known_data
    assert model.genes == GENES and model.record["donors"] == 60 and not model.record["repaired"]
    assert np.all(np.abs(model.bio_var - KNOWN["s2"]) < 0.05), model.bio_var
    iu = np.triu_indices(3, 1)
    assert np.all(np.abs(model.corr[iu] - KNOWN["R"][iu]) < 0.1), model.corr
    assert np.all(np.abs(model.donor_var - KNOWN["tau2"]) < 0.5 * KNOWN["tau2"] + 0.02), model.donor_var
    # m on the type's scale: counts at the type's mean total, which is the simulation's depth times a constant
    scale = np.log(model.mean_total / 5000.0) - 0.3 ** 2 / 2  # E[size] = e^(0.045): the totals' scale
    assert np.all(np.abs(model.log_mean - (KNOWN["m"] + scale)) < 0.1), (model.log_mean, KNOWN["m"] + scale)


def test_the_fit_refuses_what_it_cannot_fit():
    rng = np.random.default_rng(3)
    Y, tot, don = simulate_pln(rng, [1.0, 1.0], [0.2, 0.2], [0.0, 0.0], np.eye(2), donors=3, cells=30)
    with pytest.raises(ValueError):
        T.fit_type(Y, Y.sum(axis=1) - 1, don, genes=("A", "B"))  # totals below the counts
    with pytest.raises(ValueError):
        T.fit_type(Y, tot, don, genes=("A", "A"))
    with pytest.raises(ValueError):
        T.fit_type(np.column_stack([Y[:, 0], np.zeros(len(Y))]), tot, don, genes=("A", "Z"))  # Z without counts
    few = T.fit_type(Y, tot, np.where(np.arange(len(Y)) < 2, "tiny", don), genes=("A", "B"))
    assert "tiny" in few.record["donors_left_out"]


def test_a_donor_of_a_few_cells_barely_moves_the_copula(known_data, model):
    """The copula's moments are weighted by the donors' cells less one (a donor of 5 cells moved the
    unweighted mean's correlation by -0.37 in this file's first run); sigma2 stays GATE 4's unweighted mean."""
    Y, tot, don = known_data
    rng = np.random.default_rng(6)
    y5 = rng.poisson(np.exp(KNOWN["m"]) * np.array([[0.2, 9.0, 0.1]] * 5))  # five cells, wildly off the model
    with_tiny = T.fit_type(np.vstack([Y, y5]), np.concatenate([tot, y5.sum(axis=1) + 5000]),
                           np.concatenate([don, ["tiny"] * 5]), genes=GENES)
    assert with_tiny.record["donors"] == 61
    assert np.max(np.abs(with_tiny.corr - model.corr)) < 0.005  # unweighted: -0.036
    assert np.all(model.record["corr_se"][np.triu_indices(3, 1)] > 0)


def test_the_copula_is_repaired_where_the_moments_contradict():
    R = np.array([[1.0, 0.95, 0.95], [0.95, 1.0, -0.95], [0.95, -0.95, 1.0]])
    fixed, rec = T.repaired_correlation(R)
    assert rec["repaired"] and np.all(np.linalg.eigvalsh(fixed) > 0) and np.allclose(np.diag(fixed), 1.0)
    clipped, rec = T.repaired_correlation(np.array([[1.0, 1.3], [1.3, 1.0]]))
    assert rec["clipped"] == 1 and clipped[0, 1] == pytest.approx(T.CORR_CLIP)


def test_a_simulated_donor_keeps_a_real_donor_s_cells_and_refits_to_the_model(model):
    d, arms = T.t1_donor(model, 0, 80, None, seed=1)
    cells = arms["reference"]
    rest = cells.totals - cells.counts.sum(axis=1)
    real_rest = model.totals[model.cells_of[d]] - model.counts[model.cells_of[d]].sum(axis=1)
    assert set(rest) <= set(real_rest)
    Y, tot, don = [], [], []
    for i in range(80):
        _, arm = T.t1_donor(model, i, 300, None, seed=5)
        Y.append(arm["reference"].counts)
        tot.append(arm["reference"].totals)
        don += [f"s{i}"] * 300
    again = T.fit_type(np.vstack(Y), np.concatenate(tot), np.array(don), genes=GENES)
    assert np.all(np.abs(again.bio_var - model.bio_var) < 0.05)
    assert np.all(np.abs(again.corr - model.corr) < 0.1)
    assert np.all(np.abs(again.donor_var - model.donor_var) < 0.5 * model.donor_var + 0.03)
    assert np.all(np.abs(again.log_mean - model.log_mean) < 0.1)


# --------------------------------------------------------------------------- #
# T1's program moves the construct by the SESOI
# --------------------------------------------------------------------------- #
@pytest.mark.parametrize("genes", [("A", "B"), ("A", "B", "C")])
def test_the_coupling_moves_the_construct_by_the_sesoi(model, genes):
    program, dose = T.coupling_at(model, 0.1, genes)
    assert dose["rise"] == pytest.approx(0.1, abs=1e-12) and program.genes == genes
    lat = T.t1_latent(model, 200_000, program, seed=7)
    cols = [model.index(g) for g in genes]
    rise = []
    for i in range(len(cols)):
        for j in range(i + 1, len(cols)):
            a, b = cols[i], cols[j]
            rise.append(np.corrcoef(lat["program"][:, a], lat["program"][:, b])[0, 1]
                        - np.corrcoef(lat["reference"][:, a], lat["reference"][:, b])[0, 1])
    assert abs(np.mean(rise) - 0.1) < 0.01
    for c in cols:  # the marginals are equal: the covariance alone differs
        assert lat["program"][:, c].var() == pytest.approx(lat["reference"][:, c].var(), rel=0.02)


def test_the_marker_dose_moves_its_log_mean_by_the_sesoi(model):
    for q in (1.0, 0.4, 0.1):
        for S in (0.05, 0.1, 0.5):
            assert math.log(1 - q + q * T.marker_dose(S, q)["fold"]) == pytest.approx(S, abs=1e-12)
    assert math.log(T.marker_dose(0.1, 1.0, "decrease")["fold"]) == pytest.approx(-0.1, abs=1e-12)
    assert T.marker_dose(0.5, 0.2, "decrease")["fold"] is None  # 1 - e^(-0.5) = 0.39 > 0.2
    assert T.marker_dose(0.5, 1 - math.exp(-0.5), "decrease")["fold"] == pytest.approx(0.0, abs=1e-12)
    dose = T.marker_dose(0.2, 0.4)
    _, arms = T.t1_donor(model, 0, 200_000, T.Marker("C", dose["fold"], 0.4), seed=11)
    c = model.index("C")
    ratio = arms["program"].counts[:, c].mean() / arms["reference"].counts[:, c].mean()
    assert math.log(ratio) == pytest.approx(0.2, abs=0.01)
    with pytest.raises(ValueError):
        T.marker_dose(0.0)


# --------------------------------------------------------------------------- #
# the truth about metrics
# --------------------------------------------------------------------------- #
def _metrics(seed=0):
    return {"norm_pearson": (C.Metric("norm_pearson"), ("A", "B")), "mi_3bin": (C.Metric("mi_3bin"), ("A", "B")),
            "set": (C.Metric("set_norm_pearson"), ("A", "B", "C")),
            "constant": (C.Metric("constant"), ("A",)), "random": (C.Metric("random", rng=T.stream(seed, "random")), ("A",)),
            "marker_A": (C.Metric("marker_log1p_cp10k"), ("A",)), "counts_A": (C.Metric("marker_mean_counts"), ("A",))}


@pytest.fixture(scope="module")
def coupled_truth(model):
    program, _ = T.coupling_at(model, 0.15, ("A", "B"))
    return T.truth_t1(model, _metrics(), program, n_cells=300, n_donors=400, seed=3)


def test_a_pair_s_metrics_respond_to_its_coupling(coupled_truth):
    for name in ("norm_pearson", "mi_3bin", "set"):
        r = coupled_truth[name]
        assert r["share_valid"] == 1.0 and r["response"] > 4 * r["se"], (name, r)
    assert coupled_truth["set"]["response"] < coupled_truth["norm_pearson"]["response"]  # one pair of three


def test_useless_and_marker_metrics_do_not_respond_to_a_coupling(coupled_truth):
    assert coupled_truth["constant"]["response"] == 0.0
    for name in ("random", "marker_A", "counts_A"):
        r = coupled_truth[name]
        assert abs(r["response"]) < 4 * r["se"], (name, r)


def test_a_marker_s_metrics_respond_to_its_fold_in_either_direction(model):
    metrics = {"log1p": (C.Metric("marker_log1p_cp10k"), ("C",)), "counts": (C.Metric("marker_mean_counts"), ("C",))}
    for direction in ("increase", "decrease"):
        dose = T.marker_dose(0.2, 0.4 if direction == "increase" else 1.0, direction)
        res = T.truth_t1(model, metrics, T.Marker("C", dose["fold"], dose["share"]), n_cells=200, n_donors=150,
                         seed=4)
        for name, r in res.items():
            assert r["response"] > 5 * r["se"] and r["sign"] == (1 if direction == "increase" else -1), (name, r)
        relative = res["counts"]["response"] / res["counts"]["mean_reference"]
        assert relative == pytest.approx(math.expm1(0.2) if direction == "increase" else -math.expm1(-0.2), rel=0.15)


def test_the_draws_are_keyed_by_the_item_not_by_the_metric(model):
    program, _ = T.coupling_at(model, 0.1, ("A", "B"))
    one = {"np": (C.Metric("norm_pearson"), ("A", "B"))}
    two = dict(one, mi=(C.Metric("mi_3bin"), ("A", "B")))
    a = T.truth_t1(model, one, program, n_cells=100, n_donors=20, seed=9)
    b = T.truth_t1(model, two, program, n_cells=100, n_donors=20, seed=9)
    c = T.truth_t1(model, one, program, n_cells=100, n_donors=20, seed=10)
    assert a["np"] == b["np"] and a["np"] != c["np"]
    with pytest.raises(ValueError):
        T.truth_t1(model, {"x": (C.Metric("norm_pearson"), ("A", "Q"))}, program, n_cells=10, n_donors=2)
    with pytest.raises(TypeError):
        T.truth_t1(model, {"x": "norm_pearson"}, program, n_cells=10, n_donors=2)


def test_the_classes():
    assert T.truth_class(1.2, 1.0) == "valid" and T.truth_class(1.19, 1.0) == "ambiguous"
    assert T.truth_class(0.8, 1.0) == "blind" and T.truth_class(0.81, 1.0) == "ambiguous"
    assert T.truth_class(-0.5, 1.0) == "blind" and T.truth_class(float("nan"), 1.0) == "unmeasured"
    with pytest.raises(ValueError):
        T.truth_class(1.0, 0.0)


# --------------------------------------------------------------------------- #
# T2: mixtures of real cells in two states
# --------------------------------------------------------------------------- #
STATE_A = dict(m=np.log([8.0, 6.0]), s2=np.array([0.30, 0.35]), tau2=np.array([0.02, 0.02]), R=np.eye(2))
STATE_B = dict(m=np.log([2.0, 1.6]), s2=np.array([0.30, 0.25]), tau2=np.array([0.02, 0.02]), R=np.eye(2))


@pytest.fixture(scope="module")
def two_states():
    rng = np.random.default_rng(42)
    ya, ta, da = simulate_pln(rng, STATE_A["m"], STATE_A["s2"], STATE_A["tau2"], STATE_A["R"], donors=30, cells=200)
    yb, tb, db = simulate_pln(rng, STATE_B["m"], STATE_B["s2"], STATE_B["tau2"], STATE_B["R"], donors=30, cells=200)
    db = db.copy()
    keep = ~((db == "d0") & (np.arange(len(db)) >= 5))  # donor d0 keeps 5 state-B cells only
    Y = np.vstack([ya, yb[keep]])
    tot = np.concatenate([ta, tb[keep]])
    don = np.concatenate([da, db[keep]])
    st = np.array(["on"] * len(ya) + ["off"] * int(keep.sum()))
    return T.fit_states(Y, tot, don, st, genes=("A", "B"), labels=("on", "off"), name="mix", min_cells=10)


def test_t2_keeps_the_donors_with_both_states(two_states):
    assert "d0" not in two_states.donors and "d0" in two_states.record["donors_left_out"]
    assert len(two_states.donors) == 29


def test_t2_s_construct_is_the_mixture_s(two_states):
    rng = np.random.default_rng(8)
    for p in (0.0, 0.2, 0.5, 0.9):
        n = 200_000
        in_a = rng.random(n) < p
        za = rng.standard_normal((n, 2)) @ two_states.a.factor().T + two_states.a.log_mean
        zb = rng.standard_normal((n, 2)) @ two_states.b.factor().T + two_states.b.log_mean
        z = np.where(in_a[:, None], za, zb)
        assert np.corrcoef(z[:, 0], z[:, 1])[0, 1] == pytest.approx(T.t2_construct(two_states, p), abs=0.01)
    # the states are uncorrelated (within the fit's error): the mixture's coupling comes from delta delta^T
    se = two_states.b.record["corr_se"][0, 1]
    assert 0 < se < 0.1 and abs(T.t2_construct(two_states, 0.0)) < 4 * se
    assert T.t2_construct(two_states, 0.5) > 0.5


def test_t2_s_dose_and_the_truth_at_it(two_states):
    dose = T.t2_dose(two_states, 0.1, p0=0.0)
    assert dose is not None and abs(dose["change"]) == pytest.approx(0.1, abs=1e-6) and dose["sign"] == 1
    metrics = {"np": (C.Metric("norm_pearson"), ("A", "B")), "const": (C.Metric("constant"), ("A",))}
    res = T.truth_t2(two_states, metrics, p=dose["p"], p0=0.0, n_cells=300, n_donors=150, seed=2,
                     sign=dose["sign"])
    assert res["np"]["response"] > 5 * res["np"]["se"] and res["const"]["response"] == 0.0
    assert T.t2_dose(two_states, 0.99, p0=0.0) is None
    assert T.t2_dose(two_states, 0.1, kind="marker", gene="A", p0=0.0)["sign"] == 1  # A is higher in "on"


def test_t2_s_donor_specific_proportions(two_states):
    pds, n_a = [], []
    for i in range(60):
        _, arms = T.t2_donor(two_states, i, 100, {"program": 0.4, "reference": 0.0}, seed=1, kappa=5.0)
        pds.append(arms["program"][1])
        assert arms["reference"][1] == 0.0
    assert np.std(pds) > 0.1 and 0.25 < np.mean(pds) < 0.55
    for i in range(10):
        _, arms = T.t2_donor(two_states, i, 100, {"program": 0.4}, seed=1)
        assert arms["program"][1] == 0.4
