"""Validation v2's truth about a metric, independent of GATE 4 (v2.md section 3.3, "T1 and T2 as W2 codes
them"; section 11, W2).

T1, a latent program in a model fitted to a background. Per cell type, a Poisson-lognormal model of a pool
item's genes: a cell's count of gene g is Poisson with mean s_c exp(m_g + u_dg + eps_cg), where s_c is the
cell's total over the type's mean total, u_dg ~ N(0, tau2_g) the donor's effect and eps_c ~ N(0, D R D) the
cell's log expected expression within its donor (sigma2_g on the diagonal, the construct's variance; R the
background's Gaussian copula). It is fitted by moments within donors, with GATE 4's own estimator of the
construct's variance. Its program is a shared Gaussian factor of variance v on the coupled genes' log expected
expression against a sham of independent factors (the covariance alone differs), or a marker's fold in a
share of the cells; the dose is the program at the SESOI's construct change.

T2, mixtures of real cells: a simulated donor draws one real donor's own cells of two states in a proportion
p (or Beta(kappa p, kappa (1 - p)) per donor). Its construct is the mixture's, from each state's T1 fit (the
law of total covariance); its dose is the proportion at which the construct has moved by the SESOI.

The truth about a metric on a pool item is its population response at the dose: the mean over simulated
donors of the metric on the program's draw less the reference's, with common random numbers, oriented by the
program's direction. The classes cut it at 0.8 and 1.2 x a bound that v2 leaves open (Q1, W6).

Every draw comes from a stream keyed by the seed, the background, the item's genes, the draw's purpose and the
simulated donor's index: never by the arm, whose draws are common, nor by the metric, so every metric of an
item is read on the same draws. This file imports numpy and this directory's
`comparators` and `num` only, never the engine. `test_v2_w2.py` checks the construct against the engine's
rules (the biological log variance, the doses) and the fits and draws against simulations of known models.
"""
from __future__ import annotations

import hashlib
import math
from dataclasses import dataclass, field

import numpy as np

from comparators import Metric, PerCell
from num import beta_ppf

VALID_AT, BLIND_AT = 1.2, 0.8   # D5: valid at >= 1.2 x the bound, blind at <= 0.8 x (v1's, v1.md section 3.2)
CORR_CLIP = 0.99                # the copula's correlations (and the moments' ratios) are clipped to +-0.99
EIG_FLOOR = 1e-6                # the copula's smallest eigenvalue after its repair
MIN_DONOR_CELLS = 3             # a donor's cells for its moments (GATE 4's estimator needs 3)
ARMS = ("program", "reference")


# --------------------------------------------------------------------------- #
# keyed streams
# --------------------------------------------------------------------------- #
def _canon(k):
    if isinstance(k, (tuple, list)):
        return tuple(_canon(x) for x in k)
    if isinstance(k, np.integer):
        return int(k)
    if isinstance(k, np.floating):
        return float(k)
    return k


def stream(seed: int, *key) -> np.random.Generator:
    """A generator keyed by the seed and `key` (the background, the item's genes, the arm, a donor's index):
    the same key gives the same draws in every run and on every machine."""
    digest = hashlib.sha256(repr((int(seed),) + _canon(key)).encode()).digest()
    words = [int.from_bytes(digest[i:i + 4], "little") for i in range(0, 32, 4)]
    return np.random.default_rng([int(seed) & 0xFFFFFFFF] + words)


# --------------------------------------------------------------------------- #
# the moments within one donor
# --------------------------------------------------------------------------- #
def biological_log_variance(counts, totals) -> float:
    """GATE 4's estimator of the construct's variance, coded apart (v0.4's
    `injected_signal.biological_log_variance`; `test_v2_w2.py` checks it number for number): the variance of
    a gene's log expected expression across cells, the counting noise removed, by the Poisson-lognormal
    method of moments on the counts scaled to the cells' mean depth,
    exp(var) - 1 = (Var(x) - mean(x) mean(1/s)) / mean(x)^2 with x = count / s and s = total / mean total.
    NaN with fewer than 3 cells of positive total, or without counts."""
    y = np.asarray(counts, float)
    t = np.asarray(totals, float)
    ok = t > 0
    y, t = y[ok], t[ok]
    if len(y) < 3:
        return float("nan")
    s = t / t.mean()
    x = y / s
    mu = float(x.mean())
    if mu <= 0:
        return float("nan")
    excess = (float(x.var(ddof=1)) - mu * float(np.mean(1.0 / s))) / mu ** 2
    return float(np.log1p(max(excess, 0.0)))


def log_covariance_matrix(counts, totals) -> np.ndarray:
    """Every pair's covariance of log expected expression within one donor, by the Poisson-lognormal moments:
    log(1 + Cov(x_i, x_j) / (mean x_i mean x_j)), x = count / s, s = total / mean total (independent Poisson
    noise adds nothing off the diagonal); the ratio floored at -0.99. The diagonal is NaN (the variance is
    `biological_log_variance`'s, with its Poisson correction), and so is a gene without counts, or every
    entry with fewer than 3 cells of positive total."""
    Y = np.asarray(counts, float)
    Y = Y[:, None] if Y.ndim == 1 else Y
    t = np.asarray(totals, float)
    ok = t > 0
    Y, t = Y[ok], t[ok]
    k = Y.shape[1]
    out = np.full((k, k), np.nan)
    if len(t) < 3:
        return out
    s = t / t.mean()
    X = Y / s[:, None]
    mu = X.mean(axis=0)
    D = X - mu
    C = (D.T @ D) / (len(t) - 1)
    with np.errstate(divide="ignore", invalid="ignore"):
        ratio = C / np.outer(mu, mu)
    good = np.outer(mu > 0, mu > 0)
    out[good] = np.log1p(np.maximum(ratio[good], -CORR_CLIP))
    np.fill_diagonal(out, np.nan)
    return out


def log_covariance(counts_a, counts_b, totals) -> float:
    """`log_covariance_matrix` for one pair."""
    return float(log_covariance_matrix(np.column_stack([counts_a, counts_b]), totals)[0, 1])


def repaired_correlation(R) -> tuple[np.ndarray, dict]:
    """The copula's correlation matrix: symmetrized, clipped to +-0.99 with a unit diagonal, and made positive
    semi-definite where it is not (its eigenvalues clipped at 1e-6, the diagonal rescaled to one). Returns the
    matrix and a record (how many correlations were clipped, whether it was repaired, the largest change)."""
    R = np.array(R, float)
    R = 0.5 * (R + R.T)
    k = R.shape[0]
    iu = np.triu_indices(k, 1)
    clipped = int(np.sum(np.abs(R[iu]) > CORR_CLIP))
    R = np.clip(R, -CORR_CLIP, CORR_CLIP)
    np.fill_diagonal(R, 1.0)
    w, V = np.linalg.eigh(R)
    if w.min() >= EIG_FLOOR:
        return R, dict(clipped=clipped, repaired=False, max_change=0.0)
    R2 = (V * np.maximum(w, EIG_FLOOR)) @ V.T
    d = np.sqrt(np.diag(R2))
    R2 = R2 / np.outer(d, d)
    R2 = 0.5 * (R2 + R2.T)
    np.fill_diagonal(R2, 1.0)
    return R2, dict(clipped=clipped, repaired=True, max_change=float(np.max(np.abs(R2 - R))))


# --------------------------------------------------------------------------- #
# T1: the model of one cell type for a pool item's genes
# --------------------------------------------------------------------------- #
@dataclass
class TypeModel:
    """T1's model of one cell type of one background, for a pool item's genes (v2.md section 3.3), with the
    real cells it was fitted on (their donors, totals and counts of the item's genes), which the simulated
    donors draw their depths and the rest of their transcriptome from."""

    name: str
    genes: tuple
    log_mean: np.ndarray     # m_g, on the type's scale (counts at the type's mean total)
    bio_var: np.ndarray      # sigma2_g: within donors, GATE 4's construct variance
    donor_var: np.ndarray    # tau2_g: between donors
    corr: np.ndarray         # R: the Gaussian copula
    mean_total: float
    donors: tuple
    cells_of: dict           # a donor's rows (cells of positive total)
    totals: np.ndarray       # every input cell's total over all genes
    counts: np.ndarray       # every input cell's real counts of the item's genes (cells x genes)
    record: dict = field(default_factory=dict)

    @property
    def cov(self) -> np.ndarray:
        sd = np.sqrt(self.bio_var)
        return self.corr * np.outer(sd, sd)

    def factor(self) -> np.ndarray:
        """L with L L^T = the covariance of eps (eigen-decomposed: positive semi-definite, any variance 0)."""
        w, V = np.linalg.eigh(self.cov)
        return V * np.sqrt(np.maximum(w, 0.0))

    def index(self, gene: str) -> int:
        return self.genes.index(gene)


def _labels(x) -> np.ndarray:
    return np.asarray([str(v) for v in x], dtype=object)


def fit_type(counts, totals, donors, *, genes, name: str = "", min_cells: int = MIN_DONOR_CELLS,
             mean_total: float | None = None) -> TypeModel:
    """T1's fit (v2.md section 3.3) on one cell type's cells: `counts` the item's genes (cells x genes),
    `totals` each cell's total over all genes, `donors` each cell's donor. Moments within each donor with at
    least `min_cells` cells of positive total: sigma2_g the mean over the donors of `biological_log_variance`
    (GATE 4's mean over units); the copula R_ij the mean over the donors of `log_covariance_matrix` over the
    square root of the two genes' variances, both means weighted by the donors' cells less one (0 where a
    variance is 0), repaired, with its standard error over the donors in the record (`corr_se`); tau2_g the
    variance over the donors of the log of their mean x on the type's scale (x = count over total /
    `mean_total`, by default the cells' mean total) less its mean sampling variance, floored at 0 (0 below
    two donors with counts); m_g the log of the mean over the donors of that mean, less sigma2_g / 2 and
    tau2_g / 2."""
    Y = np.asarray(counts, float)
    Y = Y[:, None] if Y.ndim == 1 else Y
    t = np.asarray(totals, float)
    don = _labels(donors)
    genes = tuple(str(g) for g in genes)
    k = Y.shape[1]
    if len(genes) != k or len(t) != Y.shape[0] or len(don) != Y.shape[0]:
        raise ValueError("counts, totals, donors and genes disagree in size")
    if len(set(genes)) != k:
        raise ValueError("a gene is named twice")
    if np.any(t + 1e-9 < Y.sum(axis=1)):
        raise ValueError("a cell's total is below its counts of the item's genes: totals are over all genes")
    pos = np.where(t > 0)[0]
    if len(pos) == 0:
        raise ValueError("no cell has a positive total")
    T = float(t[pos].mean()) if mean_total is None else float(mean_total)
    uniq, inv = np.unique(don[pos], return_inverse=True)
    rows = {str(u): pos[inv == i] for i, u in enumerate(uniq)}
    kept = tuple(sorted(d for d, r in rows.items() if len(r) >= min_cells))
    if not kept:
        raise ValueError(f"no donor has {min_cells} cells of positive total")
    var_d = np.full((len(kept), k), np.nan)
    cov_d = np.full((len(kept), k, k), np.nan)
    xbar = np.full((len(kept), k), np.nan)
    samp = np.full((len(kept), k), np.nan)
    for i, d in enumerate(kept):
        r = rows[d]
        yd, td = Y[r], t[r]
        for g in range(k):
            var_d[i, g] = biological_log_variance(yd[:, g], td)
        cov_d[i] = log_covariance_matrix(yd, td)
        x = yd / (td / T)[:, None]
        xbar[i] = x.mean(axis=0)
        samp[i] = x.var(axis=0, ddof=1) / len(r)
    bio = np.empty(k)
    for g in range(k):
        vals = [float(v) for v in var_d[:, g] if np.isfinite(v)]
        bio[g] = float(np.mean(vals)) if vals else float("nan")
    if not np.all(np.isfinite(bio)):
        missing = [genes[g] for g in range(k) if not np.isfinite(bio[g])]
        raise ValueError(f"no donor gives a variance of log expected expression for {missing} (no counts)")
    # the copula: covariances and variances both averaged over the donors weighted by their cells less one,
    # so that a donor of a few cells moves it little (sigma2 itself stays GATE 4's unweighted mean)
    w = np.array([len(rows[d]) - 1.0 for d in kept])
    R = np.eye(k)
    R_se = np.zeros((k, k))
    wvar = np.empty(k)
    for g in range(k):
        ok = np.isfinite(var_d[:, g])
        wvar[g] = float(np.sum(w[ok] * var_d[ok, g]) / np.sum(w[ok]))
    for a in range(k):
        for b in range(a + 1, k):
            ok = np.isfinite(cov_d[:, a, b])
            if not ok.any() or wvar[a] <= 0 or wvar[b] <= 0:
                continue
            ww, c = w[ok], cov_d[ok, a, b]
            mean_c = float(np.sum(ww * c) / ww.sum())
            se_c = float(math.sqrt(np.sum(ww ** 2 * (c - mean_c) ** 2)) / ww.sum())
            scale = math.sqrt(wvar[a] * wvar[b])
            R[a, b] = R[b, a] = mean_c / scale
            R_se[a, b] = R_se[b, a] = se_c / scale
    R, rec = repaired_correlation(R)
    tau = np.zeros(k)
    tau_donors = []
    for g in range(k):
        ok = xbar[:, g] > 0
        tau_donors.append(int(ok.sum()))
        if ok.sum() >= 2:
            lx = np.log(xbar[ok, g])
            noise = float(np.mean(samp[ok, g] / xbar[ok, g] ** 2))
            tau[g] = max(float(lx.var(ddof=1)) - noise, 0.0)
    mean_x = xbar.mean(axis=0)
    if np.any(mean_x <= 0):
        raise ValueError(f"genes without counts in the type: {[genes[g] for g in range(k) if mean_x[g] <= 0]}")
    m = np.log(mean_x) - bio / 2.0 - tau / 2.0
    record = dict(rec, donors=len(kept), donors_left_out=sorted(set(rows) - set(kept)),
                  zero_variance=[genes[g] for g in range(k) if bio[g] == 0], tau_donors=tau_donors,
                  corr_se=R_se)
    cells_of = {d: rows[d] for d in kept}
    return TypeModel(name=str(name), genes=genes, log_mean=m, bio_var=bio, donor_var=tau, corr=R, mean_total=T,
                     donors=kept, cells_of=cells_of, totals=t, counts=Y, record=record)


# --------------------------------------------------------------------------- #
# T1's program and its dose
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class Coupling:
    """A shared N(0, v) factor on the coupled genes' log expected expression in the program's arm; in the
    reference (the sham) each coupled gene gains its own N(0, v) factor. It raises the coupling."""

    genes: tuple
    v: float


@dataclass(frozen=True)
class Marker:
    """The gene's expected expression times `fold` in a share `share` of the program arm's cells (one
    Bernoulli draw per cell); the reference unchanged."""

    gene: str
    fold: float
    share: float = 1.0


def coupling_rise(v: float, variances) -> float:
    """The rise of the correlation of log expected expression that a shared factor of variance v makes
    against its sham, for a pair v / sqrt((var_a + v)(var_b + v)), for a set the mean over its pairs,
    ((sum w)^2 - sum w^2) / (k (k - 1)) with w_i = sqrt(v / (var_i + v)): the engine's formulas
    (`coupling_strength_for`, `coupling_set_strength_for`)."""
    var = np.asarray(variances, float)
    k = len(var)
    if k == 2:
        return float(v / np.sqrt((var[0] + v) * (var[1] + v)))
    w = np.sqrt(v / (var + v))
    return float((w.sum() ** 2 - (w ** 2).sum()) / (k * (k - 1)))


def coupling_dose(construct_change: float, variances) -> dict:
    """The factor's variance v at which the coupling rises by `construct_change` (the SESOI on the construct's
    scale), by the engine's bisection, with the model's variances as they are: the engine floors its
    estimates at 0.01, the model knows its own."""
    S = float(construct_change)
    if not 0 < S < 1:
        raise ValueError(f"a change of correlation must lie in (0, 1), not {S!r}")
    var = np.asarray([float(x) for x in variances], float)
    if len(var) < 2:
        raise ValueError("a coupling needs at least two genes")
    if not np.all(np.isfinite(var)) or np.any(var < 0):
        raise ValueError("the variances must be finite and non-negative")
    if np.all(var == 0):
        raise ValueError("no gene has a variance of log expected expression: the construct is not defined")
    lo, hi = 0.0, 1.0
    while coupling_rise(hi, var) < S:
        hi *= 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if coupling_rise(mid, var) < S else (lo, mid)
    v = 0.5 * (lo + hi)
    k = len(var)
    return dict(v=float(v), strength=float(math.sqrt(v)), rise=coupling_rise(v, var),
                variances=[float(x) for x in var], n_pairs=k * (k - 1) // 2)


def coupling_at(model: TypeModel, construct_change: float, genes=None) -> tuple[Coupling, dict]:
    """T1's coupling of `genes` (by default every gene of the item) at the SESOI's construct change."""
    genes = tuple(model.genes if genes is None else genes)
    dose = coupling_dose(construct_change, [model.bio_var[model.index(g)] for g in genes])
    return Coupling(genes, dose["v"]), dict(dose, kind="coupling", construct_change=float(construct_change),
                                             genes=list(genes))


def marker_dose(construct_change: float, share: float = 1.0, direction: str = "increase") -> dict:
    """The fold f at which a marker's change in a share q of the cells moves the natural log of its mean
    expected expression by S: log(1 - q + q f) = +-S, so f = 1 + (e^S - 1) / q for an increase and
    f = 1 - (1 - e^(-S)) / q for a decrease (fold None where q < 1 - e^(-S): no fold reaches it)."""
    S, q = float(construct_change), float(share)
    if not S > 0:
        raise ValueError("the change must be positive; its direction is `direction`")
    if not 0 < q <= 1:
        raise ValueError("the share must lie in (0, 1]")
    if direction == "increase":
        f = 1.0 + math.expm1(S) / q
    elif direction == "decrease":
        need = -math.expm1(-S)
        if q < need:
            return dict(fold=None, share=q, construct_change=S, direction=direction,
                        reason=f"a share of {q:g} cannot lower the mean by {S:g} on the log scale")
        f = max(1.0 - need / q, 0.0)
    else:
        raise ValueError("direction is 'increase' or 'decrease'")
    return dict(fold=float(f), share=q, construct_change=S, direction=direction,
                change=float(math.log(1.0 - q + q * f)) if 1.0 - q + q * f > 0 else float("-inf"))


def program_sign(program) -> int:
    """+1 where the program raises the construct (a coupling; a marker's fold above 1), -1 where it lowers it."""
    if isinstance(program, Coupling):
        return 1
    if isinstance(program, Marker):
        return 1 if program.fold > 1 else -1
    raise TypeError("a program is a Coupling or a Marker")


# --------------------------------------------------------------------------- #
# T1's simulated donors
# --------------------------------------------------------------------------- #
def _poisson(lam: np.ndarray, seed: int, key: tuple) -> np.ndarray:
    """Each gene's counts from its own stream (an arm that leaves a gene unchanged draws its counts again)."""
    out = np.empty(lam.shape)
    for g in range(lam.shape[1]):
        out[:, g] = stream(seed, *key, g).poisson(lam[:, g])
    return out


def t1_donor(model: TypeModel, i: int, n_cells: int, program=None, *, seed: int = 0, key: str = "truth",
             L: np.ndarray | None = None) -> tuple[str, dict]:
    """Simulated donor `i`: one real donor's cells drawn with replacement (their totals and the rest of their
    transcriptome), a fresh donor effect, the cells' eps, and the item's counts drawn from the model; with a
    program, the program's arm and the reference's on the same draws. Returns the real donor and {arm:
    PerCell} ({"reference": ...} without a program); each cell's total is its real total less its real counts
    of the item's genes plus the simulated ones."""
    L = model.factor() if L is None else L
    base_key = (model.name, model.genes, key)
    rng = stream(seed, *base_key, "donor", int(i))
    d = model.donors[int(rng.integers(len(model.donors)))]
    rows = rng.choice(model.cells_of[d], size=int(n_cells), replace=True)
    k = len(model.genes)
    u = rng.standard_normal(k) * np.sqrt(model.donor_var)
    eps = rng.standard_normal((int(n_cells), k)) @ L.T
    base = np.log(model.totals[rows] / model.mean_total)[:, None] + model.log_mean + u + eps
    if isinstance(program, Coupling):
        cols = [model.index(g) for g in program.genes]
        shared = rng.standard_normal(int(n_cells))
        own = rng.standard_normal((int(n_cells), len(cols)))
        a = math.sqrt(program.v)
        prog, ref = base.copy(), base.copy()
        prog[:, cols] += a * shared[:, None]
        ref[:, cols] += a * own
        rates = {"program": np.exp(prog), "reference": np.exp(ref)}
    elif isinstance(program, Marker):
        col = model.index(program.gene)
        on = rng.random(int(n_cells)) < program.share
        ref = np.exp(base)
        prog = ref.copy()
        prog[on, col] *= program.fold
        rates = {"program": prog, "reference": ref}
    elif program is None:
        rates = {"reference": np.exp(base)}
    else:
        raise TypeError("a program is a Coupling, a Marker or None")
    rest = model.totals[rows] - model.counts[rows].sum(axis=1)
    out = {}
    for arm, lam in rates.items():
        y = _poisson(lam, seed, base_key + ("poisson", int(i)))
        out[arm] = PerCell(y, rest + y.sum(axis=1))
    return d, out


def t1_latent(model: TypeModel, n_cells: int, program: Coupling, *, seed: int = 0, key: str = "latent") -> dict:
    """The log expected expression (cells x genes, the donor's effect and depth aside) of `n_cells` cells in
    each arm of a coupling, for checking the construct: {arm: array}."""
    rng = stream(seed, model.name, model.genes, key)
    eps = rng.standard_normal((int(n_cells), len(model.genes))) @ model.factor().T
    cols = [model.index(g) for g in program.genes]
    a = math.sqrt(program.v)
    prog, ref = eps.copy(), eps.copy()
    prog[:, cols] += a * rng.standard_normal(int(n_cells))[:, None]
    ref[:, cols] += a * rng.standard_normal((int(n_cells), len(cols)))
    return {"program": prog + model.log_mean, "reference": ref + model.log_mean}


# --------------------------------------------------------------------------- #
# T2: mixtures of real cells in two states
# --------------------------------------------------------------------------- #
@dataclass
class TwoStates:
    """T2 on one cell type of one background: its cells in two states, each state's T1 fit on the type's
    common scale, and the donors with enough cells of both."""

    name: str
    genes: tuple
    labels: tuple
    a: TypeModel
    b: TypeModel
    donors: tuple
    cells_of: dict           # donor -> (rows of state A, rows of state B), cells of positive total
    totals: np.ndarray
    counts: np.ndarray
    record: dict = field(default_factory=dict)

    def index(self, gene: str) -> int:
        return self.genes.index(gene)


def fit_states(counts, totals, donors, states, *, genes, labels, name: str = "",
               min_cells: int = 10) -> TwoStates:
    """T2's fit: each state's T1 fit on its own cells (on the type's common scale, the mean total of every
    cell of either state), and the donors with at least `min_cells` cells of positive total in each state."""
    Y = np.asarray(counts, float)
    Y = Y[:, None] if Y.ndim == 1 else Y
    t = np.asarray(totals, float)
    don, st = _labels(donors), _labels(states)
    A, B = (str(x) for x in labels)
    if A == B:
        raise ValueError("the two states must differ")
    ina, inb = st == A, st == B
    if not ina.any() or not inb.any():
        raise ValueError(f"no cell in state {A if not ina.any() else B!r}")
    both = (ina | inb) & (t > 0)
    T = float(t[both].mean())
    fa = fit_type(Y[ina], t[ina], don[ina], genes=genes, name=f"{name}:{A}", mean_total=T)
    fb = fit_type(Y[inb], t[inb], don[inb], genes=genes, name=f"{name}:{B}", mean_total=T)
    cells_of = {}
    for d in sorted(set(don[both])):
        ra = np.where(ina & (t > 0) & (don == d))[0]
        rb = np.where(inb & (t > 0) & (don == d))[0]
        if len(ra) >= min_cells and len(rb) >= min_cells:
            cells_of[d] = (ra, rb)
    if not cells_of:
        raise ValueError(f"no donor has {min_cells} cells in each state")
    left = sorted(set(don[both]) - set(cells_of))
    return TwoStates(name=str(name), genes=fa.genes, labels=(A, B), a=fa, b=fb, donors=tuple(sorted(cells_of)),
                     cells_of=cells_of, totals=t, counts=Y,
                     record=dict(donors=len(cells_of), donors_left_out=left, mean_total=T))


def t2_construct(two: TwoStates, p: float, kind: str = "coupling", gene: str | None = None) -> float:
    """The construct of a donor mixed at proportion p of state A: for a coupling the correlation of the
    pair's log expected expression (a set's mean over its pairs) under pSigma_A + (1 - p)Sigma_B +
    p(1 - p) delta delta^T, delta = m_A - m_B (the law of total covariance); for a marker the natural log of
    its mean expected expression, log(p e^(m_A + s2_A / 2) + (1 - p) e^(m_B + s2_B / 2))."""
    p = float(p)
    if not 0 <= p <= 1:
        raise ValueError("a proportion lies in [0, 1]")
    if kind == "coupling":
        delta = two.a.log_mean - two.b.log_mean
        C = p * two.a.cov + (1 - p) * two.b.cov + p * (1 - p) * np.outer(delta, delta)
        sd = np.sqrt(np.diag(C))
        if np.any(sd == 0):
            return float("nan")
        R = C / np.outer(sd, sd)
        k = len(two.genes)
        return float(R[0, 1]) if k == 2 else float(R[np.triu_indices(k, 1)].mean())
    if kind == "marker":
        g = two.index(gene)
        ea = math.exp(two.a.log_mean[g] + two.a.bio_var[g] / 2.0)
        eb = math.exp(two.b.log_mean[g] + two.b.bio_var[g] / 2.0)
        return float(math.log(p * ea + (1 - p) * eb))
    raise ValueError("kind is 'coupling' or 'marker'")


def t2_dose(two: TwoStates, construct_change: float, *, kind: str = "coupling", gene: str | None = None,
            p0: float = 0.0, side: str = "up", grid: int = 1000) -> dict | None:
    """The proportion nearest p0, toward 1 (`side` "up") or toward 0 ("down"), at which the mixture's
    construct has moved by `construct_change` in either direction (its sign recorded): a scan of `grid` steps,
    then bisection. None where no proportion on that side reaches it."""
    S = float(construct_change)
    if not S > 0:
        raise ValueError("the change must be positive")
    end = 1.0 if side == "up" else 0.0 if side == "down" else None
    if end is None:
        raise ValueError("side is 'up' or 'down'")
    c0 = t2_construct(two, p0, kind, gene)

    def moved(p):
        return t2_construct(two, p, kind, gene) - c0
    ps = np.linspace(float(p0), end, int(grid) + 1)
    for j in range(1, len(ps)):
        if abs(moved(ps[j])) >= S:
            lo, hi = float(ps[j - 1]), float(ps[j])
            for _ in range(100):
                mid = 0.5 * (lo + hi)
                lo, hi = (mid, hi) if abs(moved(mid)) < S else (lo, mid)
            p = hi
            c = moved(p)
            return dict(p=float(p), p0=float(p0), change=float(c), sign=1 if c > 0 else -1, kind=kind,
                        construct_p0=float(c0), construct_p=float(c0 + c), construct_change=S)
    return None


def t2_donor(two: TwoStates, i: int, n_cells: int, proportions: dict, *, seed: int = 0, key: str = "truth",
             kappa: float | None = None) -> tuple[str, dict]:
    """Simulated donor `i` of T2 in each arm of `proportions` ({arm: p}): one real donor, `n_cells` slots
    each with a draw of its state-A cell and its state-B cell (with replacement) and a uniform, a slot taking
    its A cell where the uniform is below the donor's p_d (so n_A ~ Binomial(n, p_d)); p_d = p, or with
    `kappa` the Beta(kappa p, kappa (1 - p)) quantile of one uniform per donor. Every arm reads the same
    draws. Returns the real donor and {arm: (PerCell, p_d)}."""
    rng = stream(seed, two.name, two.genes, key, "donor", int(i))
    d = two.donors[int(rng.integers(len(two.donors)))]
    ra, rb = two.cells_of[d]
    pick_a = rng.choice(ra, size=int(n_cells), replace=True)
    pick_b = rng.choice(rb, size=int(n_cells), replace=True)
    slots = rng.random(int(n_cells))
    u = float(rng.random())
    out = {}
    for arm, p in proportions.items():
        p = float(p)
        if kappa is None or p in (0.0, 1.0):
            pd = p
        else:
            pd = beta_ppf(u, kappa * p, kappa * (1.0 - p))
        rows = np.where(slots < pd, pick_a, pick_b)
        out[arm] = (PerCell(two.counts[rows], two.totals[rows]), float(pd))
    return d, out


# --------------------------------------------------------------------------- #
# the truth about a metric
# --------------------------------------------------------------------------- #
def _evaluate(metrics: dict, cells: PerCell, genes: tuple) -> dict:
    out = {}
    for label, (metric, on) in metrics.items():
        cols = [genes.index(g) for g in on]
        out[label] = float(metric(PerCell(cells.counts[:, cols], cells.totals)))
    return out


def _response(values: np.ndarray, sign: int) -> dict:
    ok = np.isfinite(values).all(axis=1)
    n = int(ok.sum())
    d = (values[ok, 0] - values[ok, 1]) * sign
    mean = lambda x: float(x.mean()) if len(x) else float("nan")  # noqa: E731
    return dict(response=mean(d), se=float(d.std(ddof=1) / math.sqrt(n)) if n > 1 else float("nan"),
                n_valid=n, share_valid=n / len(values) if len(values) else float("nan"),
                mean_program=mean(values[np.isfinite(values[:, 0]), 0]),
                mean_reference=mean(values[np.isfinite(values[:, 1]), 1]), sign=int(sign))


def _check_metrics(metrics: dict, genes: tuple):
    for label, spec in metrics.items():
        if not (isinstance(spec, tuple) and len(spec) == 2 and isinstance(spec[0], Metric)):
            raise TypeError(f"{label!r}: a metric is given as (comparators.Metric, its genes)")
        missing = [g for g in spec[1] if g not in genes]
        if missing:
            raise ValueError(f"{label!r}: {missing} are not the item's genes")


def truth_t1(model: TypeModel, metrics: dict, program, *, n_cells: int, n_donors: int = 400, seed: int = 0,
             key: str = "truth") -> dict:
    """The truth about each metric of `metrics` ({label: (comparators.Metric, its genes)}) under T1's
    `program`: the mean over `n_donors` simulated donors of `n_cells` cells of the metric on the program's
    arm less the reference's, oriented by the program's sign, with its standard error, the number and share
    of donors where both arms give a value, and each arm's mean. Every metric reads the same draws."""
    if program is None:
        raise ValueError("the truth needs a program")
    _check_metrics(metrics, model.genes)
    L = model.factor()
    vals = {label: np.full((int(n_donors), 2), np.nan) for label in metrics}
    for i in range(int(n_donors)):
        _, arms = t1_donor(model, i, n_cells, program, seed=seed, key=key, L=L)
        for j, arm in enumerate(ARMS):
            for label, v in _evaluate(metrics, arms[arm], model.genes).items():
                vals[label][i, j] = v
    sign = program_sign(program)
    return {label: _response(v, sign) for label, v in vals.items()}


def truth_t2(two: TwoStates, metrics: dict, *, p: float, p0: float, n_cells: int, n_donors: int = 400,
             seed: int = 0, key: str = "truth", kappa: float | None = None, sign: int = 1) -> dict:
    """The truth about each metric under T2: the program's arm mixed at `p`, the reference at `p0`, as
    `truth_t1` (oriented by `sign`, the construct's direction from `t2_dose`)."""
    if sign not in (1, -1):
        raise ValueError("sign is +1 or -1")
    _check_metrics(metrics, two.genes)
    vals = {label: np.full((int(n_donors), 2), np.nan) for label in metrics}
    for i in range(int(n_donors)):
        _, arms = t2_donor(two, i, n_cells, {"program": p, "reference": p0}, seed=seed, key=key, kappa=kappa)
        for j, arm in enumerate(ARMS):
            for label, v in _evaluate(metrics, arms[arm][0], two.genes).items():
                vals[label][i, j] = v
    return {label: _response(v, sign) for label, v in vals.items()}


def truth_class(response: float, bound: float) -> str:
    """D5's classes on a truth's oriented response: valid at >= 1.2 x the bound, blind at <= 0.8 x,
    ambiguous between; "unmeasured" where the metric gave no value. The bound is open (v2.md Q1, W6)."""
    if not bound > 0:
        raise ValueError("the bound must be positive")
    if not np.isfinite(response):
        return "unmeasured"
    if response >= VALID_AT * bound:
        return "valid"
    if response <= BLIND_AT * bound:
        return "blind"
    return "ambiguous"
