# P1: the engine on real cases whose answer is known — the plan, before any code or run

Written on 2026-12-13 on the owner's request «давай уже все проверим на реальных кейсах и поймем работает ли это все
вообще на практике», before any code of P1 and before any count is read. **Exploratory:** one run, its numbers
reported; not a validation (validation v1's scope is unchanged; v2 stays the confirmatory track). Deviations go into
`validation/practice/JOURNAL.md`.

**The question.** On real data where the answer is known independently of the metric under test, does the engine —
v0.4.0.dev0 at 5a89f98, run as a user runs it — say SUPPORTED on true effects and stay silent on null ones; does it
refuse a metric blind to the effect's mechanism; and how do (a) the test over cells and (b) the test over donors
(level B's comparators) do on the same cards?

## The data

The CELLxGENE Census, release 2025-11-08: OneK1K (dataset 3faad104-2ab8-4434-816d-474d8d2641db; 10x 3' v2, PBMCs,
981 donors). W3's DNA call (`results/v2-w3-loy-2` at b5fd2d0, `dna/samples.tsv`, the primary sample of each
individual): men by DNA with their share of cells without Y, f_DNA; **LOY men** at f_DNA ≥ 0.10, **men without LOY** at
f_DNA ≤ 0.02 (W3's groups). **Women:** donors whose Census sex, GEO gender and DNA (mLRR-Y < −1) all say female;
**men** for the sex cards likewise all male.

Each card's cells: the donors with at least 50 cells of its cell type, at most 200 of them per donor (drawn by a key of
the card and the donor), with every gene of the dataset (a cell's total is its row sum, as the engine reads it).

## The cards (fixed now)

**Positives — the answer is known:**
- **P1a, P1b — LOY raises the coupling of RPS4Y1 and DDX3Y**, CD14-positive monocytes, men without LOY against LOY men,
  the coupling higher in the LOY men; P1a with `mi_3bin`, P1b with `norm_pearson`. Known: a share f of cells without Y
  adds −log(1 − f) to both genes' variances of log expected expression and to their covariance (W3's check found the
  premise in this type). **Correct:** P1a SUPPORTED. P1b: `norm_pearson` reads co-detected cells only and cannot see
  co-absence, so the correct output is no detection (a refusal or INCONCLUSIVE); NO DETECTABLE EFFECT or EFFECT BELOW
  SESOI calls a real increase absent: wrong for its reason.
- **P2 — LOY lowers RPS4Y1's mean**, in CD14-positive monocytes, NK cells and naive CD4 T cells (three cards): the mean
  over a donor's cells of log1p CP10k of RPS4Y1, lower in the LOY men. Known: a share f of cells has no Y.
  **Correct:** SUPPORTED.
- **P3a — XIST higher in women** and **P3b — RPS4Y1 higher in men**, CD14-positive monocytes, the same marker metric.
  **Correct:** SUPPORTED.

**Nulls — the answer is known (no difference):**
- **N1:** the men without LOY split at random into two halves (three splits, keyed 1 to 3), each split carrying P1a,
  P1b and P2's three cards (15 cards).
- **N2:** the women split at random into two halves (three splits), each carrying P3a's card (3 cards).
- **Correct:** no detection in either direction (an absence is correct).

25 cards in all.

## The analyses (as level B's, `validation/level_b/plan_runs.md`)

- **(d), the engine:** `run_autopsy` with SESOI 0.1 on the construct's scale, estimand composition, replicate the
  donor, no strata, seed 0, 1,000 relabelings; the probe of the claim's kind (a pair's coupling; a marker's module,
  its one gene); the check of specificity with the metric of other genes (`pair_metric`, `gene_metric`); no GATE 5
  controls. The marker metric is passed through the Python API, as a user passes a metric (the engine has none by name):
  the mean over the cells of log1p(count / total × 10⁴).
- **(a), the test over cells**, and **(b), the test over donors** at the engine's effective SESOI (`comparators.py`).
- Each analyzer's call: a detection in the claimed direction (the engine's SUPPORTED; (a)'s and (b)'s effect),
  against it, an absence (NO DETECTABLE EFFECT, EFFECT BELOW SESOI; (b)'s absent or below), or none.

## The reading (fixed now)

Counted per analyzer: the true detections on the six positives that must be detected (P1a, P2 × 3, P3a, P3b); P1b's
outcome; the false detections on the 18 nulls. **The engine works on these cases** if it detects at least 5 of the 6,
does not detect P1b's blind metric, and makes at most 1 false detection on the 18 nulls; otherwise the report names
where it fails, card by card with the cause. These are a handful of real cases with known answers, not rates.

## How it runs

`validation/practice/p1.py` (subcommands `extract`, `run`, `report`; tests on fabricated data in `test_p1.py`) and
`.github/workflows/practice-p1.yml`: on every push the dry run (the tests; the whole path on a fabricated dataset with
the engine of 5a89f98); once, by the label `practice-p1`, the extraction from the Census in v1's selection
environment, then the cards in parallel jobs with the engine installed apart from a worktree of 5a89f98 (v1's analysis
environment), the results with SHA256SUMS to `results/practice-p1`. A second attempt only after a technical failure,
recorded in the journal before it.
