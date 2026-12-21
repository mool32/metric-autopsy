# What metric-autopsy found: the final report (2026-12-21)

metric-autopsy was built to red-team a metric computed from single-cell RNA counts before its change between
conditions is believed. It ran the metric through eight gates (a nuisance's bias, QC parity, the correction and the
effect, visibility in the raw data, response to an injected signal, controls, replication, the effect's size) and
decided one verdict. The project ended on 2026-12-21: on real data the gate
system was specific but rarely decisive, and most of its useful work comes from one step that does not need it,
testing over donors. This report sets out what the project found and what is worth reusing.

**How to read it.** Every number below was produced by a script in this repository, and its source is given
with it. Files removed at the wrap-up resolve at the archive commit c8586bc (`validation/README.md`). Most results
are exploratory: an analysis chosen after the data were seen, or a handful of cases. The one confirmatory result is
validation v1, and its scope is narrow (section 7). **Nothing here shows that the engine is valid outside v1's
scope.** In the tables, (a) is a permutation test over cells, (b) the metric per donor (or mouse) with a test over
donors and no gates, and (d) the full engine. "Effect" means a detection in the claimed direction at the 0.05 level.

## In short

1. **Cells are not replicates.** On null data a test over cells finds an effect several times more often than its
   nominal rate. Computing the metric per donor and testing donors removes most of those false effects (section 1).
2. **The gates add specificity over the test over donors and pay for it with sensitivity.** On v1's panel they cut
   false detections on null data from 8.4% to 1.6%, mostly by refusing metrics blind to the change. They also cut
   detections of real effects at the high expression level from 67.8% to 44.9% (section 2).
3. **On real cases the engine rarely decides.** It detected 4 of 6 real effects with known answers, with 0 false
   detections on 18 real nulls. The criterion fixed before the run (at least 5 of 6 detected, at most 1 false) was
   not met. On the 30 published claims it ran, it supported none and found no effect absent on any (sections 2
   and 3).
4. **Equal depth does not make two technologies comparable.** On the same donors measured with two chemistries, or as
   cells and as nuclei, the engine claimed an effect on 13 of 78 gene pairs and sets, and the test over donors on 20
   (section 3).
5. **The claim that started the project did not hold at the level of its design**, though the old engine's verdict
   reproduced (section 5).

## 1. Cells are not replicates

| Where | Null data | (a) over cells | (b) over donors |
|---|---|---|---|
| validation v1's panel, every null card ([`v1_analyzers.log`](validation/exploratory/v1_analyzers.log), section 1; any false detection, nominal 5%) | 7,110 cards | 29.4% | 8.4% |
| the same, 3 against 3 donors (N4) | 1,580 cards | 23.7% | 0.0% |
| P1, real nulls: random halves of the same donors ([`p1/report.md`](validation/practice/p1/report.md)) | 18 cards | 10 | 2 |
| the development probe p07: 3 against 3 mice, no age effect ([`probes/README.md`](validation/probes/README.md)) | 40 runs | 22 "effect survives matching" (v0.1.1) | 0 (exact test over mice) |

The test over cells treats thousands of cells as independent, so variation between donors reads as an effect. **The
cheapest correct step is to compute the metric per donor, or per sample, and compare donors.** With 3 against 3 the
smallest attainable exact p is 0.10, so such a design cannot reach p < 0.05 at all.

## 2. What the gates add over a test over donors

**Validation v1's panel** (10,540 cards: planted artifacts and effects on two real backgrounds, a pair's correlation as
the metric; exploratory, its plan committed before the run, [`v1_analyzers.log`](validation/exploratory/v1_analyzers.log)):

| Cards | (b) over donors | (d) the engine |
|---|---|---|
| null data, any false detection (7,110; nominal 5%) | 8.4% | 1.6% |
| null data with per-cell capture, N8 (790) | 27.8% | 2.8% |
| null data, a metric blind to the change: false "effect" (4,665) | 4.5% | 0.0% |
| useless metrics (random numbers, a constant, a score of random genes): "effect" (1,630) | 2.7% | 0.0% |
| real effects, a valid metric, the effect at least the SESOI (121) | 99.2% | 97.5% |
| real effects, a metric whose validity is ambiguous (309) | 57.0% | 28.5% |
| real effects at the high expression level (612) | 67.8% | 44.9% |
| real effects at the medium and low levels (599, 589) | 10.2%, 5.3% | 0.0%, 0.0% |

Most of the gain is GATE 4 and GATE 5 refusing a metric that does not respond to the change: 99.5% of the null cards
with a blind metric ended as "metric invalid". On the null cards whose metric can respond (valid or ambiguous; 2,445),
the gates cut any false detection only from 6.2% to 4.6%. At the medium and low expression levels the pair's
correlation is blind, so the engine refuses it there, true effects included.

**P1, real cases whose answer is known** (exploratory, 25 cards, OneK1K: CD14-positive monocytes, NK cells and naive
CD4 T cells; [`p1/report.md`](validation/practice/p1/report.md)):

| Analyzer | detections of 6 known effects | false detections on 18 nulls |
|---|---|---|
| (a) over cells | 6 | 10 |
| (b) over donors | 5 | 2 |
| (d) the engine | 4 | 0 |

The engine confirmed XIST higher in women and RPS4Y1 higher in men (monocytes), and RPS4Y1 lower in men with loss of
Y (monocytes, NK cells). It missed two effects:
- **RPS4Y1 lower with loss of Y in naive CD4 T cells.** The difference (men without loss of Y minus men with it) was
  +0.067 [−0.012, +0.146] (p = 0.076); the test over donors missed it too.
- **The coupling of RPS4Y1 and DDX3Y, higher with loss of Y, read by `mi_3bin`.** GATE 0 refused the metric: its bias
  under a change of library size was 0.0033 against a tolerance of 0.00044, while the difference over donors was
  −0.027 (section 4.1). It refused the same metric on every null split.

The plan fixed its reading before the run: the engine works on these cases if it detects at least 5 of the 6 and makes
at most 1 false detection. **The reading was no.**

## 3. Published claims and real controls (level B)

The test on published claims ([`level_b/runs_report/report.md`](validation/level_b/runs_report/report.md); protocol
[`plans/level_b_protocol.md`](validation/plans/level_b_protocol.md), deviations
[`level_b/JOURNAL.md`](validation/level_b/JOURNAL.md)):

- **The claims.** A systematic search found 3,506 records, and two independent passes screened them (κ 0.911). The
  passes kept claims that the co-expression of a named gene pair or set changes between two conditions: 34 claims
  from 8 papers ([`level_b/claims.md`](validation/level_b/claims.md)). 30 were run and 4 not (two
  repeat other claims' genes, one paper lists no genes, one dataset has no public counts).
- **The test over donors** could not run on 24 of the 30: the genes are not measured in enough donors. On the other 6
  it did not support the claim. On 7 claims the test over cells reproduced the claimed change and the test over
  donors did not support it.
- **The engine:** 22 UNIDENTIFIABLE (not measurable), 6 INCONCLUSIVE, and 2 NOT SUPPORTED because the metric was
  invalid. It supported none, and found the effect absent on none.
- **Real negative controls.** The same donors were measured in two technical conditions, with no biological difference:
  breast fibroblasts as cells against nuclei, and lung cells (labelled "unknown" in the Census) and liver macrophages
  with 10x 3' against 10x 5' chemistry. These gave 78 claims, each on a pair or set. The test over donors claimed an
  effect on 20 of them, and the engine on 13, with its judgment gates resolved as a user resolves them (8 with them
  pending). Thinning to equal depth does not remove a difference between technologies.

## 4. Lessons about the design of such a tool

1. **A tolerance in the metric's own units, derived from a probe, can reject a metric whose effect dwarfs its bias.**
   GATE 0 compares a nuisance's bias with half the SESOI in the metric's units, and v0.4 derives that SESOI from the
   metric's response to the injected probe. `mi_3bin` responds weakly, so its tolerance was 0.00044 against a bias of
   0.0033 and an observed effect of −0.027 (P1 above).
2. **A probe that dilutes its signal cannot pass a valid metric.** v0.3's module probe doubled a marker in 30% of the
   cells, so a mean over cells could respond by at most 0.3 × ln 2 = 0.208. At a SESOI of 0.5 the probe required 0.25
   ([`gate4_module_analytic.log`](validation/exploratory/gate4_module_analytic.log)). v0.4 changed the probe
   (change 2).
3. **A correction can create a conclusion.** In v1's panel (N3 at f = 0.4, high level), the engine made 7 false
   SUPPORTED of 83 cards, all through the depth correction, which enlarged raw differences that the replicate-level test
   had not detected. A test over donors without the correction made none
   ([`v1_analyzers.log`](validation/exploratory/v1_analyzers.log)). From v0.4 a correction can only remove a conclusion
   (change 6).
4. **Equalizing detection did not pass its own acceptance.** Change 17' equalized a pair's detection after equal
   depth. On data whose detection was already equal, its verdicts differed from the reference engine's in 15 of 80
   seeds for `mi_3bin` and 2 of 80 for `norm_pearson`
   ([`detection_equalization.log`](validation/exploratory/detection_equalization.log)), so it was reverted.
5. **Judging validity with the tool's own probe is circular.** v1 called a metric valid when it responded to the
   injection that GATE 4 itself uses. So v1's S5 measured GATE 4's sampling error, and could not find a probe built the
   wrong way (the README's limitations at the
   [archive commit](https://github.com/mool32/metric-autopsy/blob/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6/README.md)).
6. **The correlation of a sparse pair or set cannot be measured in most donors.** The test over donors could not run
   on 24 of the 30 published claims, and the engine returned UNIDENTIFIABLE on 22. In P1 the pair's metric gave no
   value on 63 of 100 donors.
7. **The SESOI needs a pilot.** In v1 the SESOI and GATE 4's dose came from the oracle's pilot, and a user has
   neither. On real data `mi_3bin` takes values from 0.0007 to 0.0162 per mouse
   ([`real_pilot_summary.log`](https://github.com/mool32/metric-autopsy/blob/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6/validation/exploratory/real_pilot_summary.log)),
   so the SESOI of 0.1 in the project's own CLI example is larger than every value the metric takes.
8. **Defaults decide outcomes.** By default the engine leaves its judgment gates pending (alternative explanations;
   the effect's size), so a detected effect stays INCONCLUSIVE until a person resolves them. On level B's 79 control
   claims the engine made 9 false conclusions with the default and 14 with the gates resolved
   ([`level_b/JOURNAL.md`](validation/level_b/JOURNAL.md), J38).

## 5. The claim that started the project

The preprint's real-data example (v0.1.1, §4) reported a fall of SMAD→ECM mutual information in old male mice, and
called it a detection artifact. The audit re-ran it once
([`flagship_audit/REPORT.md`](validation/flagship_audit/REPORT.md)). **v0.1.1's verdict reproduces, but the design
that §4 describes does not hold.** Its "old (20 months)" group is 4 males aged 24 months and 3 females aged 21 months,
and all 728 cells of the 3 females come from the mammary gland. Two of its claims are not established at the level of
mice. That the fall was a "detection artifact" is not established either.

## 6. A by-product: loss of Y in OneK1K, called from DNA

The genotyping of OneK1K's donors (GEO GSE196829, a 13 GB final report) gives each man's share of cells without Y,
from the log R ratio of Y-specific probes ([`prereg_v2/w3/report.md`](validation/prereg_v2/w3/report.md); the code,
[`w3_loy.py`](validation/prereg_v2/w3_loy.py)). The call matched 416 of 416 men in the CELLxGENE Census, its sex agreed
with the Census on 981 of 981 donors, and duplicated men differed by an SD of 0.0325. RNA agrees in CD14-positive
monocytes: within a man's cells the coupling of RPS4Y1 and DDX3Y rises with his DNA share of cells without Y
(Spearman 0.242, one-sided p = 0.0154), and it is higher in the men with loss of Y (p = 0.0192). In NK and naive CD4
T cells DDX3Y is detected in about 10% of cells, too few to test it. The per-donor calls are on the branch
[`results/v2-w3-loy-2`](https://github.com/mool32/metric-autopsy/tree/results/v2-w3-loy-2), and P1 used them.

## 7. Validation v1: what passed, within what

v0.3.0-prereg passed the pre-registered blind validation v1: every criterion S1–S7b
([`scores.txt`](https://github.com/mool32/metric-autopsy/blob/results/panel-v1/scores.txt); protocol
[`prereg/v1.md`](validation/prereg/v1.md); the frozen tag `v0.3.0-prereg`). No useless metric was SUPPORTED, on 0 of
1,630 cards ([`v1_nulls_by_truth.log`](validation/exploratory/v1_nulls_by_truth.log)). Its scope:
- **Data:** scRNA-seq counts only.
- **Metric:** one, the log-normalized Pearson correlation of a gene pair, on the 8 most correlated pairs of each
  expression level.
- **Backgrounds:** two. Human oligodendrocytes (nuclei, 10x 3' v3) carried 9,750 of the 10,540 cards, and mouse beta
  cells carried one null and one anchor.
- **Artifacts:** capture loss, entry-level dropout and per-cell capture.

Within that scope the pass excludes only gross excesses of false SUPPORTED on the pairs where the metric works. Its
limits:
- The truth about validity was circular (section 4.5).
- The SESOI came from the pilot (section 4.7).
- The one real anchor expected to succeed (R1) failed: two of its three claims fell outside their allowed sets
  ([`prereg/DEVIATIONS.md`](validation/prereg/DEVIATIONS.md), D1).

## 8. What is worth reusing

- **The test over donors.** Compute the metric per donor, then apply an exact permutation over donors (Monte Carlo
  above 20,000 relabelings) at four or more donors a group, a t interval at three, and no verdict at fewer. Use TOST
  for absence. Without the engine:
  [`comparators.py`](validation/prereg_v2/comparators.py) (b), checked against the engine number for number. With it:
  `metric_autopsy.effect.estimate_effect`, and the tests themselves are in `metric_autopsy.stats`, with numpy only.
- **Binomial thinning to equal depth** in place of matching cells on genes detected (`metric_autopsy.equalize`).
  Matching on n_genes deleted 32–41% of a real proliferation effect in the probes, while thinning kept 99–100% of
  real effects and cut an artifact to 5% ([`probes/README.md`](validation/probes/README.md), p03 and p11). It is valid
  for a composition estimand only.
- **Positive controls by injection** (`metric_autopsy.injected_signal`): a known change of a module or of a pair's
  coupling, planted by thinning real counts. The coupling probes come with a sham of the same thinning.
- **The QC parity check by strata** (`metric_autopsy.qc.qc_parity`) and the run log that counts repeated attempts at
  a claim (`metric_autopsy.provenance`).
- **The checklist:** [`references/red_flags.md`](references/red_flags.md) and the pre-registration form
  [`references/prereg_template.md`](references/prereg_template.md).
- **P1 as a benchmark** ([`validation/practice/`](validation/practice/)): 25 cards on public data with known answers
  (sex markers, loss of Y, random halves of the same donors) for any method that claims an effect between groups of
  donors.

## 9. Data

| Dataset | Used in | Source |
|---|---|---|
| OneK1K, PBMCs of 981 donors (10x 3' v2) | P1; W3 | CELLxGENE Census 2025-11-08, dataset 3faad104-2ab8-4434-816d-474d8d2641db; genotypes GEO GSE196829 |
| Human oligodendrocytes (MSSM cohort); mouse islet beta cells | validation v1 (backgrounds B1, B2) | CELLxGENE Census |
| The 8 papers' datasets; three collections measured with two technologies; Kang et al. 2018 | level B | public repositories (GEO, ArrayExpress) and the Census, per [`level_b/claims.md`](validation/level_b/claims.md) and [`level_b/JOURNAL.md`](validation/level_b/JOURNAL.md) |
| Tabula Muris Senis (FACS; droplet for W3) | the flagship audit; W3 | CELLxGENE Census |
| A synthetic planted confound (1,600 cells × 40 genes) | the demo and the tests | bundled (`metric_autopsy.cli.demo_data`) |
