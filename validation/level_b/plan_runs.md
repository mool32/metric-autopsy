# Level B: the runs on the engine of 5a89f98 — the plan, before any run

The owner (2026-11-29): «Список утверждаю по рекомендациям, запускай прогоны»; the recommendations are written out
in `JOURNAL.md`, J33. `real_claims.md`, "The runs", and `../plans/level_b_protocol.md`, section 12.3, fix what is
run; this plan fixes how, before any run. Nothing here is fitted to a claim: every setting is one rule for all.
Every deviation goes into `JOURNAL.md`.

## 1. What is run

- **The claims** (`runs_claims.json`, written by `runs.py claims` from `amendment1/kept_claims.json`, the data specs
  and this plan's table of directions): the 34 kept claims less R00765's two (J33, 5) and R00653's 3 and 4 (the same
  genes as its 1 and 2, which are run as listed by both passes: J33, 3) — **30 claims in 7 papers**, 6 of them listed
  by one pass (R01795:4–7, R02175:5–6), reported so.
- **On every dataset whose spec names the claim** (S5's specs, the same files, checked by their SHA256 against S5's
  reports). A claim's **primary dataset** is the one the first question counts: R02175's E-MTAB-5061 (the authors'
  beta cells, counts raw); R01795:2's B cells (`R01795_b`); every other claim's one dataset. The others are run and
  reported apart (R02175's GSE153855 and GSE214517, R01795:2's CD4+ T cells): a dataset that fails a check is still
  run (12.3).
- **The cells:** the spec's (its groups, donors and filters, as S5 read them). Where the authors' cells are not
  identifiable from the deposit (R00189: every ileal cell; R02175's GSE153855: every cell; R01962: the paper's
  stated filter gives 10 patients, not its 8), the claim runs on the spec's cells and is flagged so.
- **A compute bound, the same for every dataset:** at most 1,000 cells per donor and group, drawn without
  replacement by a generator keyed on 20261129 and the dataset's name; every cell kept where fewer. Every gene is
  kept (the cells' totals are the metric's).
- **The renamed symbols** (J33, 5): a set's symbol absent from the dataset is replaced by its one previous HGNC
  symbol present in it (`runs_plan/renamed_symbols.json`), recorded per claim and dataset.

## 2. The three analyses (`real_claims.md`)

- **The metric:** a pair's, `norm_pearson(gene_a, gene_b)`; a set's, `set_norm_pearson(genes)` — the engine's
  reference metrics by name, the same arithmetic in `../prereg_v2/comparators.py` (checked against the engine there).
- **(a) the test over cells** (`comparators.cell_test`): the metric on each group's cells, a permutation over cells.
  Reported, not compared: it stands for the paper's own analysis over pooled cells, not its exact method.
- **(b) the test over donors** (`comparators.donor_values` and `donor_test`): each donor's value (in a paired
  design each donor's difference), the engine's graded rule coded apart, its strata as (d)'s; the TOST and EFFECT
  BELOW SESOI at the margin of (d)'s effective SESOI in the metric's units (`effective_sesoi_raw`: both judge one
  difference against one margin, v2's proposal Q2); where (d) gives none, (b) claims no absence. Its conclusion
  (12.3): supports the claim (an effect in its direction); does not (not detected, an absence, below the SESOI, or
  against the direction); cannot run (fewer donors than the graded rule needs, or the metric not measured).
- **(d) the engine** (`run_autopsy` of v0.4.0.dev0, installed from the commit 5a89f98; the runner checks that the
  module it imports is that install): the metric bound to the claim's genes; `group_col` the spec's group,
  `groups` (reference, condition) and the claim's direction from the table below; `replicate_col` the donor;
  `within` the sex label where the spec names one, every donor run has one and each group holds both sexes
  (otherwise none); `signal_test` the pair's `coupling` probe, or the set's `coupling_set` over its genes
  (`couple="all"`); `pair_metric` `norm_pearson` (a pair) or `gene_metric` `set_norm_pearson` (a set) for the check
  of specificity; no GATE 5 controls (no paper names them; GATE 4's probe shows the metric's response); seed 0,
  `n_perm` 1000; `prereg`: estimand `composition`, the direction, **SESOI 0.1 on the construct's scale** (for a pair
  a change of the correlation of log expected expression, for a set of the mean correlation over its pairs: the
  pilot's for pairs, A8), and the claim's key and dataset as commitments.

| Claims | groups (reference, condition) | direction |
|---|---|---|
| R00189:1–5 | Uninvolved, Involved | increase (higher in inflamed) |
| R00653:1–2 | Healthy, COVID | increase (higher in COVID-19) |
| R01225:1–5 | normal, tumour | increase (higher in the tumour) |
| R01795:1–7 | Healthy, COVID | two-sided (an unsigned test of rewiring) |
| R01962:1 | Pre-treatment, Post-treatment | increase |
| R01962:2 | Pre-treatment, Post-treatment | decrease |
| R02175:1–6 | non-T2D (normal, Healthy), T2D | decrease (de-coordinated in T2D) |
| R02693:1–3 | Ctrl, Disease | decrease (lower in PD) |

Both passes give each claim the same direction. R01795:2 and :7 name a hub of the set (IFITM3, BST2); R00653:2 the
pairs between two pathways: the set's mean over all its pairs stands for them, said with their results.

## 3. The controls

(b) and (d) as above on the controls of S6 (`results/level-b-controls` at 9e20beb): N1–N3's 26 claims each (24 pairs,
2 sets; the same donors in conditions A and B, paired; each claim's direction its `higher_in`) and Kang et al.'s
K1p1 (ISG20–IFI6, higher in the stimulated cells), from the run's extractions (artifact `level-b-controls-data` of
workflow run 42866887133, each checked against its SHA256 in `claims.json`), with the same SESOI and rules. The truth
by construction: on N1–N3 no difference (a technical contrast only); on K1 an effect above the SESOI by selection.
From them `../prereg_v2/exchange.py` gives r, l, r₁ and π\*_real = r / (r + l/4 − r₁), with intervals over the four
control datasets (`real_claims.md`).

## 4. What is reported

- Per claim and dataset: (a), (b) and (d), with the flags of section 1; the claims (d) could not measure.
- **12.3's two counts**, as claims and as papers, with the reasons: (b) does not support or cannot run; the check
  of origin (S5's, unchanged).
- **The first question:** per paper, whether (d) changes (b)'s conclusion — their calls (`exchange.engine_call` and
  (b)'s, `exchange.CALLS`) differ — on more than half of its claims on their primary datasets; the share of papers
  so changed. **7 papers, fewer than the 20 the threshold needs** (`real_claims.md`): the share is reported, not
  judged.
- **The second question:** π\*_real from the controls; π is not estimable (no independent verdict: S4), so the rule
  "π below π\*_real" cannot be applied, said so.
- Every set's result carries 12.1's two caveats (v1 does not cover the set's path; the set's definition not checked
  against Levy et al. 2020).

## 5. How it runs

`runs.py` (tested on fabricated data, its dry run in CI), by the workflow `level-b-runs.yml`: one job per dataset and
one for the controls, labelled `level-b-runs`; the files fetched as S5 fetched them (an R object exported by R), the
engine installed from a worktree of 5a89f98, the runner from the branch's head run with `python -I`; results to
`results/level-b-runs` with SHA256SUMS. One attempt; a second only after a technical failure, recorded in the
journal.
