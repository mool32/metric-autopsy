[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21195679.svg)](https://doi.org/10.5281/zenodo.21195679)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![CI](https://github.com/mool32/metric-autopsy/actions/workflows/ci.yml/badge.svg)](https://github.com/mool32/metric-autopsy/actions/workflows/ci.yml)

# metric-autopsy (concluded)

**Red-team a single-cell metric before you believe it.** This was a gate system that ran a metric computed from
single-cell RNA counts through eight checks (a nuisance's bias, QC parity, the correction and the effect, visibility
in the raw data, response to an injected signal, controls, replication, the effect's size) and decided one verdict.
It shipped as a Python package, a Claude Code skill and an MCP server.

Theodor Spiro | [ORCID 0009-0004-5382-9346](https://orcid.org/0009-0004-5382-9346) | tspiro@vaika.org

> **Status: concluded on 2026-12-21. The engine is frozen at 0.4.0.** On real data the gate system was specific but
> rarely decisive. On six real effects with known answers it detected 4, with no false detection on 18 real nulls,
> short of the criterion fixed before the run. On 30 published claims it supported none and found no effect absent
> on any. Most of what it did right comes from one step that needs no gates: computing the metric per donor and
> testing donors. **[`FINDINGS.md`](FINDINGS.md)** is the final report. The project's pre-registered validation, v1,
> passed only within its narrow scope (one metric, the log-normalized Pearson correlation of a gene pair; scRNA-seq
> counts; two backgrounds; three planted artifacts). Nothing shows the engine valid outside it.

## What it found

1. **Cells are not replicates.** On null data a permutation test over cells claimed a difference on 29.4% of
   validation v1's 7,110 null cards (nominal 5%), and on 10 of P1's 18 real nulls. Testing over donors brought these
   down to 8.4% and 2 of 18.
2. **The gates trade sensitivity for specificity.** Over a plain test over donors, they cut false detections on v1's
   null data from 8.4% to 1.6%, mostly by refusing metrics that are blind to the change. They also cut detections of
   real effects at the high expression level from 67.8% to 44.9%.
3. **Published co-expression claims could rarely be checked at the level of donors.** Of 30 claims from 8 papers,
   the test over donors could not run on 24 (the genes were not measured in enough donors) and did not support the
   other 6.
4. **Equal depth does not make two technologies comparable.** On the same donors measured as cells against nuclei,
   or with 10x 3' against 5' chemistry, the engine claimed an effect on 13 of 78 gene pairs and sets.
5. **The claim that started the project did not hold at the level of its design**, though the old engine's verdict
   reproduced.

Each number's source, its scope and the lessons for anyone building such a tool are in [`FINDINGS.md`](FINDINGS.md).

## What is worth reusing

- **The test over donors.** Compute the metric once per donor (or sample), then compare donors. Use an exact
  permutation at four or more donors per group, a t interval at three, and no verdict at fewer; use TOST to claim
  absence. It needs numpy only:

  ```python
  import numpy as np
  from metric_autopsy.stats import permutation_test_nested

  y = np.array([...])   # the metric, one value per donor
  g = np.array([...])   # 1 for the first group, 0 for the second
  s = np.zeros(len(y))  # strata (e.g. sex); all zeros when there are none
  res = permutation_test_nested(y, g, s)   # exact up to 20,000 relabelings, Monte Carlo beyond
  print(res.p, res.method, res.min_attainable_p)
  ```

  A standalone version that does not import the engine is
  [`validation/prereg_v2/comparators.py`](validation/prereg_v2/comparators.py) (analyzer (b)).
- **Binomial thinning to equal depth** (`metric_autopsy.equalize`), in place of matching cells on genes detected,
  which deletes real effects. It is valid for a composition estimand only.
- **Positive controls by injection** (`metric_autopsy.injected_signal`): a known change of a module or of a pair's
  coupling, planted by thinning real counts.
- **The QC parity check by strata** (`metric_autopsy.qc.qc_parity`), and a run log that counts repeated attempts at a
  claim (`metric_autopsy.provenance`).
- **The checklist:** [`references/red_flags.md`](references/red_flags.md),
  [`references/gates.md`](references/gates.md), [`references/prereg_template.md`](references/prereg_template.md).
- **A benchmark with known answers on public data:** P1's 25 cards ([`validation/practice/`](validation/practice/)):
  sex markers, loss of Y called from DNA, and random halves of the same donors, all in OneK1K.

## Using the engine (frozen)

```bash
pip install "git+https://github.com/mool32/metric-autopsy.git"   # numpy + pandas; extras: [scipy] [anndata] [plots] [mcp] [dev]
metric-autopsy --demo --no-stop          # the reference run on a bundled synthetic confound, no download
pytest -q                                 # from a clone with .[dev]: tests/ and the validation suites
```

The Python API is `metric_autopsy.run_autopsy`. The verdict rule, `report.decide`, is shared by the API, the CLI
(`metric-autopsy`) and the MCP server (`metric-autopsy-mcp`, tools `autopsy_report`, `qc_parity_report`,
`list_metrics`, `demo_report`). The Claude Code skill is [`SKILL.md`](SKILL.md), and agents should read
[`AGENTS.md`](AGENTS.md). Declare the pre-registration (estimand, direction, replicate unit, SESOI) before a run. A
SESOI is on the construct's scale by default, and `--sesoi-scale observed` puts it in the metric's own units. By
default the judgment gates stay pending, so a detected effect reads INCONCLUSIVE until a person resolves them.
Nobody maintains the package after 2026-12-21.

## Repository layout

```
├── FINDINGS.md          # the final report
├── WRAPUP.md            # how the project was wrapped up: what was kept, what was removed, the publication steps
├── src/metric_autopsy/  # the engine (gates, qc, equalize, effect, stats, injected_signal, report, cli, mcp_server)
├── tests/               # its tests
├── references/          # gate definitions, red flags, the pre-registration form
├── SKILL.md · AGENTS.md · llms.txt
└── validation/          # the record: probes, validation v1, analyses, plans, the flagship audit,
                         # published claims (level B), v2 (stopped after W3), P1 — see validation/README.md
```

Everything removed at the wrap-up is at the archive commit
[c8586bc](https://github.com/mool32/metric-autopsy/tree/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6). That covers the
superseded manuscripts, the worked example, the six pilot runs, level B's intermediate records and the one-off
workflows. [`validation/REMOVED.txt`](validation/REMOVED.txt) lists every file.

## Citation

> Spiro, T. (2026). *metric-autopsy* (the version you used). Zenodo. https://doi.org/10.5281/zenodo.21195679

Citation metadata is in [`CITATION.cff`](CITATION.cff).

## License

MIT, see [LICENSE](LICENSE). The manuscripts and figures removed at the wrap-up stay under CC-BY-4.0 at the archive
commit.
