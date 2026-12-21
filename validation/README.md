# The record

This directory holds the studies that tested metric-autopsy. [`FINDINGS.md`](../FINDINGS.md) reads them. The
project ended on 2026-12-21 ([`WRAPUP.md`](../WRAPUP.md)). Its process was removed from this tree then: drafts,
bulk intermediate records and one-off workflows. Every removed file stays at the **archive commit**
[c8586bc](https://github.com/mool32/metric-autopsy/tree/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6), and
[`REMOVED.txt`](REMOVED.txt) lists all 436 of them.

**Documents of record are not edited.** The kept plans, journals and reports name files that are no longer here. Each
such path resolves at the archive commit, at
`https://github.com/mool32/metric-autopsy/blob/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6/<path>`. The raw results of
each run are on its `results/*` branch, with their SHA256SUMS.

| Study | Its question | Kept here | Its raw results | Removed at the wrap-up |
|---|---|---|---|---|
| [`probes/`](probes/): the development set | does the engine give the verdict a synthetic case's construction makes true? | everything: probes, logs, regression tests | in the logs | — |
| [`prereg/`](prereg/): validation v1, pre-registered and blind | the error rates of v0.3.0-prereg within v1's scope | protocol (`v1.md`), code, logs, deviations | `results/panel-v1`, `results/panel-v1-r1`, `results/panel-v1-dry`, `prereg/panel-v1`; tags `v0.3.0-prereg`, `panel-v1-run` | its workflow, `validation.yml` |
| [`exploratory/`](exploratory/): the analyses after v1 and of the engine's design | what the gates add over a test over donors (`v1_analyzers`), v1 by level, truth and null cell, GATE 4's module probe, change 17', the backgrounds' metadata | those analyses, with their logs | — | the six pilot runs on real data (`real_pilot*`; branches `results/real-pilot` to `results/real-pilot-6`, `results/marsh-metadata`), the development set of v0.4 |
| [`plans/`](plans/) | the specification of v0.4; the protocols of the published-claims test and of v2 | everything | — | — |
| [`flagship_audit/`](flagship_audit/) | do the preprint's real-data claims (v0.1.1, §4) hold? | `README.md`, `REPORT.md`, `mouse_level.log` | `results/flagship-audit` | `audit_tms.py`, `mouse_level.py`, `requirements-audit.txt`: they need the removed `examples/`, and the tag `v0.3.0-prereg`, where they ran, keeps them |
| [`level_b/`](level_b/): published claims | do published claims of changed co-expression hold over donors, and what does the engine say? | the steps (`PLAN.md`), the journal, the claims, the decision sheet, the plan of the runs, the report (`runs_report/`) | the `results/level-b-*` branches | the search, the screening passes, amendment 1, data specifications, verdicts, and the code and tests of every step (329 files) |
| [`prereg_v2/`](prereg_v2/): validation v2 | the second validation, stopped after its third step (W3) at the wrap-up | everything: the draft protocol (`v2.md`), W1's comparators (P1 uses them), W2's model, W3's checks | `results/v2-w3-loy` (first attempt, failed: `JOURNAL.md` V3), `results/v2-w3-loy-2`, `results/v2-w3-tms` | its workflow, `v2-w3.yml` |
| [`practice/`](practice/): P1 | on real cases whose answer is known, does the engine detect true effects and stay silent on nulls? | everything | `results/practice-p1` | its workflow, `practice-p1.yml` |

**To rerun a study**, use its workflow at the archive commit: it pins the runner, Python and each package
(`prereg/requirements-*.txt`) and installs the engine of record. P1 and level B ran on the engine of 5a89f98, the tag
`v0.4.0.dev0`. The `src/` of this tree is that engine; only its version string differs (0.4.0).
