# The wrap-up: the plan, before any file is removed

Written on 2026-12-21 on the owner's decision «закрываем а точнее заворачиваем проект; не особо это работает как
концепция успешная; поэтому давай выделим все самое полезное из него и опубликуем а все лишнее уберем», before any
file is removed. The last commit before the wrap-up is **c8586bc**: the **archive commit**. Everything removed below
stays in the history there, and in the results branches.

## Why the project ends (numbers already in the record)

- **P1, real cases with known answers** (`validation/practice/p1/report.md`): the engine detected 4 of 6 known
  effects with 0 false detections on 18 real nulls. A test over donors without gates detected 5 of 6 with 2 false
  detections, and a test over cells 6 of 6 with 10 false detections. The plan fixed its reading before the run:
  the engine works on these cases if it detects at least 5 of 6 and makes at most 1 false detection. **The reading
  was no.**
- **Level B, published claims** (`validation/level_b/runs_report/report.md`): on the 30 claims it ran, the
  engine supported none and found no effect absent on any. It returned 22 UNIDENTIFIABLE, 6 INCONCLUSIVE and 2 NOT
  SUPPORTED (metric invalid).
- **Validation v1** (`validation/prereg/v1.md`, branch `results/panel-v1`): passed, within its narrow scope only.
  Its truth about a metric's validity came from GATE 4's own mechanism, so it was circular.

## The principles

1. **Keep** what a reader needs to use the code, or to check a finding of `FINDINGS.md`: each kept study's
   protocol, deviations, code and report. **Remove** the process: drafts, superseded work, bulk intermediate
   records, one-off workflows and status cards.
2. **Nothing is lost.** What is removed stays at the archive commit c8586bc. `validation/README.md` lists each
   removed part with a permalink. Kept documents of record are not edited: their references to removed files
   resolve at the archive commit.
3. **No new numbers.** `FINDINGS.md` quotes only numbers that the repository's scripts already produced, each
   with its source.
4. **The code is frozen.** `src/` is the engine of 5a89f98 (the tag `v0.4.0.dev0`). Only its version string
   changes, to the final 0.4.0. There is no refactoring at the end of a project.
5. **Every kept test still runs.** A file stays if a kept test or a kept script imports it.

## What stays

| Path | Why |
|---|---|
| `src/metric_autopsy/`, `scripts/`, `tests/`, `conftest.py`, `pyproject.toml` | the engine (frozen) and its tests |
| `references/`, `SKILL.md`, `AGENTS.md`, `llms.txt` | the checklist, the agent front ends (status lines updated) |
| `README.md` (rewritten), `FINDINGS.md` (new), `CHANGELOG.md` (final entry), `PROJECT.md` (the final status card) | what the project found and how it ends |
| `LICENSE`, `CITATION.cff` (version 0.4.0), `.gitignore`, `.github/workflows/ci.yml` | |
| `validation/README.md` (new) | the index of the record and the permalinks to what was removed |
| `validation/probes/` | the development set: v0.1.1's failures, and the regression tests |
| `validation/prereg/` | validation v1: protocol, code, logs (the probes p14 to p16 and W1's tests import it) |
| `validation/exploratory/`, without the real pilot | the analyses of v1 and of the engine's design that `FINDINGS.md` cites |
| `validation/plans/` | the protocols of the published-claims test and of v2, and the specification of v0.4 |
| `validation/practice/` | P1: plan, journal, code, tests, report (reusable as a benchmark) |
| `validation/prereg_v2/` | its code is used by P1 (the comparators) and by W3 (the call of loss of Y from DNA); v2 stops after W3 |
| `validation/level_b/`: `PLAN.md`, `JOURNAL.md`, `claims.md`, `claims.json`, `decision_sheet.md`, `plan_runs.md`, `runs_report/` | the published-claims test: steps, deviations, claims, report |
| `validation/flagship_audit/`: `README.md`, `REPORT.md`, `mouse_level.log` | the audit of the preprint's real-data claim |

## What goes (in the history at c8586bc)

| Path | Files | Why |
|---|---|---|
| `paper/` | 21 | the v0.1.1 manuscript (superseded, not to be posted) and the paused v0.3 draft, with figures and the arXiv bundle |
| `examples/mi_coupling_tms/` | 5 | the worked example of the preprint's claim: its outputs are v0.1.1's, and the audit found the design it describes does not hold |
| `validation/flagship_audit/`: `audit_tms.py`, `mouse_level.py`, `requirements-audit.txt` | 3 | they need `examples/`; they ran at the tag `v0.3.0-prereg`, which keeps them |
| `validation/exploratory/real_pilot*`, `test_real_pilot*` | 56 | the six pilot runs on real data, the development set of v0.4; P1 and level B supersede them as real-data evidence |
| `validation/level_b/`: everything but the documents above | 329 | the search, the screening passes, amendment 1, data specifications, verdicts and run scripts; their outputs are on the `results/level-b-*` branches |
| `.github/workflows/`: every workflow but `ci.yml` | 20 | one-off runs; each run is recorded with its results branch |
| `RELEASE_NOTES_v0.3.0.md`, `DATASETS.md` | 2 | the draft notes of a release that was never made; the datasets move to `FINDINGS.md` |

About 436 of the 637 files go, and about 11 of the 16 MB.

## Publication: who does what

| Step | Who | Status |
|---|---|---|
| 1. The cleaned tree on `claude/v0.4`, with CI green | this session | done: f628a32 and 962934f, CI green |
| 2. Onto `main`: PR #3 retargeted to `main`, since its branch holds every commit of #1 and #2, and merged with a merge commit; #1 and #2 closed as included | the owner, or this session on the owner's word | approved by the owner on 2026-12-21 («Слить и выпустить») |
| 3. The final release `v0.4.0` from `main`. A GitHub release makes Zenodo archive it under the concept DOI 10.5281/zenodo.21195679. This session's git proxy refuses tag pushes (HTTP 403), but the release can be made in GitHub's interface | the owner | approved by the owner on 2026-12-21 («Слить и выпустить») |
| 4. The repository archived (read-only) after the release | the owner, optional | open |
| 5. The branches. After the merge, delete `claude/confident-cori-sjeisb`, `claude/real-pilot` and `claude/v0.4`. Keep the 37 `results/*` branches and the two `prereg/*` branches (`prereg/panel-v1` and its dry run's): they are the raw record that the kept documents cite | the owner | open |
| 6. A preprint built from `FINDINGS.md` | the owner, optional | not planned |
| 7. PyPI | — | not planned: nobody maintains the package after the end |

The tag `v0.4.0.dev0` (5a89f98) need not be pushed: v0.4.0 is the same engine.
