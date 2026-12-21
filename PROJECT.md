# metric-autopsy — status card

> The single source of truth for where this project is. Update it at every stage transition.
> Lifecycle and rules: ../_meta/RESEARCH_FLOW.md

**Stage:** 0 Seed · 1 Pre-reg · 2 Execute · 3 Verdict · 4 Write-up · **5 Publish** · 6 Archive.
The owner wrapped the project up on 2026-12-21: «не особо это работает как концепция успешная». The write-up is
done (`FINDINGS.md`), and the tree is cleaned (`WRAPUP.md`). Waiting for the owner: the merge to `main`, then the
final release `v0.4.0` (Zenodo). Archive after that.  ← current
**One-liner:** A gate system — shipped as a Claude Code skill, a pip package, *and* an MCP server — that red-teams a
computed single-cell metric to tell biological signal apart from QC/technical/mathematical artifacts.
**Started:** 2026-07-04   **Last update:** 2026-12-21

The full card as it stood before the wrap-up is `PROJECT.md` at the archive commit
[c8586bc](https://github.com/mool32/metric-autopsy/blob/c8586bcdfcb16535fac8b0fcfafdcfa91d2944d6/PROJECT.md).

## Links
- GitHub: https://github.com/mool32/metric-autopsy (public)
- The final report: `FINDINGS.md`. No preprint; the v0.1.1 manuscript and the v0.3 draft were not posted, and they
  stay at the archive commit.
- Zenodo DOI: **10.5281/zenodo.21195679** (concept, resolves to the latest release: v0.1.1 until v0.4.0 is released)
- Portfolio entry: pending — `mool32.github.io/_data/publications.yml` + `papers.bib`

## Origin
Direct descendant of `perceptual_modules/paper1/oscilatory/docs/metric_validation_checklist.md`
— the "work over the errors" written after ACP, β-heart, and MI-coupling each failed. This repo
turns that checklist into runnable behavior.

## Seed (stage 0)
- **Question:** Can the "compute → believe" default be replaced by a reusable "state commitments
  → red-team → then believe" workflow that catches QC/technical/mathematical artifacts *before* a
  claim is made — packaged so it reaches both the Claude-skill audience and the pip audience?
- **Why it matters:** The three failures cost weeks each and would have produced false papers.
- **What would falsify it:** If the gates cannot separate a known-confounded metric (mi_3bin on a
  planted QC confound) from a known-clean one on the same data — i.e. if they neither catch the
  artifact nor pass the real signal.

## Verdict (2026-12-21)
- **The workflow catches artifacts, and pays for it in real signal.** On validation v1's panel the gates cut false
  detections on null data from 8.4% (a test over donors) to 1.6%. They also cut detections of real effects at the
  high expression level from 67.8% to 44.9%.
- **The real cases.** In P1 the engine detected 4 of 6 real effects with known answers, with 0 false detections on
  18 nulls. Its plan's criterion (5 of 6) was not met. On 30 published claims it supported none and found no effect
  absent on any.
- **Most of the value is one step without gates:** the metric computed per donor and tested over donors.
- **The pre-registered validation v1 passed, within its narrow scope only.** Its truth about validity was circular.
- Details and sources: `FINDINGS.md`.

## Open (the owner)
- Approved by the owner on 2026-12-21 («Слить и выпустить»): PR #3 merged onto `main`, #1 and #2 closed as
  included, and the release `v0.4.0` from `main`, which Zenodo archives (`WRAPUP.md`, steps 2 and 3).
- [ ] Archive the GitHub repository, optional (step 4).
- [ ] Delete the `claude/*` branches after the merge; keep `results/*` and `prereg/*` (step 5).
- [ ] Portfolio entry.
