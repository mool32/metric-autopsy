# Practical checks on real cases: the journal

Every check's plan is committed before its run; every deviation and technical failure is recorded here before
anything is done about it (the owner's rule, carried over from level B and v2).

## P1-1 — 2026-12-13: the plan

The owner (2026-12-13): «давай уже все проверим на реальных кейсах и поймем работает ли это все вообще на практике».
`plan_p1.md` was written before any code of P1 and before any count was read. It builds on W3's outputs (the DNA call
of `results/v2-w3-loy-2`; v2's `JOURNAL.md` V3–V4), whose numbers were known when the cards were chosen: the anchor's
cell type (CD14-positive monocytes) and the pair are W3's; the other two types are W3's too, used here only for the
marker cards, whose answer does not rest on W3's construct.

## P1-2 — 2026-12-13: a precision before any code ran on data — the judgment gates resolved

`plan_p1.md` runs the engine "as level B's", whose `runs.py` left the judgment gates 4 and 7 pending (the engine's
default, `judgment_pending`): a detected effect is then INCONCLUSIVE, never SUPPORTED, so P1's positives could not be
detected by construction. P1 resolves them (`judgment_pending=False`), as validation v1's panel ran the engine and as a
user does after the skill's step 3 — here the cause of each positive is known (loss of Y, sex), which is what the
judgment gates ask for. The report gives, beside each verdict, what the default would have made of it (a SUPPORTED is
INCONCLUSIVE then). Found here: level B's runs were affected on 5 negative controls (level B's `JOURNAL.md`, J38).

## P1-3 — 2026-12-13: the run and its outcome (`p1/report.md`, by `p1.py report` from `results/practice-p1`)

**The run** (label `practice-p1`, workflow run 49096610207 at d012b02; `results/practice-p1` at ac5aad3, every file as its
SHA256SUMS): one attempt, every job succeeded. The extraction: CD14-positive monocytes 23,860 cells of 244 donors (26
men with loss of Y, 74 without, 16 between, 128 women), NK cells 49,792 of 322 men (65, 257), naive CD4 T cells 54,474
of 322 men (63, 259); 61,497 genes. The committed report is the run's, regenerated from its card files by the same
script with one section added (each card's numbers).

**The plan's reading: no.** The engine detects 4 of the 6 positives (it needed 5), does not detect the blind metric
(P1b: UNIDENTIFIABLE, `norm_pearson` unmeasured on 63 of 100 donors), and makes 0 false detections on the 18 nulls.
(b), the test over donors: 5 of 6, P1b none, 2 false detections; (a), over cells: 6 of 6, 10 false detections.
- **Detected:** loss of Y lowers RPS4Y1's mean in monocytes (+0.48 on log1p CP10k, groups[0] − groups[1]) and NK cells
  (+0.21); XIST higher in women (−0.61) and RPS4Y1 higher in men (+1.13) — each SUPPORTED (provisional).
- **Missed, P2_cd4** (naive CD4 T cells, where loss of Y is rarer than in the blood as a whole): effect +0.067 [−0.012,
  +0.146], p 0.076 — INCONCLUSIVE; (b) does not detect it either.
- **Missed, P1a** (loss of Y and the coupling, `mi_3bin`): NOT SUPPORTED by GATE 0 — library scale biases `mi_3bin` by
  0.0033 against a tolerance of 0.00044 (half the metric's response to GATE 4's probe, 0.00089), while the effect is
  −0.027. The same refusal falls on all three null splits of `mi_3bin`, where (b) claims an effect on one (−0.0098):
  the metric's depth bias makes differences between random halves, so the refusal protects; but the tolerance comes
  from the probe's response, which barely moves `mi_3bin` (a co-reduction by thinning) where loss of Y moves it
  strongly (co-absence) — v2's caveat of circularity, met on real data.
- **The nulls:** the engine says NO DETECTABLE EFFECT on 9, INCONCLUSIVE on 6 (one of them a difference detected only
  after the depth correction, which change 6 does not let stand), NOT SUPPORTED (GATE 0) on 3. (b)'s two false
  detections: `mi_3bin` on split 1, and XIST on one split of the women (−0.050, where the engine has p 0.053).
- **The judgment gates:** with the engine's default (pending) every SUPPORTED above is INCONCLUSIVE: a user who skips
  the skill's step 3 gets no SUPPORTED at all (P1-2).

## P1-4 — 2026-12-21: after the run, at the wrap-up — `p1.py` accepts the engine 0.4.0

The wrap-up renamed the frozen engine 0.4.0. Its code is 5a89f98's, the engine of the tag `v0.4.0.dev0`, and only
the version string changed (`WRAPUP.md`). `p1.py` refused any engine but `0.4.0.dev0`, so after the rename it
stopped, and `test_two_cards_end_to_end_with_the_engine` was skipped in CI. Both now accept `0.4.0.dev0` and
`0.4.0`. The recorded run (P1-3) used `0.4.0.dev0`, and nothing in its outcome changes.
