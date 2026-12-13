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
