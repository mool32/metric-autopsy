# P1: the engine on real cases whose answer is known — the report (`plan_p1.md`)

Exploratory: a handful of real cases with known answers, not rates. Every number is read from the run's card files by `p1.py report`.

| Analyzer | detections on the 6 positives | P1b (blind metric) | false detections on the 18 nulls |
|---|---|---|---|
| (a) test over cells | 6 of 6 | none | 10 of 18 |
| (b) test over donors | 5 of 6 | none | 2 of 18 |
| (d) the engine | 4 of 6 | none | 0 of 18 |

**The plan's reading:** the engine works on these cases (at least 5 of 6 detected, P1b not detected, at most 1 false detection on 18 nulls): **no**.

The engine runs with the judgment gates resolved (`JOURNAL.md` P1-2); with its default (pending) each SUPPORTED below would be INCONCLUSIVE (judgment_pending).

| Card | answer | type | metric | donors | (a) | (b) | (d) verdict (cause) |
|---|---|---|---|---|---|---|---|
| N1_s1_P1a | null | mono | mi_3bin | half1 37, half2 37 | effect ✗ | effect ✗ | NOT SUPPORTED (metric_invalid_gate0) |
| N1_s1_P1b | null | mono | norm_pearson | half1 37, half2 37 | none | absent | INCONCLUSIVE (detected_only_after_correction) |
| N1_s1_P2_cd4 | null | cd4 | marker_log1p_cp10k | half1 129, half2 130 | against ✗ | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s1_P2_mono | null | mono | marker_log1p_cp10k | half1 37, half2 37 | none | absent | INCONCLUSIVE (effect_inconclusive) |
| N1_s1_P2_nk | null | nk | marker_log1p_cp10k | half1 128, half2 129 | against ✗ | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s2_P1a | null | mono | mi_3bin | half1 37, half2 37 | none | none | NOT SUPPORTED (metric_invalid_gate0) |
| N1_s2_P1b | null | mono | norm_pearson | half1 37, half2 37 | against ✗ | absent | INCONCLUSIVE (absence_untested_metric) |
| N1_s2_P2_cd4 | null | cd4 | marker_log1p_cp10k | half1 129, half2 130 | effect ✗ | none | INCONCLUSIVE (effect_inconclusive) |
| N1_s2_P2_mono | null | mono | marker_log1p_cp10k | half1 37, half2 37 | none | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s2_P2_nk | null | nk | marker_log1p_cp10k | half1 128, half2 129 | against ✗ | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s3_P1a | null | mono | mi_3bin | half1 37, half2 37 | none | none | NOT SUPPORTED (metric_invalid_gate0) |
| N1_s3_P1b | null | mono | norm_pearson | half1 37, half2 37 | none | absent | INCONCLUSIVE (absence_untested_metric) |
| N1_s3_P2_cd4 | null | cd4 | marker_log1p_cp10k | half1 129, half2 130 | against ✗ | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s3_P2_mono | null | mono | marker_log1p_cp10k | half1 37, half2 37 | none | none | NO DETECTABLE EFFECT (no_detectable_effect) |
| N1_s3_P2_nk | null | nk | marker_log1p_cp10k | half1 128, half2 129 | against ✗ | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N2_s1_P3a | null | mono | marker_log1p_cp10k | half1 64, half2 64 | effect ✗ | none | INCONCLUSIVE (effect_inconclusive) |
| N2_s2_P3a | null | mono | marker_log1p_cp10k | half1 64, half2 64 | none | absent | NO DETECTABLE EFFECT (no_detectable_effect) |
| N2_s3_P3a | null | mono | marker_log1p_cp10k | half1 64, half2 64 | effect ✗ | effect ✗ | INCONCLUSIVE (effect_inconclusive) |
| P1a | detect | mono | mi_3bin | none 74, loy 26 | effect | effect | NOT SUPPORTED (metric_invalid_gate0) ✗ |
| P1b | blind | mono | norm_pearson | none 74, loy 26 | none | none | UNIDENTIFIABLE (unmeasured) |
| P2_cd4 | detect | cd4 | marker_log1p_cp10k | none 259, loy 63 | effect | none ✗ | INCONCLUSIVE (effect_inconclusive) ✗ |
| P2_mono | detect | mono | marker_log1p_cp10k | none 74, loy 26 | effect | effect | SUPPORTED (provisional until replicated) [underpowered relative to the SESOI] (provisional) |
| P2_nk | detect | nk | marker_log1p_cp10k | none 257, loy 65 | effect | effect | SUPPORTED (provisional until replicated) [underpowered relative to the SESOI] (provisional) |
| P3a | detect | mono | marker_log1p_cp10k | men 116, women 128 | effect | effect | SUPPORTED (provisional until replicated) (provisional) |
| P3b | detect | mono | marker_log1p_cp10k | men 116, women 128 | effect | effect | SUPPORTED (provisional until replicated) (provisional) |
