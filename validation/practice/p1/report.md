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

## Each card's numbers

| Card | (a) est, p | (b) est, margin, tier | (d) the engine's verdict in full |
|---|---|---|---|
| N1_s1_P1a | -0.006909, 0.021 | -0.009768, 0.001034, permutation | NOT SUPPORTED — metric invalid: 'library_scale' biases the metric (signal inflated): 0.002793 (95% lower bound 0.002335) against a tolerance of 0.0005172 (0.5 x SESOI; z=12.0) — the nuisance can create a difference with no biology; the groups' technical difference (the metric on the null, the replicates) +0.003382, 90% interval [-0.002295, +0.009058], not shown within ±0.0005172 |
| N1_s1_P1b | -0.03047, 0.53 | -0.09561, 0.2024, permutation | INCONCLUSIVE — effect -0.1253 [-0.2353, -0.01529] at equal depth, p=0.029 (monte-carlo permutation), but the raw difference -0.09561 is not detected at the replicate level in that direction (p=0.0879): a correction can only remove a conclusion, never create one |
| N1_s1_P2_cd4 | -0.03592, 0.001 | -0.01364, 0.1005, permutation | NO DETECTABLE EFFECT — effect +0.002215 [-0.06214, +0.06656]: the 90% interval lies within ±0.1005 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.09825, +0.1028] over the replicates; TOST) |
| N1_s1_P2_mono | 0.01995, 0.332 | 0.01575, 0.08422, permutation | INCONCLUSIVE — effect +0.03438 [-0.04026, +0.109], p=0.385 (monte-carlo permutation); neither detected nor equivalent within ±0.08422 [underpowered relative to the SESOI] |
| N1_s1_P2_nk | -0.02082, 0.048 | -0.02077, 0.09368, permutation | NO DETECTABLE EFFECT — effect -0.01786 [-0.06861, +0.03289]: the 90% interval lies within ±0.09368 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.09202, +0.09533] over the replicates; TOST) |
| N1_s2_P1a | -0.002204, 0.443 | 0.008328, 0.0004173, permutation | NOT SUPPORTED — metric invalid: 'library_scale' biases the metric (signal inflated): 0.00289 (95% lower bound 0.002363) against a tolerance of 0.0002087 (0.5 x SESOI; z=10.7) — the nuisance can create a difference with no biology; the groups' technical difference (the metric on the null, the replicates) +0.002987, 90% interval [-0.002519, +0.008493], not shown within ±0.0002087 |
| N1_s2_P1b | 0.1306, 0.004 | 0.1003, 0.2073, permutation | INCONCLUSIVE — no detectable effect within the SESOI, but the metric's response to signal is untested, so absence cannot be claimed |
| N1_s2_P2_cd4 | 0.02499, 0.003 | 0.04929, 0.09951, permutation | INCONCLUSIVE — effect +0.05723 [-0.00682, +0.1213], p=0.0699 (monte-carlo permutation); neither detected nor equivalent within ±0.09951 |
| N1_s2_P2_mono | -0.01281, 0.568 | 0.001019, 0.08385, permutation | NO DETECTABLE EFFECT — effect +0.007668 [-0.06689, +0.08223]: the 90% interval lies within ±0.08385 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.08106, +0.08664] over the replicates; TOST) [underpowered relative to the SESOI] |
| N1_s2_P2_nk | -0.06134, 0.001 | -0.04762, 0.09438, permutation | NO DETECTABLE EFFECT — effect -0.0385 [-0.08896, +0.01197]: the 90% interval lies within ±0.09438 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.09274, +0.09601] over the replicates; TOST) |
| N1_s3_P1a | -0.0009454, 0.762 | -0.003158, 0.001226, permutation | NOT SUPPORTED — metric invalid: 'library_scale' biases the metric (signal inflated): 0.002761 (95% lower bound 0.002221) against a tolerance of 0.0006132 (0.5 x SESOI; z=10.0) — the nuisance can create a difference with no biology; the groups' technical difference (the metric on the null, the replicates) -0.002833, 90% interval [-0.008224, +0.002559], not shown within ±0.0006132 |
| N1_s3_P1b | -0.0467, 0.333 | -0.0466, 0.2031, permutation | INCONCLUSIVE — no detectable effect within the SESOI, but the metric's response to signal is untested, so absence cannot be claimed |
| N1_s3_P2_cd4 | -0.03659, 0.001 | -0.03513, 0.101, permutation | NO DETECTABLE EFFECT — effect -0.02003 [-0.0842, +0.04413]: the 90% interval lies within ±0.101 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.09878, +0.1032] over the replicates; TOST) |
| N1_s3_P2_mono | 0.007414, 0.72 | -0.0266, 0.08407, permutation | NO DETECTABLE EFFECT — effect -0.01669 [-0.09063, +0.05726]: the 90% interval lies within ±0.08407 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.08093, +0.08721] over the replicates; TOST); absence shown only after the depth correction: on the uncorrected data the 90% interval [-0.0888, +0.0356] is not within ±0.08407 [underpowered relative to the SESOI] |
| N1_s3_P2_nk | -0.04409, 0.001 | -0.04891, 0.0946, permutation | NO DETECTABLE EFFECT — effect -0.03714 [-0.08771, +0.01344]: the 90% interval lies within ±0.0946 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.09288, +0.09633] over the replicates; TOST) |
| N2_s1_P3a | -0.03366, 0.022 | -0.02976, 0.05337, permutation | INCONCLUSIVE — effect -0.02736 [-0.07567, +0.02095], p=0.267 (monte-carlo permutation); neither detected nor equivalent within ±0.05337 [underpowered relative to the SESOI] |
| N2_s2_P3a | -0.001633, 0.915 | 0.01036, 0.05263, permutation | NO DETECTABLE EFFECT — effect +0.00418 [-0.04433, +0.05269]: the 90% interval lies within ±0.05263 (s_m, GATE 4's response to a change of 0.1 on the construct's scale, 95% CI [+0.05012, +0.05513] over the replicates; TOST) [underpowered relative to the SESOI] |
| N2_s3_P3a | -0.04243, 0.004 | -0.04987, 0.05435, permutation | INCONCLUSIVE — effect -0.04761 [-0.09545, +0.0002405], p=0.0529 (monte-carlo permutation); neither detected nor equivalent within ±0.05435 [underpowered relative to the SESOI] |
| P1a | -0.0299, 0.001 | -0.02655, 0.0008851, permutation | NOT SUPPORTED — metric invalid: 'library_scale' biases the metric (signal inflated): 0.003288 (95% lower bound 0.002723) against a tolerance of 0.0004426 (0.5 x SESOI; z=11.4) — the nuisance can create a difference with no biology; the groups' technical difference (the metric on the null, the replicates) +0.0006995, 90% interval [-0.006357, +0.007756], not shown within ±0.0004426 |
| P1b | 0.08081, 0.119 | 0.06194, 3.14, insufficient | UNIDENTIFIABLE — the metric gives no value (not measured) on 63 of the 100 replicates, which leaves 2 replicate(s) per group, fewer than 3: the comparison cannot be made on these data (the unmeasured are listed) |
| P2_cd4 | 0.06872, 0.001 | 0.05975, 0.1011, permutation | INCONCLUSIVE — effect +0.06692 [-0.01217, +0.146], p=0.0759 (monte-carlo permutation); neither detected nor equivalent within ±0.1011 [underpowered relative to the SESOI] |
| P2_mono | 0.5048, 0.001 | 0.4787, 0.08421, permutation | SUPPORTED (provisional until replicated) [underpowered relative to the SESOI] |
| P2_nk | 0.2093, 0.001 | 0.2147, 0.09292, permutation | SUPPORTED (provisional until replicated) [underpowered relative to the SESOI] |
| P3a | -0.6155, 0.001 | -0.6106, 0.05193, permutation | SUPPORTED (provisional until replicated) |
| P3b | 1.127, 0.001 | 1.133, 0.07821, permutation | SUPPORTED (provisional until replicated) |
