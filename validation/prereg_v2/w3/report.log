# W3: T3's checks — the report (`plan_w3.md`)

Every number below is read by `w3_report.py` from the runs' results branches, each file checked against its SHA256SUMS. Exploratory: the outcome decides only whether T3 has the anchor (D10).

Results: results/v2-w3-loy-2 at b5fd2d0 (workflow run 48991428705, the second attempt: JOURNAL.md V3), results/v2-w3-tms at 264a3f8 (workflow run 48988759117).

## A. Loss of Y in OneK1K, called from DNA

- The final report: 13,024,071,170 bytes read (0 resumption(s)), 839,032,272 data lines (the header's 839,032,272), 633,696 rows of Y and chromosome 21 kept; its SHA256 9625be5a279b727318d8e836bb4ab376d7cd3c5bf65a6f6da28ccca74160f8e3.
- The DNA call: 1104 samples (1085 primary); MSY probes 520, kept as Y-specific 279.
- (i) the call usable: matched 416 of 416 Census men (1.000, at least 0.95); sex concordance 1.0000 over 981 (at least 0.99; with the Census's sex 1.0000); the duplicated men's SD of mLRR-Y 0.0325 over 5 (at most 0.05): **passes**.
- The expression call (circular, reported): Spearman with f_DNA 0.171 over 416 men.

| Cell type | men (50 cells) | LOY | none | detection LOY (RPS4Y1, DDX3Y) | detection none | dose-response ρ (p) | LOY − none ρ (p) | design | premise | anchor |
|---|---|---|---|---|---|---|---|---|---|---|
| natural killer cell | 397 | 65 | 257 | 0.583, 0.097 | 0.678, 0.112 | 0.047 (0.2609) | 0.4514 (0.1935) | fails | fails | **no** |
| CD14-positive monocyte | 116 | 26 | 74 | 0.439, 0.140 | 0.703, 0.249 | 0.242 (0.0154) | 0.9033 (0.0192) | passes | passes | **yes** |
| naive thymus-derived CD4-positive, alpha-beta T cell | 396 | 63 | 259 | 0.835, 0.099 | 0.873, 0.104 | 0.044 (0.2759) | 1.3098 (0.0613) | fails | fails | **no** |

**Anchors:** CD14-positive monocyte.

## B. The Tabula Muris Senis mice measured by FACS and by droplet

- The Census 2025-11-08: 42 datasets of the collection, 356,213 primary cells (metadata only).
- Mice: FACS 19 (ages [3, 18, 21, 24]), droplet 20 (ages [1, 3, 18, 21, 24, 30]); shared 11, with a (tissue, cell type) of 50 cells under each method 11.
- Ids not parsed 3; ids naming several animals 2; parsed age or sex disagreeing with the stage or the sex 0.
- Groups (shared, qualifying mice): 3 months 4; 18 months 1; 21 months 2; 24 months 4; 18 to 30 months 7
- **The pass (3 shared mice within one age or within 18 to 30 months): passes** (18 to 30 months, 24 months, 3 months).

