# Validation v2: the journal of its steps and deviations

Every step's plan is committed before its run; every deviation from a plan, and every technical failure, is
recorded here before anything is done about it (the owner's rule, 2026-11-10, carried over to v2).

## V1 — 2026-12-12: W3's plan; what was read before it

The owner (2026-12-12): «Давай W3, план до прогона». `plan_w3.md` was written before any code of W3 and before any
count was read. Before it, to name the data: CELLxGENE's public curation API (the TMS and OneK1K collections:
their datasets, assays, tissues, sizes and donor counts; OneK1K's donor id format), the Census's release list,
GEO's records of GSE196829 (its series matrix, one sample's record, its file list and the first 300 kB of its final
report, for the columns), and Danielsson et al. 2020 (the DNA call's formula). One of these bears on check B's
outcome and is stated in the plan: the TMS datasets' donor counts (21 under Smart-seq2, 23 under 10x, 44 together)
leave no donor id string listed under both assays as CELLxGENE writes them.

## V2 — 2026-12-12: W3's code, before its runs; four precisions of the plan

`w3_loy.py`, `w3_tms.py`, `test_v2_w3.py` and `.github/workflows/v2-w3.yml`, written after `plan_w3.md` (d2cd19e) and
before either run. Four precisions while coding, none a change of a rule:
1. The duplicates' SD of mLRR-Y (pass (i)) is taken over the duplicated **men**, with at least three pairs: a woman's
   mLRR-Y sits near −3 and measures no loss of Y.
2. The filter keeps the whole lines of the rows of Y and chromosome 21; the DNA call reads their five named columns.
3. The Census step reads every male cell of the OneK1K dataset; the analysis keeps the men matched to a genotype
   sample (and the sex check reads every matched donor's sex from the Census's donors).
4. The integrity of the stream: the data lines must be the header's SNPs × samples, the bytes read the
   Content-Length; otherwise the step fails (a technical failure).

## V3 — 2026-12-12: the runs; check A's first attempt computed no DNA call (a defect of the code); its second attempt

**Check B** (label `v2-w3-tms`, workflow run 48988759117 at 1fcec4d; `results/v2-w3-tms` at 264a3f8): complete; its
outcome is the report's (`w3/`).

**Check A's first attempt** (label `v2-w3-loy`, workflow run 48988761997 at 1fcec4d; `results/v2-w3-loy` at d9afdb9)
ran to its end — the final report streamed whole (13,024,071,170 bytes, no resumption, 839,032,272 data lines as its
header states, 633,696 rows of Y and chromosome 21 kept) — but **computed no DNA call**, through three defects of
`w3_loy.py`:
1. the final report names its Y SNPs `chr:position-ref-alt` (`Y:13221656-T-C`), which the parser read as having no
   position: no probe fell in the MSY window, every mLRR-Y was missing, so no man could be matched (0 of 416) and
   pass (i) "failed" on the code, not on the data;
2. GEO lists the 19 second genotypings (`155_2`, ...) without an individual id or gender, their characteristics in
   other rows (tissue, disease state), so their individual was read as "Blood";
3. the Census's donors table listed every category of the Census's donor_id (11,633 rows), not only OneK1K's (the
   analysis's 416 men were right).
A technical failure: no mLRR-Y was computed, so no outcome was seen. What was seen of the data in finding the
defects: the kept rows' SNP names and their counts (Y: 607,200 rows, 550 SNPs; chromosome 21: 26,496 rows, **24
SNPs** — the only ones the report names by position, so the centre rests on them, as planned), and the duplicates'
characteristics in the series matrix. `results/v2-w3-loy` stays as the first attempt's record, not used.

**The fixes, before the second attempt** (tested on fabricated inputs that mirror both forms): positions read from
`chr:position` and `chr:position-ref-alt`; each sample's characteristics read by key; a second genotyping `X_k`
without an individual id taken as sample X's individual and counted as a duplicate only where the two samples'
genotype calls (B Allele Freq below 0.2, above 0.8, else between) agree on at least 95% of at least 20 common SNPs —
a precision of the plan's "19 individuals genotyped twice", which assumed GEO named them; the donors table limited
to the dataset's donors. The workflow runs a second attempt by the label `v2-w3-loy-<n>` to `results/v2-w3-loy-<n>`.
**The second attempt:** the label `v2-w3-loy-2`, after the fix's dry run; nothing else of the plan changes.
