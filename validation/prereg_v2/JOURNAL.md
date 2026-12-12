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
