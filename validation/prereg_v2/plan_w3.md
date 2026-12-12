# W3: T3's checks — the plan, before any run (v2.md section 11; D10)

Written on 2026-12-12, on the owner's decision «Давай W3, план до прогона», before any code of W3 and before any
count is read. Two exploratory checks of natural causes (v2.md section 3.3, T3), each with its own run in Actions,
once: **A**, mosaic loss of chromosome Y (LOY) in the OneK1K cohort, called from DNA; **B**, the Tabula Muris Senis
(TMS) mice measured by both FACS and droplet. The outcome of each decides only whether T3 has that anchor (D10); no
rate of v2 rests on it. The code never imports the engine (it may import `truth.py` and `comparators.py`).
Deviations go into `validation/prereg_v2/JOURNAL.md`.

**What was read before this plan** (metadata only, no count; `JOURNAL.md` V1):
- CELLxGENE's public curation API: the TMS collection (0b9d8a04-bb9d-44da-aa27-705bb65b54eb, 42 datasets by tissue
  and assay) and the OneK1K collection (dde06e0f-ab3b-46be-96a2-a8082383c4a1: one dataset,
  3faad104-2ab8-4434-816d-474d8d2641db, 1,248,980 cells, 981 donors, 10x 3' v2, blood; donor ids such as
  `691_692`; sex and age per donor; 29 cell types). The TMS datasets' donor counts: the Smart-seq2 "All" dataset
  lists 21 donors, the 10x "All" dataset 23, the combined "All" 44 — **so no donor id string is listed under both
  assays as CELLxGENE writes them** (the ids seen in the pilot's logs read age_number_sex, e.g. `3_10_M`,
  `24_58_M`, `21_55_F`).
- The Census's releases: `stable` is 2025-11-08 (LTS), the release of every earlier run.
- GEO: GSE196829 (OneK1K's genotypes, Infinium Global Screening Array; 1,104 samples). Its series matrix maps each
  sample's id (`Sample ID: 1`, ... ; 19 ids with a suffix, e.g. `920_2`) to an individual id written as
  CELLxGENE's donor ids (`individual id: 1_1`, ...) and a gender. Its processed file,
  `GSE196829_onek1k_genotype_matrix.txt.gz` (13,024,071,170 bytes), is a GenomeStudio final report (GSGT 2.0.4;
  manifest `GSAMD-24v2-0_20024620_A1.bpm`; 759,993 SNPs × 1,104 samples) whose columns are SNP Name (`chr:position`),
  Sample Group, Sample Name, Sample ID, Sample Index, GC Score, Theta, R, B Allele Freq, **Log R Ratio**; its raw
  files are each sample's IDAT pair.
- The literature on the DNA call: Danielsson et al. 2020 (Eur J Hum Genet 28:349; PMC7028735): mLRR-Y, the median
  Log R Ratio of the probes in the male-specific region (MSY, chrY:2,781,480–56,887,902, hg19), and the share of
  cells without Y, LOY = 1 − 2^(2 mLRR-Y) (the superscript inferred from their fits y = 0.92 (2^x)^1.77 and
  y = 0.97 (2^x)^1.88 against WGS and ddPCR, rounded to 2; a high level of LOY at ≥ 30% of the cells).

## A. Loss of Y in OneK1K, called from DNA

**The premise to check** (`v2_requirements.md` section 3): in a man with LOY in a share f of his cells, the Y genes
are absent from the same cells, so two Y genes' coupling rises with f. On the construct's scale this is exact: a
share f of cells with no Y adds L = −log(1 − f) to both genes' variances of log expected expression and to their
covariance (the moments of `truth.py`), as a shared factor does; the correlation rises from ρ₀ to
(C₀ + L) / sqrt((σ²_a + L)(σ²_b + L)). The DNA call is independent of the expression data: no circularity.

**The pair, fixed now:** RPS4Y1 and DDX3Y (the most broadly detected Y genes in blood). **The calling genes** for the
expression call reported beside the DNA's (and used only where the DNA call fails, its circularity stated):
EIF1AY, KDM5D, UTY, USP9Y, ZFY, TXLNGY, NLGN4Y — never the pair's.

**The run** (label `v2-w3-loy`, one attempt; `results/v2-w3-loy`):
1. **GEO:** the series matrix of GSE196829 (sample id, individual id, gender); the final report streamed from GEO
   over HTTPS and filtered as it arrives (never stored whole): the rows of SNPs named `Y:*` and `21:*` kept (SNP
   Name, Sample ID, R, Log R Ratio, GC Score).
2. **The DNA call** (`w3_loy.py dna`):
   - each sample's centre: the median Log R Ratio of its chromosome 21 SNPs; its noise: their SD;
   - the MSY probes: `Y:position` with position in [2,781,480, 56,887,902], kept where the probe's median R over
     the women (GEO's gender) is below 0.2 × its median R over the men (Y-specific, which drops X-homologous
     probes);
   - mLRR-Y = the median over the kept probes of the Log R Ratio, less the sample's centre; f_DNA = 1 −
     2^(2 mLRR-Y), clipped to [0, 1] (Danielsson et al. 2020);
   - the sex check: a sample is male by DNA at mLRR-Y > −1; GEO's gender against it;
   - the duplicates: the 19 individuals genotyped twice give the call's reproducibility (the SD of their
     differences over √2); the first sample (the id without suffix) is used.
3. **The Census** (release 2025-11-08, v1's selection environment): the OneK1K dataset's cells of the men matched
   to a genotype sample (individual id = donor_id), with donor_id, sex, cell_type and `raw_sum` (the cell's
   total), and the counts of the pair and the calling genes.
4. **The analysis** (`w3_loy.py analyse`), in each of three cell types fixed now: natural killer cells
   (`natural killer cell`), classical monocytes (`CD14-positive monocyte`) — where LOY is most frequent in the
   literature — and naive CD4 T cells (`naive thymus-derived CD4-positive, alpha-beta T cell`), each man's cells of
   the type where he has at least 50:
   - the groups: LOY men at f_DNA ≥ 0.10, men without LOY at f_DNA ≤ 0.02 (between: the dose-response only);
   - each group's detection of each pair gene over its pooled cells of the type;
   - each man's construct: the moments within his cells (`truth.py`: `biological_log_variance`,
     `log_covariance`), ρ = C / sqrt(σ²_a σ²_b) (none where a variance is 0), and its covariance C; beside them,
     reported only, `mi_3bin` and `norm_pearson` (`comparators.py`);
   - the dose-response: Spearman's correlation over the men between f_DNA and ρ, one-sided permutation p (10,000
     relabelings, seed 0); the groups: the LOY men's mean ρ less the others', one-sided permutation p (10,000);
   - the expression call, reported: each man's share of cells with a total ≥ 2,000 and no count of any calling
     gene, its Spearman correlation with f_DNA.

**The pass, fixed now:**
- (i) **the DNA call is usable:** at least 95% of the Census's men matched to a genotype sample; the sex check
  concordant in at least 99% of the matched samples; the duplicates' SD of mLRR-Y at most 0.05;
- (ii) **in a cell type, the design:** at least 10 LOY men and 10 men without LOY with 50 cells of it; both pair
  genes detected in at least 10% of each group's cells of it (the domain's rule);
- (iii) **in that type, the premise:** the dose-response p < 0.05 with a positive correlation, and the groups' p <
  0.05 with the LOY men's ρ higher.

LOY is a T3 anchor of v2 in each type where (i)–(iii) hold (registered in W5 with the pair, the groups and the
type). Where (i) fails the DNA path stops: the anchor is considered only with the expression call, labelled
circular (the groups defined by the same cells' Y genes), and goes to the owner. Where (ii) or (iii) fails in a
type, that type is no anchor. Three types are tested, each its own anchor decision; the outcome is reported per
type, with every number.

## B. The Tabula Muris Senis mice measured by FACS and by droplet

**The premise to check** (`v2_requirements.md` section 3, "Two methods on the same animals"): that mice and tissues
are shared between the two methods, so that the deeper method can be the truth for the shallower one's metric,
within one age or within the later time points (the 3-month FACS mice are by every sign the original Tabula
Muris's).

**The run** (label `v2-w3-tms`, one attempt; `results/v2-w3-tms`), metadata only (`w3_tms.py`):
1. The Census (release 2025-11-08): the TMS collection's datasets (`census_info`), their cells' obs with
   `is_primary_data` true (the "All" datasets repeat the tissues'): dataset_id, assay, donor_id,
   development_stage, sex, tissue, cell_type.
2. Each donor id parsed as age_number_sex (`3_10_M`) or age-sex-number (`3-M-10`), with `_` or `-`; an id naming
   several animals (`/` or `,`) split and flagged; an unparsable id listed. Each parsed age and sex checked against
   development_stage and sex, the mismatches listed.
3. **Shared mice:** the same (age, number, sex) under Smart-seq2 (FACS) and under 10x 3' v2 (droplet); for each, the
   tissues of both methods and, per (tissue, cell type), the cells under each.
4. **The pass, fixed now:** within one age, or within the later time points (18 to 30 months), at least 3 shared
   mice each with at least one (tissue, cell type) of at least 50 cells under each method. Then TMS gives T3
   anchors (registered in W5); otherwise the two-method anchor is not available, recorded with the tallies.

Given the metadata read before this plan, B passes only if the same animals are written differently under the two
assays (which step 2 would reveal); expected otherwise: no shared mouse.

## How it runs

- `validation/prereg_v2/w3_loy.py` and `w3_tms.py` (numpy, pandas; `truth.py`, `comparators.py`; never the
  engine), `test_v2_w3.py` on fabricated inputs (a final report with planted mLRR-Y, the matching, the sex check,
  the groups; cells with a planted share without Y, whose construct must rise as L predicts; TMS ids in both
  formats, composite ids, shared and unshared mice).
- `.github/workflows/v2-w3.yml`: on every push to the pull request, the dry run (the tests; the whole path on
  fabricated inputs); a run by the label `v2-w3-loy` or `v2-w3-tms`, once (its results branch must not exist), in
  v1's selection environment (`validation/prereg/requirements-select.txt`: cellxgene-census 1.18.0), GEO read with a
  generic User-Agent; the results with SHA256SUMS on `results/v2-w3-loy` and `results/v2-w3-tms`. A second attempt
  only after a technical failure, recorded in the journal before its run.
- The report: `validation/prereg_v2/w3/` (the outcome of each check, its numbers and logs, from the results
  branches by script), then `v2.md` (section 3.3's T3 and section 11) and the owner.
