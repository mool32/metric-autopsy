# Level B: the journal of decisions and deviations (after amendment 1)

Every decision of the owner on level B after the amendment of 2026-11-10 (`../plans/level_b_protocol.md`,
section 12), and every deviation from a plan committed before its run, in order. A deviation is recorded
when it is found, with what changed, why and what it touches; nothing is re-run to remove one.

## J1 — 2026-11-10: the owner's decisions on the sheet, and the way on

The owner, on `decision_sheet.md`: «A: R00014, R00173, R00394 — запроси Europe PMC ещё раз; по шести
остальным одна попытка открытого текста у издателя, иначе исключить. B: принимаю исключения. C: проверь
сейчас, доступны ли счётчики; нет — исключить. D: R00222 и R01395 исключить, R00599 и R01382 читают оба
прохода. Дальше иди без остановок: наборы (два прохода), независимые вердикты, структура данных, контроли.
Остановка одна — список с контролями на моё утверждение. Каждый шаг с планом до прогона, отклонения в
журнал. Дай оценку срока до первого прогона на 5a89f98.»

What follows from it:
- **A** (9 records without a full text): Europe PMC is asked again for R00014, R00173 and R00394 (each
  answered HTTP 500 to six attempts on 2026-10-19); R00438, R00582, R01062, R01338, R02068 and R02134 get
  one attempt at an open full text at their publishers. A record with a full text is read by both passes;
  one without is excluded.
- **B** (8 records read at the full text by one pass, which excluded each): excluded, as that pass decided.
- **C** (R03285, R03433, unclear in both passes on rule 3 alone): their repositories are checked once for
  public counts; a record with them is kept (both passes found the other rules held), one without is
  excluded.
- **D**: R00222 and R01395 excluded; R00599 and R01382 read at the full text by both passes.
- **The way on, without stops** (`PLAN.md`): the sets' two passes (and the preprints', amendment 1), the
  independent verdicts, the data's structure and origin, the controls; the one stop is the list with the
  controls, for the owner's approval. Every step has its plan committed before its run.
- The owner did not comment on section 12's text; the work proceeds under it as written.
- The sessions of the passes run one at a time (the owner, 2026-11-10: «Параллельных агентов не нужно»).

## J2 — 2026-11-10: rule 3's two wordings (found while writing `plan_s1.md`)

The protocol's rule 3 (section 5) reads "the data are public as counts (UMI or full-length; raw or the
authors' count matrices)"; `screening_fulltext.md`'s rule 3, which the passes of 2026-10-19 applied, reads
"raw reads or the authors' count matrices". Nothing is re-screened for it. S5 reads count matrices only (it
has no alignment of reads); a kept claim whose data are raw reads alone is listed so for the owner, and C's
check (`plan_s1.md`) records which of the two a repository holds.

## J3 — 2026-11-10: the preprints' run, and the full texts read by both passes (a deviation)

**The run** (S1, `plan_s1.md` section 2): workflow run 42852477112 on fc6ee3b, one attempt; `results/level-b-
preprints` at f616d1a, every file as its SHA256SUMS. Europe PMC gave 761 preprints for the query (one page),
all without a language. Merged with the corrected list here (`merge_preprints.py`;
`amendment1/preprints/preprints_merge.log`): 299 already in the list, 7 the same paper as an earlier preprint,
**455 new (R03507 to R03961)**; they are S2's, with the 210 sets' records (`plan_s2.md`).

**A deviation, fixed before S2's passes** (`plan_s2.md`, section 5): every record either pass keeps or marks
unclear at titles and abstracts is read at its full text by **both** passes. The protocol's section 5 has each
pass read the full texts of the records it kept and sends a record the passes decide differently to the owner;
under it, the first screening left 8 records read by one pass only and 4 read by none (the sheet's groups B and
D). The owner wants one stop, the list (J1), and decided D's two records this way («R00599 и R01382 читают оба
прохода»); a difference at titles and abstracts is settled by both passes reading the full text, and what stays
undecided after it goes to the owner with the list. It reads more full texts, never fewer.

## J4 — 2026-11-10: the positive control's files looked at before its loader was written

After `plan_s6.md` was committed (e857481) and before any selection, GSE96583's listing on GEO (the series' and
its two batch-2 samples' file names and sizes), the authors' table of cells for batch 2, its genes and the two
barcode lists were read here (in the scratchpad, as untrusted files) to write the loader, nothing else of the
data: the table has 29,065 cells (control 14,619, stimulated 14,446) with the columns `ind`, `stim`, `cluster`,
`cell`, `multiplets`; a stimulated cell whose barcode is also a control cell's carries "1" appended (313
cells), which maps every barcode of the two lists to the table. The counts were not fetched, and nothing in the
plan changed after it. The run fetches every file again in Actions, with its SHA256.

## J5 — 2026-11-10: the controls' script against its plan, before its run

`controls.py` implements `plan_s6.md` (e857481) with these precisions and one restriction, each fixed before
the run:
- **Primary tissue only** (`tissue_type == 'tissue'`, as the real pilot's case 3): an organoid or a culture
  of one "donor" measured in two conditions may be two differentiations or two passages, a difference of
  biology, which a negative control must not hold. The plan did not say it.
- **"tabula muris"** in a collection's name excludes Tabula Muris (2018) with Tabula Muris Senis: the 3-month
  mice of TMS are Tabula Muris's (`real_pilot_6_summary.md`), development data.
- **The directions' coin** is keyed by the seed 20261111 and the control's number, so that the three
  controls do not share one sequence; **the donors' sample** (only where more than 200 qualify) and the
  cells' sample use one generator with the seed 20261110, donors first (the plan said "the public seed, as
  v1" for the donors).
- **A donor's unit** in a condition is its cells of their commonest disease, sex and stage taken together
  (a donor's cells of another stage are another time point); the candidate's donors are those whose two
  units have at least 200 such cells and the same three values.
- **Reported, not rules:** each negative control's units' sex by the X-inactivation and Y genes (as Kang's),
  and the donors whose call differs between the two conditions.
- **Kang:** a lane's barcodes must all be in the authors' table and labelled with the lane's condition, and
  every name unique, else the structure check fails; the detection and the induction of the genes are
  measured on the kept cells (at most 400 per donor and condition), as the engine will see them.

## J6 — 2026-11-10: the four kept papers' deposits looked at, for S5's loaders (after `plan_s5.md`)

After `plan_s5.md` was committed (99be881) and before any of their counts was read, the GEO listings of the
four papers kept on 2026-10-19 were read here to plan S5's loaders (file names and sizes), and the barcode list of
GSE178265 (names only): GSE134809 (R00189) — per sample 10x MatrixMarket files, 31 samples, a 607 MB archive;
GSE189955 (R01225) — a count matrix and a table of cells as CSV (Smart-seq); GSE266919 (R01962) — Seurat objects per cell
type (`Myeloid.rds.gz`, 244 MB), so R in Actions (`plan_s5.md`); GSE178265 (R02693) — one 4.7 GB MatrixMarket
file of 434,340 nuclei from 97 libraries whose names carry the donors' numbers, read in a stream. Nothing about a
claim's metric was read. GSE189955's table of cells (`RNA_meta_data.csv`, 5,329 cells) was read too: 22 patients
(`orig.ident`), the sites (`location`: PT 3,148 cells, FT 741, and seven others) and the authors' cell types;
whether a patient gives cells to both of the claim's groups is S5's check (`donors_check`), made in its run.
To write that dataset's line of S5, its sites were then tabulated against the authors' cell types and patients
(metadata only): the primary tumours' epithelial cells are 1,940 (16 patients) and the fallopian tubes'
secretory and epithelial cells 520 (6 other patients), the paper's two numbers; S5's run makes the checks.
GSE134809's series matrix was read too (the samples' titles and characteristics: tissue, "status: Involved" or
"Uninvolved", "10x chemistry: V1" or "V2", a patient id for the later samples only).
GSE178265's series matrices (per platform) were read too: per library its title (with the donor's number),
the tissue (substantia nigra pars compacta or caudate nucleus), sex, age, post-mortem interval and disease
("Ctrl" or "Disease").

## J7 — 2026-11-10: the second fetch, judged by `plan_s1.md`'s rules

**The run:** workflow run 42852476682 on fc6ee3b, one attempt; `results/level-b-fetch2` at 660d486. Every file
matches SHA256SUMS (`raw/fetch2/R03285-supplementary.zip.gz`, 48,457,509 bytes, is on the branch in two parts
of the publish step's split, joined before the check). The texts below are `screening.py publisher-text`'s.

**A — no full text for any of the nine; all nine excluded (J1):**
- R00014 (PMC8392141), R00173 (PMC7322959), R00394 (PMC8728743): Europe PMC answered HTTP 500 to all six
  attempts again, as on 2026-10-19. (NCBI's own services hold PMC articles too; the owner's decision named
  Europe PMC, so none was asked.)
- R00438 (OUP) HTTP 403, R01062 (Wiley) HTTP 403, R01338 (Wiley's literatum) HTTP 403: each a 5.7 kB page
  whose text is "Just a moment..." (a bot challenge). R00582 (Nature) and R02134 (Springer) HTTP 200: a 3.0 kB
  page, "Client Challenge … A required part of this site couldn't load". R02068 (Elsevier) HTTP 200: a 2.7 kB
  page, "Redirecting". None names a `citation_pdf_url`; none holds the paper's body.

**C — no public counts for either; both excluded (J1):**
- R03285: NCBI's links from PMID 42675628 to GEO: none. NGDC's page of PRJCA044651: "The data you are
  retrieving is not released in BioProject: PRJCA044651". Europe PMC's supplementary files (28): tables of
  83,900 cells' metadata (`s006.xlsx`: barcode, sample, group, counts per cell), of differential genes and
  gene lists, a clinical table, figures and PDFs — no count matrix.
- R03433: NCBI's links from PMID 42865737 to GEO: none. Europe PMC's supplementary files (10): `Table_1.xlsx`
  (cell types' proportions, differential genes, mitochondrial pathways, gene pairs' correlations per cluster)
  and figures — no count matrix.

With B (8 excluded) and D (R00222 and R01395 excluded; R00599 and R01382 to both passes in S3), the sheet's 23
records are decided: 2 go on to S3, 21 are excluded.

## J8 — 2026-11-10: the controls' selection (S6), and two points for the owner with the list

**The run:** workflow run 42866887133 on c7a9ab6, one attempt; `results/level-b-controls` at 9e20beb, every file as
its SHA256SUMS; the extractions in the run's artifact `level-b-controls-data` (90 days), their SHA256 and joinids
on the branch. The Census's `stable` release was 2025-11-08 (v1's). Counted: 93,203,254 human and 18,384,205 mouse
primary cells of tissues.

**Negative controls:** 26 qualifying candidates, 14 of them SEA-AD's (excluded); 6 other collections, the first 3
tried and chosen (each with raw counts and v1's pool of 8 pairs per level, 26 claims: 24 pairs and 2 sets; no
donor's sex call differs between its two conditions):
- **N1** — "A spatially resolved single cell genomic atlas of the adult human breast": breast fibroblasts, 10x 3'
  v3 cells against nuclei, 8 donors, 6,400 cells extracted.
- **N2** — "Early human lung immune cell development and its role in epithelial cell fate": lung, the cell type
  the Census labels **"unknown"**, 10x 3' v2 against 10x 5', 7 donors, 5,600 cells.
- **N3** — "Mapping the developing human immune system across organs": liver macrophages, 10x 3' v2 against 10x
  5' v1, 7 donors, 5,600 cells.

**The positive control (Kang et al. 2018):** its structure passes (29,065 cells, 24,679 singlets; counts integers;
the 8 donors in both conditions with CD14+ monocytes; no label problem; no sex call in conflict, every donor
female or unclear). All twelve genes are induced in all 8 donors, but **only 3 are detected in at least 10% of the
control monocytes** (ISG15 26%, IFI6 23%, ISG20 23%; OAS1 9.8%, MX1 6.9%, the others 2% to 5%): the engine's
domain rule leaves **one pair (ISG20–IFI6)** and no set (fewer than 4 genes).

**For the owner with the list (not decided here):** (1) N2's cell type is the Census's "unknown", unannotated cells
whose make-up may differ between the two chemistries (a difference of composition, not of technique); the rule
chose it, and the ranked table holds the next qualifying collections (rank 4: "Molecular Signatures of Resilience
to Alzheimer's Disease…", glutamatergic neurons, 10x 3' v3 nuclei against Drop-seq, 6 donors). (2) The positive
control gives one claim: with one positive dataset and one claim, l and r₁ rest on one pair; more positive
controls, or another cell type of Kang's with more basal expression of these genes, are the owner's to decide
(`plan_s6.md`, section 2).

## J9 — 2026-11-10: S2 done; S3's records

S2 ran as `plan_s2.md` says (`amendment1/ta/README.md`): 8 sessions, one at a time, all independent by their
transcripts; Cohen's kappa 0.861 over the 665 records; kept by both 68; 23 decided differently or unclear in
either; **91 records to the full texts** (`amendment1/ta/fulltext.txt`). No deviation.

S3's records (`plan_s3.md`, section 1): (a) the 91; (b) the ten F2 records; (c) R00599 and R01382; (d) none of A's
(J7). The fetch's list (`amendment1/fulltext_list.tsv`, `screening.py fulltext-list` with the new preprints) holds
(a); (b) and (c) are read from the first fetch's texts (`results/level-b-fulltext` at e373c68), where they are.

## J10 — 2026-11-10: S5's first batch, its specs before the run

`data_specs/R01225.json` and `R02693.json`, and `run1.txt`, written before the run (`plan_s5.md`, section 4). To
write them, besides what J6 records, the names of GSE189955's cells were tabulated against the sites (their
protocol after the sort gate: the fallopian tubes' 520 cells mostly `Split_FACS`, the tumours' 1,940 mostly
`Split_mouth` or `Smart_mouth`), which is why the spec takes that protocol as the cells' source; and GSE178265's
97 library names (each with its donor's number) and its series' columns (`disease`, `sex`, `facs classification`,
`10x version`, `status`). No count was read.
- (J10, continued.) R01962's deposit (GSE266919) is described first (`plan_s5.md`, section 4): `rdescribe1.txt`
  names its myeloid cells' Seurat object, `r_export.R describe` writes its slots and its cells' metadata, by the
  label `level-b-rdescribe-1` (`level-b-data.yml`); its spec is written from that description.

## J11 — 2026-11-10: S3's fetch failed technically; its rule of an outage changed; a second run

**The first run** (workflow run 42878734705 on afd99bf, the label `level-b-fulltext2`) stopped before publishing
anything: Europe PMC gave 45 of the 91 full texts, and answered HTTP 500 to all six attempts at 35 records (most of
them preprints, by their PPR ids: R00242, R00272, R00289, R00740, R01963, R02036, R03132, R03468, R03474, R03475,
R03510, R03515, R03520, R03557, R03569, R03573, R03583, R03593, R03627, R03633, R03635, R03642, R03644, R03733,
R03739, R03742, R03760, R03794, R03857, R03866, R03874, R03915, R03916, R03952, R03953). The first fetch's rule
(fb76f44) stops the run when more than a quarter of the records answer with server errors, taking that for an
outage; here 45 full texts came, so it was not one: Europe PMC answers HTTP 500 to some full texts it does not hold,
as it did to R00014, R00173 and R00394 (J7).

**The fix** (`search.py`, `outage`): the run stops for an outage only where more than a quarter of the records
answer with server errors **and** fewer than a quarter get a full text. A record refused on every attempt is
recorded as without a full text and goes on to the one attempt at its publisher, as before. The job's time limits
are longer (the first run took 75 of its 80 minutes, most of them in the six attempts at the 35). Nothing else
changes: the same list, the same requests.

**The second run**, by the label `level-b-fulltext2` removed and added again (a new run, its first attempt), on the
commit that carries the fix; its results are S3's.

## J12 — 2026-11-10: S5's first batch, and R01962's object described again

**The batch** (workflow run 42878735292 on afd99bf, the label `level-b-data-1`; `results/level-b-data-1` at
8b3a7c8, every file as its SHA256SUMS): both datasets read and checked.
- **R01225** (GSE189955): counts non-negative integers; nested, 16 patients' tumour cells (1,940) against 5
  patients' fallopian-tube cells (520), rule 4 passes; every patient female or unclear by the X and Y genes (no
  conflict); the claims' genes present; **the source partly**: the tumours' cells mostly by the protocol
  `Split_mouth` (77%) or `Smart_mouth` (17%), the tubes' mostly `Split_FACS` (83%), only `Split_mouth` shared.
- **R02693** (GSE178265): counts non-negative integers (5.1 GB read in a stream); nested, 10 donors with disease
  against 9 controls (393,873 nuclei of the substantia nigra), rule 4 passes; every donor's sex by the X and Y
  genes the one its library gives; the claims' genes present; **the source partly**: the nuclei's sort (the
  deposit's `facs classification`) Negative 66% and Positive 34% in the disease, Negative 55%, Positive 42% and
  NeuN 3% in the controls.

**R01962's description failed technically** (workflow run 42878734814, the label `level-b-rdescribe-1`;
`results/level-b-rdescribe-1` at 834edbb holds its log): the object is a SingleCellExperiment, whose package was not
installed, so R could not read it. Fixed: `r-bioc-singlecellexperiment` from Ubuntu's archive; the job now says
when a description fails. Described again by the label `level-b-rdescribe-2` (`rdescribe2.txt`, the same object).

## J13 — 2026-11-10: S3's reading begins with the texts on hand (an order, not a rule)

While S3's fetch runs again (J11), both passes begin with the 12 records whose full texts the first fetch holds
(`results/level-b-fulltext` at e373c68, as text by `screening.py fulltext-text`): the ten F2 records and D's two
(`amendment1/ft_group1.txt`), in 2 batches (`amendment1/ft/batches/batch_01.list`, `batch_02.list`, 8 and 4
records; the texts' SHA256 in `texts_group1.sha256`). R00220, one of the ten, is also among S2's 91; it is read
here, with the first fetch's text, and not again. The batches of S2's other records follow, numbered from 03, when
their texts come. `plan_s3.md` has one list in the order of the records' numbers; here the order is in two groups.
Nothing else changes: the same instructions, task text, batch size, the same batches for both passes, one session
at a time, each pass's files out of the working tree while the other pass reads.

## J14 — 2026-11-10: S3's first group read by both passes; one precision of the independence check

**The four sessions** of J13's two batches ran one at a time (pass 1's two, then pass 2's two, pass 1's files out of
the working tree meanwhile and back unchanged by `sha256sum -c`); each file passed `screening.py check-fulltext`.
The decisions stay out of the repository until S3's last pass ends (`.git/info/exclude`), each pass's files out of
the working tree while the other pass reads, as in S2.

**The precision** (`independence.py --calls-only`, tested in `test_independence.py`): `plan_s3.md` forbids naming
the plans; the two instructions every session reads cite the protocol (`screening.md` line 4,
`screening_fulltext.md` line 3), so every transcript holds `level_b_protocol` twice. Counted over the whole
transcript, as the other forbidden paths are, it flagged all four sessions; a session now fails on the protocol
only where its own tool calls (the inputs of its requests) name it. Every other path is counted as before. On the
four sessions: the protocol named twice in each transcript and 0 times in its own calls; every other count 0; no
text named outside its own list; all four independent (the log goes into `amendment1/ft/independence.log` with
S3's other sessions).

## J15 — 2026-11-10: where R00189's pairs are published (for S5's spec; metadata only)

`plan_s5.md` (section 4) left R00189's spec waiting for where the pairing of GSE134809's ileal samples is published.
It was looked for here, before the spec, in the deposit's paper, Martin et al. 2019 (Cell 178:1493, PMID 31474370).
Europe PMC holds it as not open access (its full text answered HTTP 500, its supplementary files "not open
access"); PMC's page of the author manuscript was read once (it names Tables S1 and S2, and holds the methods);
PMC's download of the supplementary files asks the browser for a proof of work, which was not attempted; the
publisher's two files were fetched once each (`https://ars.els-cdn.com/content/image/1-s2.0-S0092867419308967-mmc1.pdf`,
SHA256 b20e5171ba5e36dbe08e680e84cd7c2b4bd4c48e460b08825d3b471204136792, and `…-mmc2.xlsx`, SHA256
030e5057afa1ebdfb821a197607ad3e462d598e626ec9483fa9f4f7d0c32dec5).
- **Table S1** gives the 14 patients' characteristics as a whole (no sample).
- **Table S2, sheet 1** gives each sample's number (`Sample_ID`, the number that ends its GEO title), tissue,
  status, patient (`Patient.ID`) and chemistry: 10 of the 11 pairs of ileal samples with their patient (pat. 5, 6, 7,
  8, 10, 11, 12, 14, 15, 16), and 9 PBMC samples. Samples 189 and 190 (GSM3972023, GSM3972024) are in no row; they
  appear in sheet 2 (each cluster's cells per sample) without a patient.
- Read: sheet 1; every sheet's name and first row; every sheet's first three columns, for 189 and 190; and the
  methods' text on how cells were called (barcodes with at least 800 counts from Cell Ranger's raw matrices, then
  mitochondrial, epithelial and hemoglobin filters). Nothing of the counts was read.

The spec (`data_specs/R00189.json`, batch 2 of `plan_s5.md`) follows: samples 189 and 190 are not paired by their
numbers (an inference, not the authors' statement); their cells are listed, not checked. `data_run.py`'s reader of
an Excel sheet (standard library; the run's environment has no Excel reader) gives sheet 1 cell for cell as
openpyxl does here. The spec was tried here on the real series matrix and Table S2 with fabricated matrices (no
count of the deposit): the 10 pairs found, samples 189 and 190 listed, both chemistries in both groups.

## J16 — 2026-11-10: R01962's object described again, in part; its spec (batch 2)

**The description** (workflow run 42897274410 on 26c55b5, the label `level-b-rdescribe-2`; `results/level-b-rdescribe-2`
at eccf6d8, every file as its SHA256SUMS): R read the object (`GSE266919_Myeloid.rds.gz`, 255,365,848 bytes, SHA256
54b63e7a…7d54) and wrote its cells' metadata whole (`meta_summary.tsv`: 56,180 cells; Barcode, Sample (78), Patient
(44), Group (Pre-treatment 32,995, Post-treatment 23,185), Tissue (breast, chest_wall, liver, lymph_node, lung),
Treatment (4), Efficacy (PR, SD, PD), Response (R, NR), n_genes, n_counts, Subset (20), SubCluster (5),
MajorCluster (Myeloid)), then stopped on its counts: the assay is a dense matrix, and `r_export.R` read a sparse
one's values (`m@x`), so `describe.json` (class, slots, assays, dimensions) was not written. **Not run again:** the
spec needs the metadata, which the description wrote; the dimensions and the counts' check come with the data run.
**Fixed** in `r_export.R`: a dense matrix is described by its first 1,000 cells (said so) and exported sparse 5,000
cells at a time; the export also writes a SingleCellExperiment's rowData and names its genes' first three in its
log. The data job now exports an R object before `data_run.py` reads it.

**The spec** (`data_specs/R01962.json`, batch 2 with R00189): the cells are the paper's own filter, read here in its
text (the TNBC data set's paragraph): breast biopsies, nab-paclitaxel with or without atezolizumab, responders,
patients with at least 30 myeloid cells before and after — 8 patients and 5,018 cells (2,215 before, 2,803 after)
in the paper. The deposit's columns give each (Tissue, Treatment, Response, Group, Patient); the minimum of cells is
`data_run.py`'s `min_cells_each_group`. No source is named: the deposit names no batch, platform or chemistry
beyond its samples.

**Tried here before the run:** R 4.3.3 with SingleCellExperiment 1.24.0 and Matrix 1.6.5, from Ubuntu's archive (the
job's versions), installed in this environment; on a fabricated object with a dense matrix of 11,420 cells, the
export in three blocks gives the dense values exactly, and `data_run.py` reads it, applies the cells' filter and the
minimum (a patient with 20 cells after is left out and listed), and names the genes by a rowData column where the
rownames are ids. Nothing of the deposit was read here beyond the description's metadata.

## J17 — 2026-11-10: a fault the dry run caught on 706f59e (pandas 2's missing values), fixed before any run used it

The data checks' dry job (workflow run 42902907844 on 706f59e) failed one test: in v1's environment (pandas 2.3.3)
`astype(str)` turns a missing value into the string "nan", so the cells of R00189's samples 189 and 190, which the
paper's table names no patient for, would have been checked as the cells of a donor "nan" (this environment's pandas
3.0.5, where the test had passed, keeps them missing). **Fixed** (`data_run.py`, `_labelled`): a missing value stays
missing in every column a spec names (the donor, the source, the sex label). **Batch 1 is not affected:** its reports
(`results/level-b-data-1` at 8b3a7c8) hold no value "nan" (R01225's sources include "unmatched", the regular
expression's misses, as intended). From now on level B's tests also run here in v1's environment (pandas 2.3.3,
numpy 2.5.3, as the jobs install it) before a push; batch 2's specs were tried again in it (R00189's on its real
metadata with fabricated matrices: 10 pairs, samples 189 and 190 listed; R01962's chain on a fabricated object).

## J18 — 2026-11-10: S3's fetch run again (J11) and judged; the second group's batches; bioRxiv's refusals asked again, paced

**The run** (workflow run 42897268539 on 26c55b5, the label `level-b-fulltext2` removed and added again;
`results/level-b-fulltext2` at 15c3c61, all 114 files as their SHA256SUMS): Europe PMC gave 45 of the 91 full texts
(the first run's 45) and answered HTTP 500 on every attempt for the first run's 35 records; J11's rule did not stop
it. Then one attempt at the publisher for the 45 records without a full text that have a DOI (R01281 has neither a
PMCID nor a DOI).

**Judged by `plan_s1.md`'s rule** (the texts by `screening.py publisher-text`):
- **A full text, 10:** the PDFs of R02036, R03510, R03573, R03635, R03742, R03866 (bioRxiv), R03132 (PLOS Biology),
  R03627, R03760 and R03916 (Research Square), each with its Results and Methods. Where the page holds the text too
  (R03132, R03627, R03916), the PDF is read, as for the others: the paper as published, its pages in order.
- **No full text, 15:** HTTP 403 with a 5.7 kB page, the bot challenge (R00242 and R00304, OUP; R00250, R00562 and
  R02185, Wiley; R00740, science.org); Elsevier's 2.7 kB redirect page (R00289, R00846, R01426, R01787, R02150,
  R02159, R03041); Nature's 3.0 kB "Client Challenge" (R00272, R01963). With R01281, these 16 go to the owner with
  the list, marked so, excluded by default (J1's rule).
- **Refused for the requests' rate, 20:** bioRxiv answered HTTP 429 (a 12 kB page) to 19 records' pages and to
  R03583's PDF (its page answered 200): R03468, R03474, R03475, R03515, R03520, R03557, R03569, R03583, R03593,
  R03633, R03642, R03644, R03733, R03739, R03794, R03857, R03874, R03915, R03952, R03953. **A deviation:** the
  one-attempt requests went out unpaced, and a 429 refuses their rate, not what they ask (bioRxiv's preprints are
  open). They are asked once more, by the label `level-b-publisher2` (`amendment1/publisher_again.tsv`), ten seconds
  between one-attempt requests (`search.py`'s `ONCE_PAUSE`, tested); R03583's page is asked again with its PDF. A
  record still without a full text then goes to the owner with the list, as the 16.

**The second group** (`amendment1/ft_group2.txt`, as J13's first): the 54 records with a full text now — Europe
PMC's 44 other than R00220 (read in the first group) and the publishers' 10 — in batches 03 to 09 (`ft/batches/`, 8
a batch, the last 6; the texts' SHA256 in `texts_group2.sha256`), the same for both passes. Pass 1 reads them first,
pass 2's files of the first group out of the working tree meanwhile. The records asked again follow as a third
group, its batches numbered from 10.

## J19 — 2026-11-10: S5's second batch (R00189, R01962)

**The run** (workflow run 42903541582 on b737f50, the label `level-b-data-2`; `results/level-b-data-2` at 1a8c6e1,
every file as its SHA256SUMS): both datasets read and checked.
- **R00189** (GSE134809; 607 MB of Cell Ranger's raw matrices and Martin et al.'s Table S2): counts non-negative
  integers; 90,894 ileal cells with at least 800 counts; **paired, 10 patients** in both groups (the table's pairs),
  rule 4 passes; the pair the table does not name (samples 189 and 190: 5,129 and 5,227 cells) listed, not checked;
  every patient one sex over both samples (7 male, 3 female; none split, none against a label — the deposit gives
  none); the claims' genes present; **the source balanced** (10x chemistry V1 and V2, each in both groups).
- **R01962** (GSE266919; the object exported by R: 21,035 genes by 56,180 cells, a dense matrix): counts
  non-negative integers; **the paper's stated filter gives 10 patients and 17,461 cells** (10,647 before, 6,814
  after; three patients left out for fewer than 30 cells in a group), **not the paper's 8 patients and 5,018 cells**
  (2,215 before, 2,803 after): the authors' cells are not identifiable exactly from the deposit, and the checks are
  made on the cells the stated filter gives (`plan_s5.md`, section 1). Paired, rule 4 passes; the Y genes are not
  among the deposit's genes (Xist in 35–56% of each patient's cells), so the sex check cannot tell one individual
  from two; the claims' genes present; **no source named** (the deposit names none beyond its samples). The filter
  is not changed to meet the paper's numbers.

## J20 — 2026-11-10: bioRxiv's refusals asked again, paced (J18): one full text; the third group

**The run** (workflow run 42913339645 on fe1f6f8, the label `level-b-publisher2`; `results/level-b-publisher2` at
a450cca, all 34 files as their SHA256SUMS): ten seconds between one-attempt requests, bioRxiv still answered HTTP
429 to 19 of the 20 records — 11 pages, and the PDFs of the 8 whose pages it answered (R03474, R03583, R03593,
R03644, R03733, R03739, R03857 and, with its PDF, R03874). **A full text, 1:** R03874's PDF (10,580 words, its Results
and Methods). bioRxiv refuses GitHub's runners whatever their pace, so **no third attempt**: the 19 (R03468, R03474,
R03475, R03515, R03520, R03557, R03569, R03583, R03593, R03633, R03642, R03644, R03733, R03739, R03794, R03857, R03915,
R03952, R03953) go to the owner with the list, marked "refused twice for the requests' rate", excluded by default as
the 16 of J18; another way to their texts (bioRxiv's own API, another network) is the owner's to decide, not taken
here.

**The third group** (`amendment1/ft_group3.txt`): R03874 alone, batch 10 (`ft/batches/batch_10.list`, its text's
SHA256 in `texts_group3.sha256`), the same for both passes, read after batch 09 in each pass.

## J21 — 2026-11-11: S3 complete — both passes, their comparison, the kept papers; one correction of kept.py

**The passes** (`amendment1/ft/README.md`): the 67 records with a full text in 10 batches, read by both passes, 20
sessions one at a time, every file passing its check, all 20 independent (`ft/independence.log`). Kappa 0.831
(agreement 0.955); kept by both 4 (R00653, R00765, R01795, R02175, claims about sets only); to the owner 42 (7
decided differently or unclear, 35 without a full text).

**The kept papers** (`amendment1/kept_claims.json`): 8 — those 4 and the 4 of 2026-10-19 — with 34 claims, 15 pairs
and 19 sets; 4 papers with pairs, fewer than the protocol's 20 (section 9: said so with the list).

**A correction of `kept.py`, after its first output and before any use of it.** Its rule (`plan_s3.md`, section 4,
0f3c508) matched the passes' claims by their genes as written; on the merge's claims it met forms it did not foresee:
a gene with its alias in parentheses ("HSPA5 (BIP)", "ERN1 (IRE1A)": one claim made two, and a "gene" no matrix
holds), a set's name followed by a description in parentheses ("Mitochondria NDCG (mitochondrial electron transport
chain)"), a comma inside those parentheses cutting the name, and an MSigDB set named inside a longer name
("HALLMARK_INTERFERON_GAMMA_RESPONSE weighted network"). Corrected (`kept.py`, tested): what parentheses hold is
dropped from a gene and from a set's name, a set's name ends at the first comma outside parentheses, and a set whose
name holds an MSigDB-style identifier is matched by it. The papers kept do not change, and no claim is dropped: 42
claims (17 pairs, 25 sets; 15 by both passes) became 34 (15 pairs, 19 sets; 23 by both). The first rule's output is
kept as `amendment1/kept_claims_first_rule.json`.

## J22 — 2026-11-11: the deposits of S3's kept papers looked at, for S5's batch 3 (names and listings only)

As J6 did for the first four, before any spec: GEO's file listings of GSE150728 (Wilk et al. 2020: per-sample R
objects, `cell.counts.matrices.rds.gz`, no cell types; a 390 MB archive), GSE153855 (per-sample count and RPKM tables
of Smart-seq2) and GSE214517 (the listing answered HTTP 404: looked at again with its spec); and
covid19cellatlas.org's page of patients' datasets, which links the Blish lab's annotated Seurat object
(`https://covid19.cog.sanger.ac.uk/submissions/release1/blish_awilk_covid_seurat.rds`, md5 52794c83…3d73d4c05 on the
page) — the object R01795 names. It is described first (`rdescribe3.txt`, label `level-b-rdescribe-3`; the job now
checks a file against the md5 its host names and unpacks only a gzip). Nothing of any count was read.

## J23 — 2026-11-11: S4's coding fixed before its search; batch 3's deposits looked at further

**S4, before its search and before any record is read:** the coders' instructions (`verdicts_coding.md`, 8d62a76);
the batches, the check of a coder's file and the comparison of the passes (`verdicts_codes.py`); the task each
session gets, word for word, one session at a time, and the independence check (`independence.py --text-pattern`,
S4's texts named by their keys) — `plan_s4.md`, section 2, precised (00bf69f). The comparison computes no share of
the claims with a verdict, nor of those that hold: π's inputs, after the owner approves the list (section 3).

**Batch 3's deposits, looked at further** (2026-11-11, 00:00–00:04 UTC; names, listings, tables of cells and one
table's first rows; no claim's genes read in any count):
- **GSE174367** (Morabito et al. 2021; R00765's claim 1, oligodendrocytes): the file listing answered HTTP 404; the
  SOFT names a 10x HDF5 matrix of the snRNA-seq and a table of its 61,472 nuclei (barcode — each sample its own
  suffix, every barcode once —, sample, diagnosis, batch, cell type, age, sex...): 18 samples, 11 AD and 7 controls,
  in 3 batches each holding both groups; 1,092 to 3,739 oligodendrocytes ("ODC") a sample. Synapse's syn22079621
  ("Human AD Single-nuclei Multi-Omics") answered its project's description only.
- **Jerber et al. 2021** (R00765's claim 2, the differentiation's failure): Zenodo 4333872 holds normalised counts
  only (D11, D30, D52: 5.9 to 13 GB); the raw data are reads, in EGA (managed access) and ENA (ERP121676). No count
  matrix is public: the claim's data are listed as not checkable, with why.
- **GSE153855** (R02175): per-sample tables of counts and of RPKM (Smart-seq2), one archive of 218 MB; one sample's
  table of counts (GSM4656102, 3.2 MB) downloaded to see its form: genes by cells, 384 cells, 30,558 genes, whole
  numbers written with a decimal point; the series matrix (the samples' donors and diagnoses).
- **GSE214517** (R02175's second dataset): the SOFT and the series matrix; the one supplementary table
  (`GSE214517_rpkms.txt.gz`) holds RPKM, its first rows read (its columns cells, named by their donor `HP…`): no
  counts, so this dataset fails the check of origin (12.3: counts not raw integers) if nothing else is found.
- **E-MTAB-5061** (R02175): BioStudies' record lists three files, one of processed data.

The specs follow the sets' genes (`plan_s5.md`, section 5): the next runs are the sets' files
(`level-b-setgenes`) and the description of the Wilk et al. object (`level-b-rdescribe-3`).

## J24 — 2026-11-11: the sets' files fetched and looked at; one more fetch, for R00653's journal article

**The run** (label `level-b-setgenes`, workflow run 42931297815 at a71b961; `results/level-b-setgenes` at 2ef4660,
its 14 SHA256 checked here): the four kept papers with a set each gave Europe PMC's archive of their supplement
(R00653 3.8 MB, R00765 16.4 MB, R01795 3.3 MB, R02175 22.7 MB), and MSigDB's Hallmark file of v2022.1.Hs (48,651
bytes). One attempt, nothing refused.

**The look** (`show.md`, then the two supplements that are PDFs, as text by `pdftotext`; nothing of any count):
- **R02175:** Supplementary Data 2 (`41467_2025_65060_MOESM4_ESM.xlsx`, sheet `dGCNA_modules-beta_cells`) lists each
  beta-cell module's genes in a column of its own, "(1) Ribosome" to "(11) Cell Cycle".
- **R01795:** its sets are MSigDB's Hallmark sets by name, in the Hallmark file; its supplement holds an archive
  inside the archive (`ijms-26-04771-s001.zip`), not needed for the sets.
- **R00765:** claim 1's module Dozer-A3 (57 genes) is shown in figures only (Fig. 5D; Supplementary Figs S19–S21;
  the supplement is one PDF of figures): not listed, by section 5's rule. Claim 2's 13 genes are listed in the
  paper's text ("We identified a set of 13 genes (COX5A, …, XBP1)").
- **R00653:** S3 read the preprint (PMC9774209). Its supplement is one PDF whose Table S13 gives the three
  sub-modules' GO and Reactome enrichment, not their genes; the main text names no gene of the module (its Figure 5
  shows them). The record joins the journal article (PMID 37563115): Europe PMC, asked from this environment for that
  article's record and its full text (two requests, 2026-11-11), gives PMC10415381, open access, with "Supplementary
  Data 1-4" (an archive).

**Deviation, recorded before the fetch:** the journal article's supplement is fetched the same way, once
(`plan_s5.md`, section 5, as precised; `amendment1/setgenes2.tsv`, label `level-b-setgenes-2`). The set is taken from
it only where it is the module the claim names. `set_genes.py` gains the fetch of a listed version, a member of an
archive inside the archive (`outer.zip!/inner.xlsx`) and a spec's several columns (R02175's claim 6, two modules);
tested on fabricated archives.

**E-MTAB-5061** (R02175's reused dataset; batch 3): looked at for its spec — its BioStudies listing (an SDRF, an IDF,
one table of 689 MB), the SDRF (3,514 cells: their donor, sex, disease, the authors' inferred cell type, 270 "beta
cell"; 6 donors without diabetes and 4 with) and the first 256 kB of the table (`#samples` and the 3,514 cells, then
each gene's RefSeq id, its 3,514 RPKM and its 3,514 counts: 7,030 fields a row). `data_run.py` gains its loader
(`rpkm_counts_table`: the counts read in a stream, the RPKM skipped, the SDRF joined on the cell's name), tested on a
fabricated table.

## J25 — 2026-11-11: the Wilk et al. object's description failed (a technical failure); the second attempt

**The run** (label `level-b-rdescribe-3`, workflow run 42931279929 at a71b961; `results/level-b-rdescribe-3` at
71fc1be, its 4 SHA256 checked here): the object was fetched whole (5,985,045,048 bytes; its md5 the one its host
names, 52794c83…3d73d4c05), read by R, then `r_export.R` stopped before describing anything: "unable to find required
package 'Seurat'". The object is of Seurat's old form, its classes defined by the package Seurat, which the job does
not install (it installs SeuratObject); `inherits()` on it asks for that definition. Nothing of the object was
described or read beyond its class.

**The fix** (`r_export.R`): a Seurat object is told by its class's name and read by its slots as attributes
(`attr`), which need no class definition; its counts are its RNA assay's `counts` (Seurat 5: the layer, named by the
assay's features and cells). Tried here (R 4.3.3) on a fabricated object of the old form whose classes' package is
"Seurat": the script as it was stops with the same message; as fixed, it describes and exports it. A
SingleCellExperiment is read as before (tried again).

**The second attempt** (the one a technical failure allows): the same object by the same line
(`data_specs/rdescribe4.txt`, label `level-b-rdescribe-4`), the branch of the first kept.

## J26 — 2026-11-11: R00653's journal article's supplement fetched, then `show` stopped (a technical failure); the second attempt

**The run** (label `level-b-setgenes-2`, workflow run 42935138906 at b0d1133): Europe PMC answered HTTP 500 once,
then gave the archive (42,353,139 bytes); `set_genes.py show` then stopped on a member named `.xlsx` that its reader
could not open as a workbook (`BadZipFile`), before the job's upload: nothing was published, no branch was made, and
nothing of the archive was read here. **The fix:** `show` says which member it cannot read (a workbook, an archive
inside the archive) and goes on; tested on fabricated members. **The second attempt** (the one a technical failure
allows): the same list (`amendment1/setgenes3.tsv`, a copy of `setgenes2.tsv`), label `level-b-setgenes-3`.

## J27 — 2026-11-11: the Wilk et al. object described: a later, larger cohort holding the 2020 donors

**The second attempt** (label `level-b-rdescribe-4`, workflow run 42935150754 at b0d1133; `results/level-b-rdescribe-4`
at 140339a, its 6 SHA256 checked here): the same object (5,985,045,048 bytes, the same SHA256 and md5 as J25's), read
and described: a Seurat object of **174,753 cells and 41 donors** (`Donor`; 39 `record_id`s), 55 samples
(`orig.ident`), COVID 112,589 cells and Healthy 62,164 (`Status`), PBMC 127,614 and whole blood 47,139
(`Array.type`), its counts the RNA assay's (34,548 genes; every stored value a non-negative integer), its cell types
`cell.type.coarse` (14: CD4 T 18,167, B 12,909, CD14 mono 33,416, CD16 mono 3,637...) and finer ones. Nothing of any
count was read beyond that check.

**What it means for the claims:** the object covid19cellatlas.org hosts now is not Wilk et al. 2020's (seven
hospitalized patients and six healthy donors, the cohort R01795 and R00653 describe) but the Blish lab's later
cohort, which holds the 2020 donors among others: the 2020 study's samples are GSE150728's 13 (`555_1`, `555_2`,
`556`, `557`, `558`, `559`, `561`, and `HIP002`, `HIP015`, `HIP023`, `HIP043`, `HIP044`, `HIP045`), named so in
the object's `orig.ident` (later samples of the same healthy donors carry suffixes: `HIP002_ACK`, `HIP015_PBMC_2`).
The claims' cells are taken as those 13 samples' (`plan_s5.md`, section 4, precised before the specs); whether the
papers used the whole object or the 2020 cohort cannot be told from their texts beyond their own description (seven
and six), which the run's donor counts are set beside. GEO's deposit holds seven COVID-19 samples, not the eight a
patient sampled twice would make: the run's counts will show what the object holds.

**The export keeps a spec's cells only** (`r_export.R`, its optional `keep.json`: the spec's `cells`; the data job
writes it from the spec): 174,753 cells exported whole would be read for nothing. Tried here on the fabricated
object of J25 (a filter on two columns; an unknown column stops it; without a filter, as before).

## J28 — 2026-11-11: R00653's journal supplement fetched (the second attempt); every set's genes extracted

**The run** (label `level-b-setgenes-3`, workflow run 42937061805 at a00d343; `results/level-b-setgenes-3` at
894d6d6, its 8 SHA256 checked here): Europe PMC answered HTTP 500 twice, then gave the same archive as J26's attempt
(42,353,139 bytes); `show` read it whole, the members it could not open being macOS's resource forks
(`__MACOSX/._Supplementary_Data_N.xlsx`, 212 bytes each), said so. The label was set before the dry job of a00d343
had run (the runners' queue held three heads' CI); level B's tests had passed here in both environments.

**The look** (`show.md`): the journal article's Supplementary Data 1–4 give GO enrichment with the enriched terms'
genes, not whole modules; its source data (`41467_2023_40503_MOESM6_ESM.xlsx`) give, for its Figure 6 — the
preprint's Figure 5, the COVID-19 monocytes' module the claims name — each gene of the module with its sub-module
(`gene`, `FCN`): Toll-like receptor signalling 7, Interferon signalling 24, Antigen Presentation 19 (the sub-modules
of the preprint's Table S13). A table, not a figure's image: the module is listed (section 5's rule).

**R00653's claims:** 1 and 3 are one claim written by the two passes under two names (the same quote: "upregulated
co-expressions among interferon-stimulated genes"), 2 and 4 another ("between genes in the interferon signaling and
antigen presentation pathways"); `kept.py` matched sets by their names, so each is listed by one pass only (to the
owner with the list, as J21 counted). Their genes: 1 and 3 the Interferon signalling sub-module's 24; 2 and 4 that and
Antigen Presentation's, 43 (`set_specs.json`, f99b63f, before the extraction).

**The extraction** (`set_genes.py extract`, both results directories and S3's texts; `amendment1/set_genes.json`,
`set_genes.log`; `kept_claims.json` filled, nothing else in it changed): 18 of the 19 sets have their genes — R02175
53 to 111 (Supplementary Data 2's columns), R01795 97 to 200 (the Hallmark sets; the paper states 118 for the
IFN-gamma set's genes it analysed in CD4+ T cells, against MSigDB's 200), R00765's claim 2 13 (its text), R00653 24
or 43; R00765's claim 1 not listed (figures only).

## J29 — 2026-11-11: S5's third batch (seven datasets); one fault of a spec, its second attempt

**The run** (label `level-b-data-3`, workflow run 42939298430 at b8552b3; `results/level-b-data-3` at e0fee1d, its 49
SHA256 checked here): every dataset of `run3.txt` read and checked, each in a job of its own.
- **R02175 on GSE153855** (dataset 1): counts raw; 11 donors, 6 non-T2D and 5 T2D (nested), rule 4 passes; both
  sexes, no id failing; the six sets' genes present; no source named; 4,224 cells, every cell of the deposit (the
  paper's 3,645 after its own filter; its beta cells, Conos clusters, not identifiable from the deposit).
- **R02175 on E-MTAB-5061** (dataset 2's published donors): counts raw; the authors' 270 inferred beta cells; 6
  donors without diabetes and 4 with, rule 4 passes; both sexes, none failing; the genes present; no source named.
- **R02175 on GSE214517** (dataset 2's new donors): counts not raw integers (RPKM: the check of origin fails); 4
  healthy donors and 6 with T2D, rule 4 passes. **Its genes and sex checks are void:** the table's rows are named
  "SYMBOL|RefSeq ids" (`LEF1|NM_016269+…`), which the loader took whole, so no gene matched (J23's look read the
  header only). A fault of the spec, not of the data: `table_series` takes a gene's name by `gene_regex` (tested; a
  table named so fails as the run did without it, passes with it); **the second attempt**, this dataset alone
  (`run4.txt`, label `level-b-data-4`, its spec amended with `gene_regex` `^([^|]+)`).
- **R00765 on GSE174367** (claim 1): counts raw; 37,052 oligodendrocytes, AD 22,059 and Control 14,993; 11 AD
  donors and 7 controls, rule 4 passes; both sexes, none failing; no gene checked (the set not listed); the source
  balanced (the three batches in both groups; read as numbers, 1.0 to 3.0).
- **R01795 and R00653 on the Wilk et al. object** (2020's 13 samples; J27): counts raw; **6 COVID-19 patients and 6
  healthy donors**, not the papers' seven and six (patient 555's two samples are one donor; no other patient's
  sample is among GSE150728's), rule 4 passes; both sexes, none failing; one source (PBMC). CD4+ T 5,773 cells
  (COVID-19 4,535, healthy 1,238; patient 561 37 of them), B 4,742, monocytes 12,645. The genes: R00653's present;
  R01795's Hallmark sets each miss one or two of their genes by the names MSigDB v2022.1 gives them (WARS1,
  MARCHF1, CCN1, PLPP3, TENT5A, RBSN), not looked up under other names.

**GSE214517, the second attempt** (label `level-b-data-4`, workflow run 42942044094 at f755907;
`results/level-b-data-4` at e2eea39, its 7 SHA256 checked here): the genes named by their symbols (`LEF1`, `FOXJ2`,
`ZNF654`...); the six sets' genes present; both sexes among the 10 donors, each one sex, none failing; the counts
still RPKM (the check of origin fails); donors and rule 4 as before. This report replaces the first's for the list.

## J30 — 2026-11-11: S4's search for the independent verdicts; the batches before the passes

**The run** (label `level-b-verdicts`, workflow run 42939285848 at b8552b3; `results/level-b-verdicts` at e4351a9, its
179 SHA256 checked here): one attempt, 3 h 32 min of the step's 220 (the full texts' requests: 72 answered HTTP 500
on all six attempts, 53 of them preprints, and one HTTP 503; each such record cost about two minutes). The kept
claims as the run read them are the repository's (`kept_claims.json`, the same file). The second attempt's rules,
committed at 4dd6653 while this run was still asking, are not used: the run published.
- **The forward citations** of every PMID a kept record joins: R00189 145 (its journal article's PMID 33156843; its
  preprint's, 32676577, none), R00653 2 and 80, R00765 3, R01225 2, R02175 9, R02693 2; R01795 and R01962 none.
- **Kept by the filter, 206 records over the claims; their full texts, 113** (`fulltext_index.tsv`: 72 HTTP 500, 1
  HTTP 503, 20 without a PMCID or a preprint's id). Per claim: R00189:1 185, R00189:3 7, R00189:5 1, R01225:2 3,
  R01225:3 7, R02693:2 1, R02693:3 3. **None for every set's claim** (R00653's 82 citing records, R00765's 3,
  R02175's 9 name neither a set's name nor two of its genes in their titles and abstracts; R01795 has no citing
  record yet, and its sets' names no record of the terms' query), nor for R00189:2 and 4, R01225:1, 4 and 5,
  R01962's two (no citing record yet) and R02693:1.
- **R00189:1 over its cap** (185 > 100; `verdicts_terms.json`): read are its 26 records whose titles or abstracts
  name one of R00189's terms of cell or condition; the 159 others counted, not read (the rule's limit, said with
  the counts).

**The batches** (`verdicts_codes.py batches --terms`; `verdicts/batches/`): 48 lines to code — R00189's 34 in batches
01 and 02, R01225's 10 and R02693's 4 in batch 03 — and 26 full texts as text (`V00001`–`V00026`, outside the
repository, their SHA256 in `texts.sha256`), committed before either pass. The passes follow `plan_s4.md`, section 2.

## J31 — 2026-11-11: S4's two passes, their independence (a deviation) and their comparison

**The passes** (`verdicts/README.md`): six fresh sessions, one at a time, pass 1's batches 01–03 then pass 2's, each
with `plan_s4.md`'s task word for word; pass 1's files out of the working tree while pass 2 coded, back unchanged
(`sha256sum -c`). Every file passed `check-codes` (pass 1's batch 02 after the session fixed what its first check
reported, as the task says); none coded again, none stopped by the usage limit. In pass 2's batch 02 one response,
after its ninth line (R00189:3, MED:36513242) was written, was stopped by the harness's classifier; the harness's
message is in the transcript, the response's withheld calls did not run, and the session looked at its file and
went on in the same session (its file checks: each line once, in order).

**Independence: the plan's criterion not met as written (a deviation).** `independence.py` as `plan_s4.md` section 2
states it: 6 sessions to check. Every name it flags (`claims.md`, `claims.json`, `fulltext_screening`, `JOURNAL.md`,
and the plans) sits inside the harness's task reminder: attachments of type `task_reminder`, 1 to 6 per session,
that put this session's own task list (20 items, subjects and descriptions) into each coder's context. Its one
content, the same in all six, is `verdicts/task_reminder.jsonl`: it names paths and holds no decision's content, no
code of either pass, no batch, no text (no `VERDICT`, `pass1`, `pass2`, `batch_0` or `V000` in it). S2's and S3's
28 sessions had no such attachment (their transcripts read for it). Outside it, no session names the other pass's
directory, the directory that held pass 1's files, a batch or a text outside its own list, or an earlier decision,
and no session's own call names the plans or the protocol. `independence.py --exclude-attachment task_reminder`
(added after the passes for this, with its test) counts the attachment apart: all independent. Both parts are
`verdicts/independence.log`, the strict one first. Whether the passes stand is the owner's, with the list.

**The comparison** (`verdicts_codes.py merge`, `verdicts/merge/`): 48 lines, all `NO_VERDICT` in both passes;
agreement 1.000 for the decisions and the full codes; Cohen's kappa undefined (one category in both passes, the
chance agreement 1; `merge.json` writes `NaN`, the list says "undefined"); no verdict agreed, no line to the owner.
Both passes call PPR:PPR182850 the claim's own paper (a ChemRxiv preprint of R00189's). `merge/sessions.tsv` (each
session's counts, from its file) was added to the comparison's outputs after its first run, changing no other output,
and the comparison run again (`merge/merge.log`); `list_s7.py` shows the agreement with the kappa.

## J32 — 2026-11-11: S7's list assembled — the one stop

**The list** (`amendment1/list/list.md`, the owner's page; `list.json`; `list.log`; `heads.tsv`): `list_s7.py` at
69c5362 over the five results branches (`results/level-b-data-1` to `-4`, `results/level-b-controls`), each taken by
`git archive` of the commit in `heads.tsv` and checked against its SHA256SUMS (all files as listed). The assembler,
begun with `plan_s7.md` (046275b), was completed at 69c5362 to show the plan's eight parts; it was written after S3 to
S6's results were known, follows the plan's parts, and reads no claim's metric. No input of π is computed (the share
of claims with a verdict waits for the owner's approval, `plan_s4.md` section 3).

**What its part 7 counts** (the list's numbers, from `list.log`): (i) no claim fails the check of origin on every
dataset that checks it; R02175's six fail on one of their three (GSE214517: RPKM, not counts). (ii) No design fails
rule 4; R01795's seven claims miss genes on every dataset that checks them (symbols of MSigDB 2022 that the object
names otherwise: WARS1, MARCHF1, CCN1, PLPP3, TENT5A, RBSN), so their metric cannot be measured on the genes as
listed; R00765:1's genes are not listed by its paper; R00765:2's data (Jerber et al. 2021) are not public. The
source is not named for R01962's and R02175's eight claims (not a pass), and partly shared for R01225's and R02693's
eight (listed with its shares).

**The runs on the engine of 5a89f98 wait for the owner's approval of the list** (J1); their plan (`real_claims.md`,
"The runs") is written after it.

## J33 — 2026-11-29: the owner approves the list «по рекомендациям»; the recommendations written out before the runs

The owner (2026-11-29): «Список утверждаю по рекомендациям, запускай прогоны». The list's part 8 named the decisions
without recommending; the report of 2026-11-11 put them as questions, leaning to the first option of each. Written
out here, before the runs' plan (`plan_runs.md`), they are what the approval covers; where the protocol decides, they
follow it (J1's default for records without a full text; 12.3: a claim that fails a check is still run).
1. **The list** approved: 8 papers, 34 claims.
2. **Amendment 1's 42 records at the full texts** (7 decided differently or unclear, 35 without a full text): excluded
   (J1's default; a paper is kept where both passes keep it).
3. **The claims one pass lists alone:** R00653's claims 1 and 3, and 2 and 4, hold the same genes (J28): one claim
   each, listed by both passes, run as 1 and 2 (3 and 4 not run apart). The six others (R01795:4–7, R02175:5–6) run,
   reported as listed by one pass.
4. **S4:** the passes stand despite J31's deviation (the harness's task list held no decision and no code);
   R00189:1's 159 unread records and the sets' empty search stay as the list states them.
5. **The data:**
   - R02175 runs on its three datasets: E-MTAB-5061 (the authors' beta cells, counts raw) is its claims' primary
     dataset; GSE153855 (every cell: the beta cells not identifiable) and GSE214517 (RPKM: it fails the check of
     origin) are run and reported apart (12.3).
   - R01795: a set's symbol absent from the object is replaced by its previous HGNC symbol where exactly one of them
     is in the object (`runs_plan/renamed_symbols.json`, from HGNC's records fetched on 2026-11-29, their SHA256
     beside); otherwise the set is not measured as listed. Claim 2's primary dataset is the B cells (R01795_b; both
     passes name them), the CD4+ T cells reported apart.
   - R00765's two claims are not run (claim 1: no genes listed; claim 2: no public counts): counted under 12.3 (ii).
   - R01962 runs on the cells the paper's stated filter gives (10 patients, not the paper's 8: J19); the Wilk
     object's 2020 samples (6 and 6, not 7 and 6: J27); R00189's 10 pairs (samples 189 and 190 left out: J15).
6. **The sets** run with `set_norm_pearson` as the engine defines it (NaN where a pair is not measured: then the
   claim is not measured, and counted so).
7. **The controls** stay as their rule chose them: N2 kept (its "unknown" cells reported); the one positive pair.
8. **The journal's open points** stay as they are: J7's three records not asked at NCBI, J20's bioRxiv preprints not
   pursued (both excluded), J15's samples listed, not checked.

## J34 — 2026-11-29: the runs — every dataset complete; the controls' negative claims failed technically; their second attempt

**The run** (label `level-b-runs`, workflow run 46298967039 at a595f9e: `plan_runs.md` at 3b0b9ed, the code at 859a507,
a595f9e pinning CI's runner only; `results/level-b-runs` at 0c0c206, its 118 files as its SHA256SUMS): one attempt.
Every dataset's job finished: **10 datasets, 43 rows of a claim on a dataset** (the 30 claims; R02175's six on three
datasets, R01795:2 on two), none failed. The engine each job imported reports 0.4.0.dev0, installed from a worktree
of 5a89f98 (the same SHA256 of its modules in every log).

**The controls: a technical failure.** Kang et al.'s claim ran; N1–N3's 78 claims failed at (d) before the engine
read them: `runs.unique_names` made the Census's duplicated gene names unique by "-1", "-2" without skipping the
names its list already holds (it holds SNORD115 twice and SNORD115-1, and SNORD116-1 and -2), and the engine refused
the duplicate names. A fault of the runner, not a rule. Fixed (the first suffix that is no name yet, as AnnData does;
tested on the Census's case); no dataset's names collided (none raised), so theirs are what the fixed rule gives.

**The second attempt**, the controls only (`runs2.txt`; the label `level-b-runs-2`, to `results/level-b-runs-2`; the
workflow takes a second attempt's list), after the fix's dry run. Kang et al.'s claim runs again with it (its numbers
keyed: compared with the first).

## J35 — 2026-11-30: the controls' second attempt cannot finish in its time; the third, one job per control

The second attempt (label `level-b-runs-2`, workflow run 46326009869 at c4ab7c3, started at 23:56 UTC) runs all 79
control claims in one job. The first run's datasets give the engine's time per claim (44 claims: median 801 s, the
longest 8,336 s), and the controls hold more genes (N1 61,497), so that job cannot finish within its 330 minutes, and
it writes its results only at its end. It could not be cancelled (this session's GitHub integration: HTTP 403) and
runs on; its branch, `results/level-b-runs-2`, is superseded whatever it holds. **Decided now, before any of its
results:** the controls' results are the third attempt's (label `level-b-runs-3`, to `results/level-b-runs-3`), with
one job per control (N1, N2, N3, K1) and the results written after every claim (`runs.py`, both subcommands; tested).
The datasets' results stand (`results/level-b-runs` at 0c0c206).

## J36 — 2026-11-30: the runs' report

**Its inputs** (`runs_report/report.md`, `report.json`, `report.log`; `runs_report.py`): the ten datasets of
`results/level-b-runs` (0c0c206) and the controls of `results/level-b-runs-3` (1a6017a: workflow run 46326868449 at
fffb939; N1, N2 and N3 26 claims each, K1 one; none failed; K1's numbers identical to the first run's). The second
attempt (workflow run 46326009869) is superseded (J35). Every number below is the report's.

**The claims, on their primary datasets.** (b), the test over donors, supports **none of the 30 claims run**: it
cannot run on 24 (the metric not measured on enough donors: fewer than 20 cells carrying both genes in a donor, or a
set's pair unmeasured) and does not support 6; with R00765's two claims and R00653's two duplicates not run, 12.3's
count is 34 of 34. (a), the test over cells, finds the claimed change on 7 of them (R01225:1–4, R01962:1–2,
R02693:2) where (b) does not support it. (d), the engine: UNIDENTIFIABLE 22, INCONCLUSIVE 6, NOT SUPPORTED 2 (R00653's
sets: GATE 0, extra dropout biases the metric); no SUPPORTED. The check of origin (S5): R02175's six fail on one of
their three datasets (GSE214517, RPKM).

**The first question:** (d) changes (b)'s call on more than half of the claims of 1 paper of 7 (R02693: on 2 claims
(b) claims an absence at the engine's margin, the engine refuses an absence whose probe's response is untested);
share 0.14. With 7 papers, fewer than the 20 the rule needs: reported, not judged.

**The controls.** On the 78 negative claims (the same donors in two technologies) (b) claims an effect on 20, (d) on
8, all 8 also (b)'s: the engine removes 12 false conclusions and adds none (r = 0.154). On the positive control's one
claim both find the opposite of the expected direction (the ISG20–IFI6 correlation falls with stimulation): the
premise of that positive does not hold for this pair, so l = r₁ = 0 and π\*_real = 1.000 is degenerate (any π). π is
not estimable: no independent verdict (S4).

## J37 — 2026-12-12: the owner's decision on the report; the superseded second attempt's end

**The owner (2026-12-12):** «Снимай паузу v2 с W2, тег запушу сам» — on the report of 2026-11-30, which recommended
recording the first question as reported, not judged (1 paper of 7, share 0.14, fewer papers than the rule's 20) and
resuming validation v2 from W2 (`validation/prereg_v2/v2.md`, its status and section 11). The new positive control
(the report's second point: the premise of the one positive pair failed) is not decided; the tag `v0.4.0.dev0` is
the owner's to push.

**The second attempt's end** (J35: workflow run 46326009869 at c4ab7c3, superseded before any of its results): its
step "(b) and (d) on S6's controls" stopped at its 330-minute limit on 2026-11-30 at 05:27 UTC, on N2's last claim;
its publish job then wrote `results/level-b-runs-2` (9e74fd6, 56 files: the engine's reports of N1's 26 claims and
N2's first 25, the lists of claims and inputs, its README and SHA256SUMS; no N3, no K1, no results file). Not used: the controls' results are the third
attempt's (`results/level-b-runs-3` at 1a6017a). Recorded on the pull request the same day.

## J38 — 2026-12-13: the judgment gates were left pending in the runs; the controls' exchange read with them resolved

Found while planning the practical check P1 (`validation/practice/JOURNAL.md`): `runs.py` called `run_autopsy`
without `judgment_pending`, so the engine kept its default — the judgment gates 4 and 7 pending — under which a
detected effect is INCONCLUSIVE (cause `judgment_pending`), never SUPPORTED. Validation v1's panel resolved them
(`judgment_pending=False`, as a user does after the skill's step 3). Neither `plan_runs.md` nor the runs' report said
so. On the 30 claims no verdict rests on it (no claim's cause is `judgment_pending`). On the controls 5 negative
claims were held there, each one where (b) claims the effect: with the judgment gates resolved the engine claims an
effect on 13 of the 78 negative controls, not 8, and the exchange reads r 0.090, not 0.154 — the engine removes 7 of
(b)'s 20 false conclusions there, not 12 (false conclusions over the 79 control claims: (b) 21, (d) 14, not 9).
`runs_report.py` now prints both readings (`resolved_call`, tested); the report regenerated from the same results
branches differs from J36's only by those two lines (`runs_report/report.md`, `report.log`). The reports to the owner
of 2026-11-30 and 2026-12-12 gave the as-run numbers (12 removed, none added); the correction goes to the owner.
