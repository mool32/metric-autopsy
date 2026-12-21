"""W3, check A: mosaic loss of chromosome Y (LOY) in OneK1K, called from DNA (validation/prereg_v2/plan_w3.md, A).

Subcommands:
  fetch-report  GEO GSE196829's GenomeStudio final report streamed over HTTPS (resumed by byte ranges after a dropped
                connection) and decompressed as it arrives; its rows of SNPs named Y:* and 21:* kept, every data
                line counted against the header's SNPs x samples
  dna           the DNA call per sample: the centre (the median Log R Ratio of chromosome 21), the Y-specific MSY
                probes, mLRR-Y, f_DNA = 1 - 2^(2 mLRR-Y) (Danielsson et al. 2020), the sex check, the duplicates
  census        the OneK1K dataset's male cells from the CELLxGENE Census (release 2025-11-08): their obs and their
                counts of the pair and the calling genes
  analyse       in each cell type the plan fixes: the groups, the detection, each man's construct (truth.py's
                moments), the dose-response and the groups' tests, the expression call, and the pass (i)-(iii)
  synthetic     the whole path on fabricated inputs (SYNTHETIC: the dry run)

Never imports the engine: numpy, pandas, this directory's `truth` and `comparators`.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import io
import json
import math
import sys
import time
import zlib
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import comparators as C  # noqa: E402  engine-independent: numpy and num only
import truth as T  # noqa: E402  engine-independent: numpy, comparators and num only

PAIR = ("RPS4Y1", "DDX3Y")
CALLING = ("EIF1AY", "KDM5D", "UTY", "USP9Y", "ZFY", "TXLNGY", "NLGN4Y")
TYPES = ("natural killer cell", "CD14-positive monocyte", "naive thymus-derived CD4-positive, alpha-beta T cell")
MSY = (2_781_480, 56_887_902)       # Danielsson et al. 2020, hg19
Y_SPECIFIC = 0.2                    # a probe's median R over the women below 0.2 x its median over the men
MALE_DNA = -1.0                     # male by DNA at mLRR-Y > -1
LOY_AT, NO_LOY_AT = 0.10, 0.02
MIN_CELLS, MIN_GROUP, MIN_DETECTION = 50, 10, 0.10
EXPR_MIN_TOTAL = 2000
N_PERM, SEED, ALPHA = 10_000, 0, 0.05
MATCH_MIN, SEX_CONCORDANCE_MIN, DUP_SD_MAX = 0.95, 0.99, 0.05
RELEASE = "2025-11-08"
DATASET = "3faad104-2ab8-4434-816d-474d8d2641db"
REPORT_URL = ("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196829/suppl/"
              "GSE196829_onek1k_genotype_matrix.txt.gz")
SERIES_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE196nnn/GSE196829/matrix/GSE196829_series_matrix.txt.gz"
USER_AGENT = "metric-autopsy-w3/1.0"
KEEP_PREFIXES = (b"Y:", b"21:")
REPORT_COLUMNS = ("SNP Name", "Sample ID", "GC Score", "R", "B Allele Freq", "Log R Ratio")
SAME_INDIVIDUAL = 0.95              # a duplicate pair's genotype calls agree on at least 95% of their common SNPs


def log_to(path: Path | None):
    def say(*parts):
        line = " ".join(str(p) for p in parts)
        print(line, flush=True)
        if path is not None:
            with open(path, "a") as f:
                f.write(line + "\n")
    return say


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


# --------------------------------------------------------------------------- #
# fetch-report: the final report streamed, resumed, filtered
# --------------------------------------------------------------------------- #
def _http_opener(url: str, offset: int):
    import urllib.request
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT, "Range": f"bytes={offset}-"})
    resp = urllib.request.urlopen(req, timeout=120)
    code = getattr(resp, "status", None) or resp.getcode()
    if offset > 0 and code != 206:
        resp.close()
        raise RuntimeError(f"the server answered {code} to a range from byte {offset}: it cannot be resumed")
    return resp


class ReportFilter:
    """Decompressed text in, the header and the kept rows out: the header block up to '[Data]', the column line,
    then every data line counted and the rows whose SNP Name starts with Y: or 21: kept whole."""

    def __init__(self, out):
        self.out = out
        self.header: dict = {}
        self.columns: list | None = None
        self.n_data = 0
        self.n_kept = 0
        self._tail = b""
        self._in_data = False

    def feed(self, text: bytes):
        buf = self._tail + text
        lines = buf.split(b"\n")
        self._tail = lines.pop()
        self._lines(lines)

    def _lines(self, lines):
        i = 0
        while not self._in_data and i < len(lines):
            line = lines[i].rstrip(b"\r")
            i += 1
            if self.columns is None and line == b"[Data]":
                self.header["[Data]"] = True
                continue
            if "[Data]" in self.header and self.columns is None:
                self.columns = line.decode().split("\t")
                self.out.write(line + b"\n")
                self._in_data = True
                break
            if line and line != b"[Header]":
                k, _, v = line.decode().partition("\t")
                self.header[k] = v.strip()
        if not self._in_data:
            return
        rest = lines[i:]
        self.n_data += len(rest) - rest.count(b"") - rest.count(b"\r")
        kept = [x.rstrip(b"\r") for x in rest if x.startswith(KEEP_PREFIXES)]
        if kept:
            self.out.write(b"\n".join(kept) + b"\n")
            self.n_kept += len(kept)

    def close(self):
        if self._tail:
            self._lines([self._tail])
            self._tail = b""


def fetch_report(url: str, out_path: Path, *, opener=_http_opener, max_retries: int = 8, chunk: int = 1 << 22,
                 say=print) -> dict:
    """Stream `url` (a gzip file), resume after a dropped connection by a byte range from where it stopped,
    decompress as it arrives (several gzip members allowed) and keep the rows of Y and chromosome 21. Checks at the
    end that the data lines are the header's SNPs x samples. Returns the record."""
    t0 = time.time()
    offset, retries = 0, 0
    d = zlib.decompressobj(wbits=31)
    raw = hashlib.sha256()
    with gzip.open(out_path, "wb", compresslevel=3) as out:
        flt = ReportFilter(out)
        resp = opener(url, 0)
        total = resp.headers.get("Content-Length") if hasattr(resp, "headers") else None
        while True:
            try:
                block = resp.read(chunk)
            except Exception as e:  # noqa: BLE001  a dropped connection: resume by a range
                retries += 1
                say(f"  the stream stopped at byte {offset} ({type(e).__name__}: {e}); resuming ({retries})")
                if retries > max_retries:
                    raise
                time.sleep(min(60, 5 * retries))
                try:
                    resp.close()
                except Exception:  # noqa: BLE001  the dropped connection may not close cleanly
                    pass
                resp = opener(url, offset)
                continue
            if not block:
                break
            offset += len(block)
            raw.update(block)
            data = block
            while data:
                text = d.decompress(data)
                if text:
                    flt.feed(text)
                if d.eof:
                    data = d.unused_data
                    d = zlib.decompressobj(wbits=31)
                else:
                    data = b""
        resp.close()
        tail = d.flush()
        if tail:
            flt.feed(tail)
        flt.close()
    n_snps, n_samples = int(flt.header.get("Num SNPs", 0)), int(flt.header.get("Num Samples", 0))
    rec = dict(url=url, bytes=offset, content_length=int(total) if total else None, sha256_of_bytes=raw.hexdigest(),
               retries=retries, header=flt.header, columns=flt.columns, data_lines=flt.n_data, kept_lines=flt.n_kept,
               expected_lines=n_snps * n_samples, seconds=round(time.time() - t0, 1),
               out=str(out_path), out_sha256=sha256(out_path))
    if rec["content_length"] is not None and offset != rec["content_length"]:
        raise RuntimeError(f"read {offset} bytes of {rec['content_length']}")
    if flt.columns is None or not all(c in flt.columns for c in REPORT_COLUMNS):
        raise RuntimeError(f"the report's columns are not the expected ones: {flt.columns}")
    if flt.n_data != n_snps * n_samples:
        raise RuntimeError(f"{flt.n_data} data lines, not the header's {n_snps} x {n_samples}")
    return rec


# --------------------------------------------------------------------------- #
# dna: the DNA call
# --------------------------------------------------------------------------- #
def read_series_matrix(path) -> pd.DataFrame:
    """GEO's series matrix: each sample's GSM, its Sample ID, individual id and gender."""
    rows: dict = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if not line.startswith("!Sample_"):
                continue
            parts = [x.strip().strip('"') for x in line.rstrip("\n").split("\t")]
            rows.setdefault(parts[0], []).append(parts[1:])
    gsm = rows["!Sample_geo_accession"][0]
    sample = [x.replace("Sample ID: ", "") for x in rows["!Sample_description"][0]]
    chars = rows.get("!Sample_characteristics_ch1", [])

    def value(i, key):
        """Sample i's characteristic `key`, wherever its row is ('' where the sample has none: GEO lists no
        individual id or gender for the samples genotyped a second time)."""
        for r in chars:
            x = r[i] if i < len(r) else ""
            if x.startswith(key + ": "):
                return x.split(": ", 1)[1]
        return ""
    n = len(gsm)
    df = pd.DataFrame({"gsm": gsm, "sample_id": sample, "individual": [value(i, "individual id") for i in range(n)],
                       "gender": [value(i, "gender") for i in range(n)]})
    if df["sample_id"].duplicated().any():
        raise ValueError("a Sample ID is listed twice")
    if (df["individual"] == "").all():
        raise ValueError("no sample carries an individual id")
    return df


def primary_samples(samples: pd.DataFrame) -> pd.DataFrame:
    """One sample per individual: the one whose Sample ID carries no suffix ('920', not '920_2'), else the first. A
    sample 'X_k' that GEO lists without an individual id is taken as a second genotyping of sample X's individual
    (`inferred_from`), its identity checked on the genotypes by `dna_call`."""
    s = samples.copy()
    s["inferred_from"] = ""
    by_id = s.set_index("sample_id")
    for i in s.index[(s["individual"] == "") & s["sample_id"].str.contains("_")]:
        base = s.at[i, "sample_id"].split("_", 1)[0]
        if base in by_id.index and by_id.at[base, "individual"]:
            s.at[i, "individual"] = by_id.at[base, "individual"]
            s.at[i, "gender"] = by_id.at[base, "gender"]
            s.at[i, "inferred_from"] = base
    s["suffixed"] = s["sample_id"].str.contains("_")
    s = s.sort_values(["individual", "suffixed", "sample_id"], kind="mergesort")
    s["primary"] = ~s.duplicated("individual", keep="first")
    return s.drop(columns="suffixed")


def read_kept_rows(path) -> pd.DataFrame:
    df = pd.read_csv(path, sep="\t", usecols=list(REPORT_COLUMNS), dtype={"SNP Name": str, "Sample ID": str},
                     na_values=["NaN", "nan", ""], compression="gzip")
    df = df.rename(columns={"SNP Name": "snp", "Sample ID": "sample_id", "GC Score": "gc", "R": "r",
                            "B Allele Freq": "baf", "Log R Ratio": "lrr"})
    chrom_pos = df["snp"].str.split(":", n=1, expand=True)
    df["chrom"] = chrom_pos[0]
    # a name is "chr:position" or "chr:position-ref-alt" (the final report names its Y SNPs the second way)
    df["pos"] = pd.to_numeric(chrom_pos[1].str.extract(r"^(\d+)", expand=False), errors="coerce")
    return df


def dna_call(rows: pd.DataFrame, samples: pd.DataFrame) -> dict:
    """The DNA call (plan_w3.md, A.2) from the kept rows and the series matrix."""
    samples = primary_samples(samples)
    gender = dict(zip(samples["sample_id"], samples["gender"]))
    primary = set(samples.loc[samples["primary"], "sample_id"])
    unknown = sorted(set(rows["sample_id"]) - set(samples["sample_id"]))
    c21 = rows[rows["chrom"] == "21"]
    centre = c21.groupby("sample_id")["lrr"].median()
    sd21 = c21.groupby("sample_id")["lrr"].std()
    y = rows[(rows["chrom"] == "Y") & rows["pos"].between(MSY[0], MSY[1])]
    is_male = y["sample_id"].map(lambda s: gender.get(s) == "Male")
    is_female = y["sample_id"].map(lambda s: gender.get(s) == "Female")
    in_ref = y["sample_id"].isin(primary)
    med_m = y[is_male & in_ref].groupby("snp")["r"].median()
    med_f = y[is_female & in_ref].groupby("snp")["r"].median()
    probes = pd.DataFrame({"median_r_men": med_m, "median_r_women": med_f})
    probes.index.name = "snp"
    probes["kept"] = (probes["median_r_men"] > 0) & (probes["median_r_women"] < Y_SPECIFIC * probes["median_r_men"])
    kept = set(probes.index[probes["kept"]])
    yk = y[y["snp"].isin(kept)]
    mlrr = yk.groupby("sample_id")["lrr"].median() - centre
    out = samples.set_index("sample_id")
    out["centre"] = centre.reindex(out.index)
    out["sd21"] = sd21.reindex(out.index)
    out["mlrr_y"] = mlrr.reindex(out.index)
    out["f_dna"] = np.clip(1.0 - np.power(2.0, 2.0 * out["mlrr_y"]), 0.0, 1.0)
    out["male_by_dna"] = out["mlrr_y"] > MALE_DNA
    out["n_y_probes"] = yk.groupby("sample_id")["lrr"].count().reindex(out.index).fillna(0).astype(int)
    out = out.reset_index()
    prim = out[out["primary"] & out["mlrr_y"].notna() & out["gender"].isin(["Male", "Female"])]
    concord = float(np.mean(prim["male_by_dna"] == (prim["gender"] == "Male"))) if len(prim) else float("nan")
    dups = []
    calls = rows[rows["baf"].notna()].assign(call=lambda r: np.where(r["baf"] < 0.2, 0, np.where(r["baf"] > 0.8, 2, 1)))
    for ind, g in out[out["individual"] != ""].groupby("individual"):
        if len(g) < 2:
            continue
        g = g.sort_values("primary", ascending=False)
        a, b = g.iloc[0], g.iloc[1]
        ca = calls[calls["sample_id"] == a["sample_id"]].set_index("snp")["call"]
        cb = calls[calls["sample_id"] == b["sample_id"]].set_index("snp")["call"]
        common = ca.index.intersection(cb.index)
        agree = float((ca[common] == cb[common]).mean()) if len(common) else float("nan")
        same = bool(len(common) >= 20 and agree >= SAME_INDIVIDUAL)
        diff = a["mlrr_y"] - b["mlrr_y"]
        dups.append(dict(individual=ind, samples=[a["sample_id"], b["sample_id"]], gender=a["gender"],
                         inferred_from=b.get("inferred_from", ""), common_snps=int(len(common)), agreement=agree,
                         same_individual=same, male_by_dna=[bool(a["male_by_dna"]), bool(b["male_by_dna"])],
                         mlrr_y=[a["mlrr_y"], b["mlrr_y"]], difference=float(diff) if np.isfinite(diff) else None))
    male_diffs = [x["difference"] for x in dups if x["same_individual"] and all(x["male_by_dna"])
                  and x["difference"] is not None]
    dup_sd = float(np.std(male_diffs, ddof=1) / math.sqrt(2)) if len(male_diffs) >= 3 else float("nan")
    return dict(samples=out, probes=probes.reset_index(),
                summary=dict(n_samples=int(len(out)), n_primary=int(out["primary"].sum()), unknown_samples=unknown,
                             n_msy_probes=int(len(probes)), n_kept_probes=int(len(kept)),
                             sex_concordance_all_primary=concord, n_concordance=int(len(prim)),
                             duplicates=dups, duplicates_male_sd=dup_sd, n_duplicate_men=len(male_diffs)))


# --------------------------------------------------------------------------- #
# census: the male cells of OneK1K and their counts of the Y genes
# --------------------------------------------------------------------------- #
def census_extract(out_dir: Path, say=print) -> dict:
    import cellxgene_census
    from scipy import sparse
    out_dir.mkdir(parents=True, exist_ok=True)
    census = cellxgene_census.open_soma(census_version=RELEASE)
    try:
        ds = census["census_info"]["datasets"].read().concat().to_pandas()
        row = ds[ds["dataset_id"] == DATASET]
        if len(row) != 1:
            raise RuntimeError(f"the dataset {DATASET} is not in the Census {RELEASE}")
        say("dataset:", row.iloc[0].to_dict())
        hs = census["census_data"]["homo_sapiens"]
        cols = ["soma_joinid", "donor_id", "sex", "cell_type", "raw_sum", "development_stage", "is_primary_data"]
        obs = hs.obs.read(value_filter=f"dataset_id == '{DATASET}'", column_names=cols).concat().to_pandas()
        say(f"cells {len(obs)}, donors {obs['donor_id'].nunique()}, sexes {obs['sex'].value_counts().to_dict()}")
        for col in ("donor_id", "sex", "cell_type", "development_stage"):
            obs[col] = obs[col].astype(str)  # the Census's categoricals carry every category of every dataset
        donors = (obs.groupby("donor_id").agg(sex=("sex", "first"), n_sex=("sex", "nunique"),
                                              stage=("development_stage", "first"), cells=("soma_joinid", "size"))
                  .reset_index())
        men = obs[(obs["sex"] == "male") & obs["is_primary_data"]].sort_values("soma_joinid", kind="mergesort")
        var = hs.ms["RNA"].var.read(column_names=["soma_joinid", "feature_name"]).concat().to_pandas()
        genes = list(PAIR + CALLING)
        hits = var[var["feature_name"].isin(genes)]
        missing = sorted(set(genes) - set(hits["feature_name"]))
        if any(g in missing for g in PAIR):
            raise RuntimeError(f"the pair's genes are missing from the Census: {missing}")
        ad = cellxgene_census.get_anndata(census, "Homo sapiens", X_name="raw",
                                          obs_coords=men["soma_joinid"].to_numpy(),
                                          var_coords=hits["soma_joinid"].to_numpy(),
                                          obs_column_names=["soma_joinid"],
                                          var_column_names=["soma_joinid", "feature_name"])
        order = np.argsort(ad.obs["soma_joinid"].to_numpy(), kind="mergesort")
        X = sparse.csr_matrix(ad.X)[order]
        names = list(ad.var["feature_name"].astype(str))
        joinids = ad.obs["soma_joinid"].to_numpy()[order]
        if not np.array_equal(joinids, men["soma_joinid"].to_numpy()):
            raise RuntimeError("the extracted cells are not the men's cells in order")
        counts = np.column_stack([np.asarray(X[:, names.index(g)].toarray()).ravel() if g in names
                                  else np.full(X.shape[0], np.nan) for g in genes])
    finally:
        census.close()
    cells = men.drop(columns=["is_primary_data"]).reset_index(drop=True)
    for j, g in enumerate(genes):
        cells[g] = counts[:, j]
    cells.to_csv(out_dir / "cells.csv.gz", index=False, compression="gzip")
    donors.to_csv(out_dir / "donors.csv", index=False)
    rec = dict(release=RELEASE, dataset=DATASET, cells=int(len(obs)), male_cells=int(len(cells)),
               donors=int(donors.shape[0]), male_donors=int((donors["sex"] == "male").sum()), missing_genes=missing,
               cells_sha256=sha256(out_dir / "cells.csv.gz"))
    (out_dir / "census.json").write_text(json.dumps(rec, indent=1))
    return rec


# --------------------------------------------------------------------------- #
# analyse
# --------------------------------------------------------------------------- #
def ranks(x: np.ndarray) -> np.ndarray:
    """Average ranks (ties share their mean rank), 1-based."""
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x))
    sx = x[order]
    i = 0
    while i < len(x):
        j = i
        while j + 1 < len(x) and sx[j + 1] == sx[i]:
            j += 1
        r[order[i:j + 1]] = 0.5 * (i + j) + 1.0
        i = j + 1
    return r


def spearman(x, y) -> float:
    rx, ry = ranks(x), ranks(y)
    if np.ptp(rx) == 0 or np.ptp(ry) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def perm_spearman(x, y, n_perm: int = N_PERM, seed: int = SEED) -> dict:
    """Spearman's correlation and its one-sided permutation p (a positive correlation), y relabeled."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    obs = spearman(x, y)
    if not np.isfinite(obs):
        return dict(rho=obs, p=float("nan"), n=int(len(x)))
    rng = np.random.default_rng(seed)
    rx = ranks(x)
    ry = ranks(y)
    rxc = (rx - rx.mean()) / np.sqrt(((rx - rx.mean()) ** 2).sum())
    ryc = (ry - ry.mean()) / np.sqrt(((ry - ry.mean()) ** 2).sum())
    hits = 0
    for _ in range(n_perm):
        if float(rxc @ ryc[rng.permutation(len(ryc))]) >= obs - 1e-12:
            hits += 1
    return dict(rho=obs, p=(1 + hits) / (1 + n_perm), n=int(len(x)))


def perm_difference(a, b, n_perm: int = N_PERM, seed: int = SEED) -> dict:
    """mean(a) - mean(b) and its one-sided permutation p (a above b), the labels relabeled."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if len(a) == 0 or len(b) == 0:
        return dict(diff=float("nan"), p=float("nan"), n_a=int(len(a)), n_b=int(len(b)))
    obs = float(a.mean() - b.mean())
    pooled = np.concatenate([a, b])
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_perm):
        z = pooled[rng.permutation(len(pooled))]
        if float(z[:len(a)].mean() - z[len(a):].mean()) >= obs - 1e-12:
            hits += 1
    return dict(diff=obs, p=(1 + hits) / (1 + n_perm), n_a=int(len(a)), n_b=int(len(b)))


def man_construct(counts: np.ndarray, totals: np.ndarray) -> dict:
    """One man's construct for the pair in one cell type: truth.py's moments (sigma2 of each gene, the covariance,
    rho = C / sqrt(sigma2_a sigma2_b)); beside them mi_3bin and norm_pearson (reported only)."""
    va = T.biological_log_variance(counts[:, 0], totals)
    vb = T.biological_log_variance(counts[:, 1], totals)
    cov = T.log_covariance(counts[:, 0], counts[:, 1], totals)
    rho = cov / math.sqrt(va * vb) if (np.isfinite(cov) and va > 0 and vb > 0) else float("nan")
    cells = C.PerCell(counts.astype(float), totals.astype(float))
    return dict(var_a=va, var_b=vb, cov=cov, rho=rho, mi_3bin=C.Metric("mi_3bin")(cells),
                norm_pearson=C.Metric("norm_pearson")(cells))


def analyse(dna: pd.DataFrame, dna_summary: dict, cells: pd.DataFrame, donors: pd.DataFrame, say=print,
            n_perm: int = N_PERM) -> dict:
    """The pass (i)-(iii) of plan_w3.md, A.4, with every number."""
    dna = dna.copy()
    prim = dna[dna["primary"]].set_index("individual")
    men_census = donors[donors["sex"] == "male"]["donor_id"].astype(str)
    matched_men = [d for d in men_census if d in prim.index and np.isfinite(prim.loc[d, "mlrr_y"])]
    match_rate = len(matched_men) / len(men_census) if len(men_census) else float("nan")
    # the sex check over the matched samples (both sexes), GEO's gender against the DNA
    both = donors[donors["donor_id"].astype(str).isin(prim.index)]
    sub = prim.loc[[d for d in both["donor_id"].astype(str) if np.isfinite(prim.loc[d, "mlrr_y"])]]
    concord = float(np.mean(sub["male_by_dna"] == (sub["gender"] == "Male"))) if len(sub) else float("nan")
    census_sex = dict(zip(both["donor_id"].astype(str), both["sex"]))
    concord_census = (float(np.mean(sub["male_by_dna"] == np.array([census_sex[d] == "male" for d in sub.index])))
                      if len(sub) else float("nan"))
    dup_sd = dna_summary.get("duplicates_male_sd", float("nan"))
    check_i = dict(match_rate=match_rate, matched_men=len(matched_men), census_men=int(len(men_census)),
                   sex_concordance=concord, sex_concordance_census=concord_census, n_sex_checked=int(len(sub)),
                   duplicates_male_sd=dup_sd, n_duplicate_men=dna_summary.get("n_duplicate_men", 0))
    check_i["passes"] = bool(match_rate >= MATCH_MIN and concord >= SEX_CONCORDANCE_MIN
                             and np.isfinite(dup_sd) and dup_sd <= DUP_SD_MAX)
    say(f"(i) the DNA call: matched {len(matched_men)} of {len(men_census)} Census men ({match_rate:.3f}); sex "
        f"concordance {concord:.4f} over {len(sub)} (with the Census's sex {concord_census:.4f}); duplicates' SD "
        f"{dup_sd:.4f} over {check_i['n_duplicate_men']} men: {'passes' if check_i['passes'] else 'FAILS'}")
    f_of = {d: float(prim.loc[d, "f_dna"]) for d in matched_men}
    cells = cells[cells["donor_id"].astype(str).isin(f_of)].copy()
    cells["donor_id"] = cells["donor_id"].astype(str)
    # the expression call: each man's share of cells (total >= 2,000) without any count of the calling genes
    calling = [g for g in CALLING if g in cells.columns and cells[g].notna().all()]
    deep = cells[cells["raw_sum"] >= EXPR_MIN_TOTAL]
    f_expr = (deep.assign(none=(deep[calling].sum(axis=1) == 0)).groupby("donor_id")["none"].mean()
              if calling else pd.Series(dtype=float))
    common = [d for d in f_expr.index if d in f_of]
    expr = dict(calling_genes=calling, n_men=len(common),
                spearman_with_f_dna=spearman([f_of[d] for d in common], [f_expr[d] for d in common]) if len(common) > 2
                else float("nan"))
    say(f"the expression call (circular, reported): {len(common)} men, Spearman with f_DNA {expr['spearman_with_f_dna']:.3f}")
    per_type, men_rows = {}, []
    for ct in TYPES:
        sub_c = cells[cells["cell_type"] == ct]
        n_by = sub_c.groupby("donor_id").size()
        men = [d for d in n_by.index if n_by[d] >= MIN_CELLS]
        loy = [d for d in men if f_of[d] >= LOY_AT]
        none = [d for d in men if f_of[d] <= NO_LOY_AT]
        det = {}
        for name, grp in (("loy", loy), ("none", none)):
            g = sub_c[sub_c["donor_id"].isin(grp)]
            det[name] = {gene: float((g[gene] > 0).mean()) if len(g) else float("nan") for gene in PAIR}
        rows = []
        for d in men:
            c = sub_c[sub_c["donor_id"] == d]
            k = man_construct(c[list(PAIR)].to_numpy(float), c["raw_sum"].to_numpy(float))
            row = dict(donor_id=d, cell_type=ct, n_cells=int(len(c)), f_dna=f_of[d],
                       group="loy" if d in loy else "none" if d in none else "between", **k)
            rows.append(row)
        men_rows += rows
        tab = pd.DataFrame(rows, columns=["donor_id", "cell_type", "n_cells", "f_dna", "group", "var_a", "var_b",
                                          "cov", "rho", "mi_3bin", "norm_pearson"])
        ok = tab[np.isfinite(tab["rho"].astype(float))]
        dose = (perm_spearman(ok["f_dna"].to_numpy(), ok["rho"].to_numpy(), n_perm) if len(ok) > 2
                else dict(rho=float("nan"), p=float("nan"), n=int(len(ok))))
        groups = perm_difference(ok.loc[ok["group"] == "loy", "rho"].to_numpy(),
                                 ok.loc[ok["group"] == "none", "rho"].to_numpy(), n_perm)
        design = bool(len(loy) >= MIN_GROUP and len(none) >= MIN_GROUP
                      and all(det[g][gene] >= MIN_DETECTION for g in det for gene in PAIR))
        premise = bool(np.isfinite(dose["rho"]) and dose["rho"] > 0 and dose["p"] < ALPHA
                       and np.isfinite(groups["diff"]) and groups["diff"] > 0 and groups["p"] < ALPHA)
        means = {}
        if len(tab):
            for g in ("loy", "none"):
                t = tab[tab["group"] == g]
                means[g] = {m: float(np.nanmean(t[m])) if len(t) and np.isfinite(t[m]).any() else float("nan")
                            for m in ("rho", "cov", "var_a", "var_b", "mi_3bin", "norm_pearson")}
        per_type[ct] = dict(men=len(men), loy=len(loy), none=len(none), between=len(men) - len(loy) - len(none),
                            men_with_rho=int(len(ok)), detection=det, dose_response=dose, groups=groups,
                            group_means=means, design_passes=design, premise_passes=premise,
                            anchor=bool(check_i["passes"] and design and premise))
        say(f"{ct}: men with {MIN_CELLS} cells {len(men)} (LOY {len(loy)}, none {len(none)}); detection "
            + "; ".join(f"{g} " + ", ".join(f"{gene} {det[g][gene]:.3f}" for gene in PAIR) for g in det)
            + f"; dose-response rho {dose['rho']:.3f} (p {dose['p']:.4f}, {dose['n']} men); LOY - none "
            + f"{groups['diff']:.4f} (p {groups['p']:.4f}): design {'passes' if design else 'FAILS'}, premise "
            + f"{'passes' if premise else 'FAILS'} -> {'ANCHOR' if per_type[ct]['anchor'] else 'no anchor'}")
    return dict(check_i=check_i, expression_call=expr, types=per_type, men=men_rows,
                anchors=[ct for ct in TYPES if per_type[ct]["anchor"]])


# --------------------------------------------------------------------------- #
# synthetic inputs (SYNTHETIC: the dry run and the tests)
# --------------------------------------------------------------------------- #
def synthetic_inputs(out_dir: Path, seed: int = 7, n_men: int = 40, n_women: int = 30, cells_per_type: int = 80):
    """A fabricated final report (gzip) and series matrix, and fabricated Census cells: men with planted shares
    of cells without Y (f), women, three individuals genotyped twice (listed, as GEO lists them, without an
    individual id or gender); chromosome 21, MSY (named chr:pos-ref-alt, as the final report names its Y SNPs), PAR
    and X-homologous Y probes; genotypes per individual (a duplicate's the same); in the cells, the Y genes absent
    from a share f of a man's cells."""
    rng = np.random.default_rng(seed)
    out_dir.mkdir(parents=True, exist_ok=True)
    ind = [f"{i}_{i}" for i in range(1, n_men + n_women + 1)]
    gender = ["Male"] * n_men + ["Female"] * n_women
    f_true = np.concatenate([np.where(rng.random(n_men) < 0.4, rng.uniform(0.12, 0.6, n_men),
                                      rng.uniform(0.0, 0.015, n_men)), np.zeros(n_women)])
    sample_ids = [str(i + 1) for i in range(len(ind))] + ["1_2", "2_2", "3_2"]
    sample_ind = ind + [ind[0], ind[1], ind[2]]
    sample_gender = gender + [gender[0], gender[1], gender[2]]
    sample_f = list(f_true) + [f_true[0], f_true[1], f_true[2]]
    snps21 = [f"21:{10_000_000 + 1000 * k}" for k in range(120)]
    msy = [f"Y:{3_000_000 + 50_000 * k}-T-C" for k in range(60)]
    par = [f"Y:{1_000_000 + 10_000 * k}" for k in range(10)]
    xhom = [f"Y:{20_000_000 + 10_000 * k}" for k in range(8)]
    other = [f"1:{100 + k}" for k in range(30)]
    snps = sorted(other + snps21 + msy + par + xhom)
    lines = ["[Header]", "GSGT Version\t2.0.4", "Content\t\tSYNTHETIC.bpm", f"Num SNPs\t{len(snps)}",
             f"Total SNPs\t{len(snps)}", f"Num Samples\t{len(sample_ids)}", f"Total Samples\t{len(sample_ids)}",
             "[Data]", "\t".join(("SNP Name", "Sample Group", "Sample Name", "Sample ID", "Sample Index", "GC Score",
                                   "Theta", "R", "B Allele Freq", "Log R Ratio"))]
    geno = {d: np.random.default_rng([seed, i]).integers(0, 3, len(snps)) for i, d in enumerate(ind)}
    for si, (sid, g, f, d) in enumerate(zip(sample_ids, sample_gender, sample_f, sample_ind)):
        centre = rng.normal(0, 0.03)
        for k, snp in enumerate(snps):
            chrom = snp.split(":")[0]
            baf = {0: 0.02, 1: 0.5, 2: 0.98}[int(geno[d][k])] if chrom != "Y" else (0.02 if geno[d][k] < 2 else 0.98)
            if chrom == "Y" and snp in msy:
                if g == "Male":
                    r = (1 - f) * rng.uniform(0.8, 1.2)
                    lrr = centre + 0.5 * math.log2(max(1 - f, 1e-6)) + rng.normal(0, 0.05)
                else:
                    r, lrr = rng.uniform(0.0, 0.05), centre - 3.5 + rng.normal(0, 0.3)
            elif chrom == "Y":  # PAR and X-homologous: present in both sexes
                r, lrr = rng.uniform(0.8, 1.2), centre + rng.normal(0, 0.05)
            else:
                r, lrr = rng.uniform(0.8, 1.2), centre + rng.normal(0, 0.05)
            lines.append(f"{snp}\t\t\t{sid}\t{si + 1}\t0.80\t0.5\t{r:.3f}\t{baf:.4f}\t{lrr:.4f}")
    with gzip.open(out_dir / "report.txt.gz", "wt") as fh:
        fh.write("\n".join(lines) + "\n")
    q = lambda xs: "\t".join(f'"{x}"' for x in xs)  # noqa: E731
    gsm = [f"GSM{9000000 + i}" for i in range(len(sample_ids))]
    series = ["!Series_title\t\"SYNTHETIC\"", f"!Sample_title\t{q('Blood sample ' + s for s in sample_ids)}",
              f"!Sample_geo_accession\t{q(gsm)}",
              # GEO's rows: an individual id and a gender for the first genotyping; tissue and disease state first
              # for a second genotyping, which carries neither
              f"!Sample_characteristics_ch1\t{q('individual id: ' + d if '_' not in s else 'tissue: Blood' for s, d in zip(sample_ids, sample_ind))}",
              f"!Sample_characteristics_ch1\t{q('gender: ' + g if '_' not in s else 'disease state: none' for s, g in zip(sample_ids, sample_gender))}",
              f"!Sample_characteristics_ch1\t{q('tissue: Blood' if '_' not in s else '' for s in sample_ids)}",
              f"!Sample_description\t{q('Sample ID: ' + s for s in sample_ids)}"]
    with gzip.open(out_dir / "series_matrix.txt.gz", "wt") as fh:
        fh.write("\n".join(series) + "\n")
    # cells: each man's cells of each type; a share f without Y
    rows = []
    jid = 0
    for i, d in enumerate(ind):
        sex = "male" if gender[i] == "Male" else "female"
        for ct in TYPES:
            n = cells_per_type
            tot = rng.integers(2500, 9000, n).astype(float)
            s = tot / tot.mean()
            z = rng.standard_normal((n, 2)) @ np.linalg.cholesky(np.array([[0.25, 0.05], [0.05, 0.2]])).T
            lam = s[:, None] * np.exp(np.log([6.0, 1.5]) + z)
            ypos = rng.random(n) >= f_true[i] if sex == "male" else np.zeros(n, bool)
            pair = rng.poisson(lam) * ypos[:, None]
            calling = rng.poisson(s[:, None] * np.full((n, len(CALLING)), 0.4)) * ypos[:, None]
            for c in range(n):
                rows.append(dict(soma_joinid=jid, donor_id=d, sex=sex, cell_type=ct, raw_sum=float(tot[c]),
                                 development_stage="60-year-old stage",
                                 **{g: float(pair[c, k]) for k, g in enumerate(PAIR)},
                                 **{g: float(calling[c, k]) for k, g in enumerate(CALLING)}))
                jid += 1
    cells = pd.DataFrame(rows)
    donors = (cells.groupby("donor_id").agg(sex=("sex", "first"), cells=("soma_joinid", "size")).reset_index())
    men_cells = cells[cells["sex"] == "male"].reset_index(drop=True)
    men_cells.to_csv(out_dir / "cells.csv.gz", index=False, compression="gzip")
    donors.to_csv(out_dir / "donors.csv", index=False)
    return dict(f_true=dict(zip(ind, f_true.tolist())), gender=dict(zip(ind, gender)))


def _file_opener(path: Path, fail_at: int | None = None):
    """An opener serving a local file by byte ranges, dropping the connection once at `fail_at` (for the tests and
    the dry run)."""
    data = Path(path).read_bytes()
    state = {"failed": fail_at is None}

    class Resp:
        def __init__(self, start):
            self.buf = io.BytesIO(data[start:])
            self.pos = start
            self.headers = {"Content-Length": str(len(data))}

        def read(self, n):
            if not state["failed"] and self.pos + n > fail_at:
                part = self.buf.read(max(fail_at - self.pos, 0))
                self.pos += len(part)
                if part:
                    return part
                state["failed"] = True
                raise ConnectionResetError("a dropped connection (fabricated)")
            block = self.buf.read(n)
            self.pos += len(block)
            return block

        def close(self):
            pass

    return lambda url, offset: Resp(offset)


# --------------------------------------------------------------------------- #
# the command line
# --------------------------------------------------------------------------- #
def _write_dna(res: dict, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    res["samples"].to_csv(out / "samples.tsv", sep="\t", index=False)
    res["probes"].to_csv(out / "probes.tsv", sep="\t", index=False)
    (out / "dna.json").write_text(json.dumps(res["summary"], indent=1, default=float))


def _write_analysis(res: dict, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(res["men"]).to_csv(out / "men.tsv", sep="\t", index=False)
    slim = {k: v for k, v in res.items() if k != "men"}
    (out / "outcome.json").write_text(json.dumps(slim, indent=1, default=float))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("fetch-report")
    a.add_argument("--url", default=REPORT_URL)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("dna")
    a.add_argument("--rows", required=True, type=Path)
    a.add_argument("--series", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("census")
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("analyse")
    a.add_argument("--dna", required=True, type=Path)
    a.add_argument("--census", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("synthetic")
    a.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    if args.cmd == "fetch-report":
        args.out.parent.mkdir(parents=True, exist_ok=True)
        say = log_to(args.out.parent / "fetch.log")
        rec = fetch_report(args.url, args.out, say=say)
        (args.out.parent / "fetch.json").write_text(json.dumps(rec, indent=1))
        say(json.dumps({k: rec[k] for k in ("bytes", "retries", "data_lines", "expected_lines", "kept_lines",
                                            "seconds", "sha256_of_bytes")}))
    elif args.cmd == "dna":
        res = dna_call(read_kept_rows(args.rows), read_series_matrix(args.series))
        _write_dna(res, args.out)
        print(json.dumps({k: v for k, v in res["summary"].items() if k != "duplicates"}, default=float))
    elif args.cmd == "census":
        rec = census_extract(args.out, say=log_to(args.out / "census.log"))
        print(json.dumps(rec))
    elif args.cmd == "analyse":
        args.out.mkdir(parents=True, exist_ok=True)
        say = log_to(args.out / "analyse.log")
        dna = pd.read_csv(args.dna / "samples.tsv", sep="\t", dtype={"sample_id": str, "individual": str})
        summary = json.loads((args.dna / "dna.json").read_text())
        cells = pd.read_csv(args.census / "cells.csv.gz", dtype={"donor_id": str})
        donors = pd.read_csv(args.census / "donors.csv", dtype={"donor_id": str})
        res = analyse(dna, summary, cells, donors, say=say)
        _write_analysis(res, args.out)
        say("anchors:", res["anchors"] or "none")
    elif args.cmd == "synthetic":
        out = args.out
        truth = synthetic_inputs(out / "inputs")
        say = log_to(out / "synthetic.log")
        say("SYNTHETIC: fabricated inputs, nothing real")
        rec = fetch_report("file", out / "kept.tsv.gz",
                           opener=_file_opener(out / "inputs" / "report.txt.gz",
                                               fail_at=(out / "inputs" / "report.txt.gz").stat().st_size // 3),
                           chunk=1 << 14, say=say)
        say(f"fetched {rec['bytes']} bytes with {rec['retries']} resumption(s); kept {rec['kept_lines']} of "
            f"{rec['data_lines']} data lines")
        res = dna_call(read_kept_rows(out / "kept.tsv.gz"), read_series_matrix(out / "inputs" / "series_matrix.txt.gz"))
        _write_dna(res, out / "dna")
        cells = pd.read_csv(out / "inputs" / "cells.csv.gz", dtype={"donor_id": str})
        donors = pd.read_csv(out / "inputs" / "donors.csv", dtype={"donor_id": str})
        ana = analyse(res["samples"], res["summary"], cells, donors, say=say, n_perm=2000)
        _write_analysis(ana, out / "analysis")
        say("anchors:", ana["anchors"] or "none")
        (out / "truth.json").write_text(json.dumps(truth, indent=1))


if __name__ == "__main__":
    main()
