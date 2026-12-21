"""W3, check B: the Tabula Muris Senis mice measured by FACS and by droplet (validation/prereg_v2/plan_w3.md, B).
Metadata only: no count is read.

Subcommands:
  census     the TMS collection's datasets in the CELLxGENE Census (release 2025-11-08) and their primary cells' obs
             (dataset_id, assay, donor_id, development_stage, sex, tissue, cell_type), counted by mouse, tissue and
             cell type
  analyse    each donor id parsed (age_number_sex or age-sex-number; ids naming several animals split and flagged),
             checked against development_stage and sex; the mice shared by Smart-seq2 (FACS) and 10x 3' v2
             (droplet); per shared mouse, its (tissue, cell type) cells under each; the pass
  synthetic  the whole path on a fabricated obs (SYNTHETIC: the dry run)

Never imports the engine: pandas and the standard library.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

RELEASE = "2025-11-08"
COLLECTION = "0b9d8a04-bb9d-44da-aa27-705bb65b54eb"
FACS, DROPLET = "Smart-seq2", "10x 3' v2"
MIN_CELLS, MIN_SHARED = 50, 3
LATER = (18, 30)
OBS_COLUMNS = ["dataset_id", "assay", "donor_id", "development_stage", "sex", "tissue", "cell_type"]
ID_PATTERNS = (re.compile(r"^(\d+)[_-](\d+)[_-]([MF])$"), re.compile(r"^(\d+)[_-]([MF])[_-](\d+)$"))
STAGE = re.compile(r"^(\d+)[ -]month-old stage( and over)?$")


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def parse_id(donor_id: str) -> list:
    """The animals a donor id names: [(age in months, number, sex), ...]; [] where it cannot be parsed. An id
    naming several animals ('/' or ',') gives each."""
    out = []
    for part in re.split(r"[/,]", str(donor_id)):
        part = part.strip()
        m = ID_PATTERNS[0].match(part)
        if m:
            out.append((int(m.group(1)), int(m.group(2)), m.group(3)))
            continue
        m = ID_PATTERNS[1].match(part)
        if m:
            out.append((int(m.group(1)), int(m.group(3)), m.group(2)))
            continue
        return []
    return out


def stage_agrees(age: int, stage: str) -> bool | None:
    """Whether a parsed age agrees with development_stage ('18 month-old stage'; '20 month-old stage and over'
    for 20 months and more); None where the stage is not of that form."""
    m = STAGE.match(str(stage).strip())
    if not m:
        return None
    months = int(m.group(1))
    return age >= months if m.group(2) else age == months


def census_obs(out_dir: Path, say=print) -> dict:
    import cellxgene_census
    out_dir.mkdir(parents=True, exist_ok=True)
    census = cellxgene_census.open_soma(census_version=RELEASE)
    try:
        ds = census["census_info"]["datasets"].read().concat().to_pandas()
        tms = ds[ds["collection_id"] == COLLECTION]
        if tms.empty:
            raise RuntimeError(f"no dataset of the collection {COLLECTION} in the Census {RELEASE}")
        ids = sorted(tms["dataset_id"])
        flt = "dataset_id in [" + ", ".join(repr(i) for i in ids) + "] and is_primary_data == True"
        obs = (census["census_data"]["mus_musculus"].obs.read(value_filter=flt, column_names=OBS_COLUMNS)
               .concat().to_pandas())
    finally:
        census.close()
    counts = obs.groupby(OBS_COLUMNS, observed=True).size().reset_index(name="cells")
    counts.to_csv(out_dir / "obs_counts.csv", index=False)
    tms[["dataset_id", "dataset_title", "collection_doi", "dataset_total_cell_count"]].to_csv(
        out_dir / "datasets.csv", index=False)
    rec = dict(release=RELEASE, collection=COLLECTION, datasets=len(ids), primary_cells=int(len(obs)),
               obs_counts_sha256=sha256(out_dir / "obs_counts.csv"))
    (out_dir / "census.json").write_text(json.dumps(rec, indent=1))
    say(json.dumps(rec))
    return rec


def analyse(counts: pd.DataFrame, say=print) -> dict:
    """plan_w3.md, B.2-B.4, on the counts of primary cells by dataset, assay, donor, stage, sex, tissue and type."""
    counts = counts.copy()
    donors = counts.groupby(["assay", "donor_id"]).agg(stage=("development_stage", lambda x: sorted(set(x))),
                                                       sex=("sex", lambda x: sorted(set(x))),
                                                       cells=("cells", "sum")).reset_index()
    rows, unparsed, mismatched, composite = [], [], [], []
    for r in donors.itertuples(index=False):
        animals = parse_id(r.donor_id)
        if not animals:
            unparsed.append(dict(assay=r.assay, donor_id=r.donor_id))
            continue
        if len(animals) > 1:
            composite.append(dict(assay=r.assay, donor_id=r.donor_id, animals=animals))
        for age, number, sex in animals:
            sex_field = {"male": "M", "female": "F"}
            agrees = [stage_agrees(age, s) for s in r.stage]
            sexes = [sex_field.get(s) for s in r.sex]
            if any(a is False for a in agrees) or any(x is not None and x != sex for x in sexes):
                mismatched.append(dict(assay=r.assay, donor_id=r.donor_id, parsed=[age, number, sex],
                                       stage=r.stage, sex=r.sex))
            rows.append(dict(assay=r.assay, donor_id=r.donor_id, age=age, number=number, sex=sex,
                             composite=len(animals) > 1, cells=int(r.cells)))
    mice = pd.DataFrame(rows)
    by_assay = {a: set(map(tuple, mice.loc[mice["assay"] == a, ["age", "number", "sex"]].to_numpy().tolist()))
                for a in (FACS, DROPLET)} if len(mice) else {FACS: set(), DROPLET: set()}
    shared = sorted(by_assay[FACS] & by_assay[DROPLET])
    say(f"mice: FACS {len(by_assay[FACS])}, droplet {len(by_assay[DROPLET])}, shared {len(shared)}; unparsed ids "
        f"{len(unparsed)}, composite {len(composite)}, mismatched with stage or sex {len(mismatched)}")
    detail = []
    for age, number, sex in shared:
        ids = {a: sorted(mice.loc[(mice["assay"] == a) & (mice["age"] == age) & (mice["number"] == number)
                                  & (mice["sex"] == sex), "donor_id"]) for a in (FACS, DROPLET)}
        per = {}
        for a in (FACS, DROPLET):
            c = counts[(counts["assay"] == a) & counts["donor_id"].isin(ids[a])]
            per[a] = c.groupby(["tissue", "cell_type"])["cells"].sum()
        common = sorted(set(per[FACS].index) & set(per[DROPLET].index))
        good = [dict(tissue=t, cell_type=ct, facs=int(per[FACS][(t, ct)]), droplet=int(per[DROPLET][(t, ct)]))
                for t, ct in common if per[FACS][(t, ct)] >= MIN_CELLS and per[DROPLET][(t, ct)] >= MIN_CELLS]
        detail.append(dict(age=age, number=number, sex=sex, ids=ids, common_tissue_types=len(common),
                           qualifying=good))
    qualifying = [d for d in detail if d["qualifying"]]
    by_age = {}
    for d in qualifying:
        by_age.setdefault(d["age"], []).append(f"{d['age']}_{d['number']}_{d['sex']}")
    later = [m for age, ms in by_age.items() if LATER[0] <= age <= LATER[1] for m in ms]
    groups = {f"{age} months": ms for age, ms in sorted(by_age.items())}
    groups[f"{LATER[0]} to {LATER[1]} months"] = later
    passing = {g: ms for g, ms in groups.items() if len(ms) >= MIN_SHARED}
    outcome = dict(mice_facs=len(by_assay[FACS]), mice_droplet=len(by_assay[DROPLET]), shared=len(shared),
                   shared_qualifying=len(qualifying), groups=groups, passing_groups=sorted(passing),
                   passes=bool(passing), unparsed=unparsed, composite=composite, mismatched=mismatched,
                   detail=detail,
                   ages={a: sorted({int(x) for x in mice.loc[mice["assay"] == a, "age"]}) for a in (FACS, DROPLET)}
                   if len(mice) else {})
    say(f"shared mice with a (tissue, cell type) of {MIN_CELLS} cells under each method: {len(qualifying)}; groups "
        f"{ {g: len(ms) for g, ms in groups.items()} }: {'passes' if passing else 'FAILS'} "
        f"({', '.join(sorted(passing)) or 'no group of ' + str(MIN_SHARED)})")
    return dict(outcome=outcome, mice=mice)


def synthetic_counts() -> pd.DataFrame:
    """A fabricated obs count table (SYNTHETIC): FACS ids written age_number_sex, droplet ids age-sex-number for
    some mice; three 24-month mice shared, one composite FACS id, one id unparsable, one stage mismatch."""
    rows = []

    def add(assay, donor, stage, sex, tissue, ct, n):
        rows.append(dict(dataset_id="d-" + assay, assay=assay, donor_id=donor, development_stage=stage, sex=sex,
                         tissue=tissue, cell_type=ct, cells=n))
    for num in (58, 59, 60):
        add(FACS, f"24_{num}_M", "20 month-old stage and over", "male", "lung", "type II pneumocyte", 120)
        add(DROPLET, f"24-M-{num}", "20 month-old stage and over", "male", "lung", "type II pneumocyte", 300)
    add(FACS, "3_10_M/3_11_M", "3 month-old stage", "male", "heart", "fibroblast", 63)
    add(DROPLET, "3-M-8", "3 month-old stage", "male", "heart", "fibroblast", 200)
    add(DROPLET, "18-F-51", "18 month-old stage", "female", "lung", "B cell", 30)
    add(FACS, "18_51_F", "18 month-old stage", "female", "lung", "B cell", 40)
    add(FACS, "mouse X", "18 month-old stage", "female", "lung", "B cell", 40)
    add(DROPLET, "21-F-55", "3 month-old stage", "female", "lung", "B cell", 80)
    return pd.DataFrame(rows)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("census")
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("analyse")
    a.add_argument("--counts", required=True, type=Path)
    a.add_argument("--out", required=True, type=Path)
    a = sub.add_parser("synthetic")
    a.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    if args.cmd == "census":
        census_obs(args.out)
        return
    args.out.mkdir(parents=True, exist_ok=True)
    lines = []

    def say(*parts):
        line = " ".join(str(p) for p in parts)
        print(line, flush=True)
        lines.append(line)
    if args.cmd == "synthetic":
        say("SYNTHETIC: a fabricated obs, nothing real")
        counts = synthetic_counts()
    else:
        counts = pd.read_csv(args.counts)
    res = analyse(counts, say=say)
    res["mice"].to_csv(args.out / "mice.tsv", sep="\t", index=False)
    (args.out / "outcome.json").write_text(json.dumps(res["outcome"], indent=1, default=str))
    (args.out / "tms.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
