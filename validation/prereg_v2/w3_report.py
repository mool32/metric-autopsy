"""W3's report (validation/prereg_v2/plan_w3.md, "How it runs"): the two results branches read as checked-out
directories, every file checked against its SHA256SUMS, each check's outcome and numbers written to
validation/prereg_v2/w3/report.md and report.json. Every number comes from the runs' own files.

    python -I validation/prereg_v2/w3_report.py --loy DIR --tms DIR --out validation/prereg_v2/w3
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path


def verify(root: Path) -> dict:
    """Every file listed in SHA256SUMS against its hash, and every file present listed."""
    sums = {}
    for line in (root / "SHA256SUMS").read_text().splitlines():
        h, name = line.split(None, 1)
        sums[name.strip().lstrip("*").removeprefix("./")] = h
    bad = []
    for name, h in sums.items():
        got = hashlib.sha256((root / name).read_bytes()).hexdigest()
        if got != h:
            bad.append(name)
    present = sorted(str(p.relative_to(root)) for p in root.rglob("*")
                     if p.is_file() and p.name != "SHA256SUMS" and ".git" not in p.parts)
    unlisted = [p for p in present if p not in sums]
    return dict(files=len(sums), mismatched=bad, unlisted=unlisted, ok=not bad and not unlisted)


def fmt(x, nd=3):
    if x is None:
        return "-"
    if isinstance(x, float):
        return "nan" if x != x else f"{x:.{nd}f}"
    return str(x)


def loy_section(root: Path) -> tuple[list, dict]:
    o = json.loads((root / "analysis" / "outcome.json").read_text())
    dna = json.loads((root / "dna" / "dna.json").read_text())
    fetch = json.loads((root / "fetch.json").read_text())
    ci = o["check_i"]
    lines = ["## A. Loss of Y in OneK1K, called from DNA", "",
             f"- The final report: {fetch['bytes']:,} bytes read ({fetch['retries']} resumption(s)), "
             f"{fetch['data_lines']:,} data lines (the header's {fetch['expected_lines']:,}), {fetch['kept_lines']:,} "
             f"rows of Y and chromosome 21 kept; its SHA256 {fetch['sha256_of_bytes']}.",
             f"- The DNA call: {dna['n_samples']} samples ({dna['n_primary']} primary); MSY probes {dna['n_msy_probes']}, "
             f"kept as Y-specific {dna['n_kept_probes']}.",
             f"- (i) the call usable: matched {ci['matched_men']} of {ci['census_men']} Census men "
             f"({fmt(ci['match_rate'])}, at least 0.95); sex concordance {fmt(ci['sex_concordance'], 4)} over "
             f"{ci['n_sex_checked']} (at least 0.99; with the Census's sex {fmt(ci['sex_concordance_census'], 4)}); "
             f"the duplicated men's SD of mLRR-Y {fmt(ci['duplicates_male_sd'], 4)} over {ci['n_duplicate_men']} "
             f"(at most 0.05): **{'passes' if ci['passes'] else 'fails'}**.",
             f"- The expression call (circular, reported): Spearman with f_DNA "
             f"{fmt(o['expression_call']['spearman_with_f_dna'])} over {o['expression_call']['n_men']} men.", "",
             "| Cell type | men (50 cells) | LOY | none | detection LOY (RPS4Y1, DDX3Y) | detection none | "
             "dose-response ρ (p) | LOY − none ρ (p) | design | premise | anchor |",
             "|---|---|---|---|---|---|---|---|---|---|---|"]
    for ct, t in o["types"].items():
        det = t["detection"]
        lines.append(f"| {ct} | {t['men']} | {t['loy']} | {t['none']} | "
                     f"{fmt(det['loy'].get('RPS4Y1'))}, {fmt(det['loy'].get('DDX3Y'))} | "
                     f"{fmt(det['none'].get('RPS4Y1'))}, {fmt(det['none'].get('DDX3Y'))} | "
                     f"{fmt(t['dose_response']['rho'])} ({fmt(t['dose_response']['p'], 4)}) | "
                     f"{fmt(t['groups']['diff'], 4)} ({fmt(t['groups']['p'], 4)}) | "
                     f"{'passes' if t['design_passes'] else 'fails'} | {'passes' if t['premise_passes'] else 'fails'} | "
                     f"**{'yes' if t['anchor'] else 'no'}** |")
    lines += ["", f"**Anchors:** {', '.join(o['anchors']) if o['anchors'] else 'none'}.", ""]
    return lines, dict(check_i=ci, anchors=o["anchors"], types=o["types"], expression_call=o["expression_call"],
                       fetch={k: fetch[k] for k in ("bytes", "retries", "data_lines", "expected_lines", "kept_lines",
                                                     "sha256_of_bytes")}, dna=dna)


def tms_section(root: Path) -> tuple[list, dict]:
    o = json.loads((root / "analysis" / "outcome.json").read_text())
    c = json.loads((root / "census" / "census.json").read_text())
    ages_facs, ages_droplet = o["ages"].get("Smart-seq2"), o["ages"].get("10x 3' v2")
    lines = ["## B. The Tabula Muris Senis mice measured by FACS and by droplet", "",
             f"- The Census {c['release']}: {c['datasets']} datasets of the collection, {c['primary_cells']:,} primary "
             f"cells (metadata only).",
             f"- Mice: FACS {o['mice_facs']} (ages {ages_facs}), droplet {o['mice_droplet']} (ages {ages_droplet}); "
             f"shared {o['shared']}, with a (tissue, cell type) of 50 cells under each method {o['shared_qualifying']}.",
             f"- Ids not parsed {len(o['unparsed'])}; ids naming several animals {len(o['composite'])}; parsed age or "
             f"sex disagreeing with the stage or the sex {len(o['mismatched'])}.",
             f"- Groups (shared, qualifying mice): " + "; ".join(f"{g} {len(ms)}" for g, ms in o["groups"].items()),
             f"- **The pass (3 shared mice within one age or within 18 to 30 months): "
             f"{'passes' if o['passes'] else 'fails'}**" + (f" ({', '.join(o['passing_groups'])})." if o["passes"] else "."),
             ""]
    return lines, dict(outcome={k: o[k] for k in ("mice_facs", "mice_droplet", "shared", "shared_qualifying", "groups",
                                                  "passing_groups", "passes", "ages")},
                       unparsed=o["unparsed"], composite=o["composite"], mismatched=o["mismatched"], census=c)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--loy", type=Path)
    ap.add_argument("--tms", type=Path)
    ap.add_argument("--heads", default="", help="the branches' commits, for the record")
    ap.add_argument("--out", required=True, type=Path)
    args = ap.parse_args(argv)
    args.out.mkdir(parents=True, exist_ok=True)
    md = ["# W3: T3's checks — the report (`plan_w3.md`)", "",
          "Every number below is read by `w3_report.py` from the runs' results branches, each file checked against "
          "its SHA256SUMS. Exploratory: the outcome decides only whether T3 has the anchor (D10).", ""]
    if args.heads:
        md += [f"Results: {args.heads}.", ""]
    rec = {}
    for name, root, section in (("loy", args.loy, loy_section), ("tms", args.tms, tms_section)):
        if root is None:
            continue
        v = verify(root)
        if not v["ok"]:
            raise SystemExit(f"{name}: the files do not match their SHA256SUMS: {v}")
        lines, data = section(root)
        md += lines
        rec[name] = dict(verified=v, **data)
    (args.out / "report.md").write_text("\n".join(md) + "\n")
    (args.out / "report.json").write_text(json.dumps(rec, indent=1, default=str))
    print("\n".join(md))


if __name__ == "__main__":
    main()
