#!/usr/bin/env python3
"""Level B: the runs' report (`plan_runs.md`, section 4), from the results of `runs.py` — written before any run.

    python -I validation/level_b/runs_report.py --results DIR --out DIR

DIR holds one sub-directory per dataset (its `results.json`) and `controls/results.json`. Reported: per claim and
dataset (a), (b) and (d); 12.3's two counts (the test over donors does not support or cannot run; the check of
origin, S5's, from the list); the first question (per paper, whether (d) changes (b)'s call on more than half of its
claims on their primary datasets; the share of papers so changed — 7 papers, fewer than the 20 the threshold needs:
reported, not judged); the controls' exchange (r, l, r1, pi*_real with intervals over the control datasets; pi is not
estimable, no independent verdict having been found).
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent / "prereg_v2"))
import exchange as E  # noqa: E402

SEED = 20261129
THRESHOLD, MIN_PAPERS = 0.20, 20   # real_claims.md, "The runs": the first question's rule


def _json(p: Path):
    return json.loads(Path(p).read_text())


def gather(results: Path) -> tuple[list, list]:
    rows, ctl = [], []
    for d in sorted(results.iterdir()):
        f = d / "results.json"
        if not f.exists():
            continue
        (ctl if d.name.startswith("controls") else rows).extend(_json(f)["results"])  # controls, or controls_<id> (J35)
    return rows, ctl


def changed(row: dict) -> bool | None:
    """Whether (d)'s call differs from (b)'s on one claim and dataset; None where either is missing."""
    b, d = (row.get("b") or {}).get("call"), (row.get("d") or {}).get("call")
    if b is None or d is None:
        return None
    return b != d


def report(results: Path, claims: Path, list_json: Path | None = None) -> dict:
    table = _json(claims)
    rows, ctl = gather(results)
    by = {(r.get("claim"), r.get("dataset")): r for r in rows}
    claims_out, papers = [], {}
    for c in table["claims"]:
        prim = by.get((c["claim"], c["primary"]))
        others = [by[(c["claim"], n)] for n in c["datasets"] if n != c["primary"] and (c["claim"], n) in by]
        b = (prim or {}).get("b") or {}
        concl = b.get("conclusion") if prim and not prim.get("error") else "not run (failed)"
        ch = changed(prim) if prim and not prim.get("error") else None
        claims_out.append(dict(claim=c["claim"], rid=c["rid"], kind=c["kind"], one_pass=c["one_pass"],
                               primary=c["primary"], a=(prim or {}).get("a"), b=b, d=(prim or {}).get("d"),
                               b_conclusion=concl, changed=ch, flag=(prim or {}).get("flag"),
                               error=(prim or {}).get("error"), others=others))
        papers.setdefault(c["rid"], []).append(ch)
    first = {}
    for rid, chs in papers.items():
        known = [x for x in chs if x is not None]
        first[rid] = dict(claims=len(chs), compared=len(known), changed=int(sum(known)),
                          paper_changed=bool(known) and sum(known) > len(chs) / 2)
    n_changed = sum(v["paper_changed"] for v in first.values())
    n_papers = len(first)
    not_support = [x for x in claims_out if x["b_conclusion"] != "supports"]
    count_b = dict(claims=len(not_support) + len(table["not_run"]),
                   of=len(claims_out) + len(table["not_run"]),
                   reasons={k: sum(1 for x in not_support if x["b_conclusion"] == k)
                            for k in sorted({x["b_conclusion"] for x in not_support})} | (
                       {"not run (J33)": len(table["not_run"])} if table["not_run"] else {}),
                   papers=sorted({x["rid"] for x in not_support} | {n["claim"].split(":")[0] for n in table["not_run"]}))
    origin = None
    if list_json and Path(list_json).exists():
        L = _json(list_json)
        origin = dict(every=L["origin_fails"]["every"], some=L["origin_fails"]["some"],
                      source_not_named=L["source_not_named"]["every"], genes_missing=L["genes_missing"]["every"])
    exch = controls_exchange(ctl)
    exch_resolved = controls_exchange(ctl, resolved=True)
    tally = lambda xs: dict(sorted(Counter(xs).items()))  # noqa: E731
    run_ok = [x for x in claims_out if not x.get("error")]
    neg = [r for r in ctl if not r.get("error") and r.get("truth") == "null"]
    summary = dict(claims_run=len(claims_out),
                   d_verdicts=tally(str((x["d"] or {}).get("verdict", "-")).split(" — ")[0] for x in run_ok),
                   a_calls=tally((x["a"] or {}).get("call", "-") for x in run_ok),
                   b_calls=tally((x["b"] or {}).get("call", "-") for x in run_ok),
                   b_conclusions=tally(x["b_conclusion"] for x in run_ok),
                   a_effect_b_not=[x["claim"] for x in run_ok if (x["a"] or {}).get("call") == "effect"
                                   and x["b_conclusion"] != "supports"],
                   negatives_effect_b=sum(r["b"]["call"] in ("effect", "against") for r in neg),
                   negatives_effect_d=sum(r["d"]["call"] in ("effect", "against") for r in neg),
                   negatives_effect_d_resolved=sum(resolved_call(r["d"]) in ("effect", "against") for r in neg),
                   judgment_held_claims=[x["claim"] for x in run_ok if (x["d"] or {}).get("cause") == "judgment_pending"],
                   judgment_held_controls=[r.get("claim") for r in ctl if not r.get("error")
                                           and (r.get("d") or {}).get("cause") == "judgment_pending"],
                   negatives=len(neg))
    return dict(plan="validation/level_b/plan_runs.md", summary=summary, claims=claims_out, not_run=table["not_run"],
                count_b=count_b, count_origin=origin,
                first_question=dict(papers=n_papers, changed=n_changed,
                                    share=(n_changed / n_papers) if n_papers else None, threshold=THRESHOLD,
                                    min_papers=MIN_PAPERS, judged=n_papers >= MIN_PAPERS, per_paper=first),
                controls=exch, controls_resolved=exch_resolved, controls_rows=ctl,
                pi="not estimable: no independent verdict was found (S4)")


def resolved_call(d: dict | None) -> str:
    """(d)'s call with the judgment gates resolved (``judgment_pending`` False, as validation v1's panel ran the
    engine; runs.py left them pending, the engine's default): a detected effect held at INCONCLUSIVE by that default
    alone (cause ``judgment_pending``) is SUPPORTED's call, "effect"; every other call as run (J38)."""
    d = d or {}
    if d.get("cause") == "judgment_pending":
        return "effect"
    return d.get("call") if d.get("call") in E.CALLS else "none"


def controls_exchange(ctl: list, resolved: bool = False) -> dict:
    """r, l, r1 and pi*_real of (d) against (b) on the controls (`exchange.exchange`): a negative control's truth is
    null, the positive's an effect above the SESOI; every metric taken as at risk (a real control's metric cannot be
    judged apart). `resolved`: (d)'s calls with the judgment gates resolved (`resolved_call`)."""
    ok = [r for r in ctl if not r.get("error") and (r.get("b") or {}).get("call") and (r.get("d") or {}).get("call")]
    failed = [r.get("claim") for r in ctl if r not in ok]
    if not ok:
        return dict(rows=0, failed=failed, note="no control ran")
    truths = [E.Truth("null", True) if r["truth"] == "null" else E.Truth("effect", True, big=True) for r in ok]
    if not any(t.data == "effect" for t in truths) or not any(t.data == "null" for t in truths):
        return dict(rows=len(ok), failed=failed, note="the exchange needs negative and positive controls")
    calls_b = [r["b"]["call"] if r["b"]["call"] in E.CALLS else "none" for r in ok]
    calls_d = [resolved_call(r["d"]) if resolved else (r["d"]["call"] if r["d"]["call"] in E.CALLS else "none")
               for r in ok]
    res = E.exchange(calls_b, calls_d, truths, [r["dataset"] for r in ok], rng=np.random.default_rng(SEED))
    return dict(res, rows=len(ok), failed=failed,
                wrong_b=sum(E.wrong(c, t) for c, t in zip(calls_b, truths)),
                wrong_d=sum(E.wrong(c, t) for c, t in zip(calls_d, truths)))


def markdown(R: dict) -> str:
    fq = R["first_question"]
    out = ["# Level B: the runs on the engine of 5a89f98 — the report (`plan_runs.md`)", "",
           "**Nothing here is validated outside validation v1's scope.** Every number is read by `runs_report.py` "
           "from the runs' results.", "", "## The claims, on their primary datasets", "",
           "| Claim | Kind | (a) cells | (b) donors | (d) engine | changed | flags |", "|---|---|---|---|---|---|---|"]
    for c in R["claims"]:
        a = c["a"] or {}
        d = c["d"] or {}
        flags = "; ".join(x for x in [c.get("flag"), "one pass" if c["one_pass"] else None, c.get("error")] if x)
        out.append(f"| {c['claim']} | {c['kind']} | {a.get('call', '-')} | {(c['b'] or {}).get('call', '-')} "
                   f"({c['b_conclusion']}) | {d.get('verdict', '-')} ({d.get('cause', '-')}) | "
                   f"{'-' if c['changed'] is None else ('yes' if c['changed'] else 'no')} | {flags or '-'} |")
    for n in R["not_run"]:
        out.append(f"| {n['claim']} | - | - | - | not run | - | {n['why']} |")
    out += ["", "## Every claim on every dataset, with its numbers", "",
            "| Claim | Dataset | (a) cells: call, est, p | (b) donors: call, est, measured/replicates, tier | "
            "(d) engine: verdict (cause), SESOI in the metric's units | flags |", "|---|---|---|---|---|---|"]
    for c in R["claims"]:
        rows = ([dict(dataset=c["primary"], a=c["a"], b=c["b"], d=c["d"], flag=c.get("flag"), primary=True)]
                + [dict(o, primary=False) for o in c["others"]])
        for r in rows:
            a, b, d = r.get("a") or {}, r.get("b") or {}, r.get("d") or {}
            num = lambda v: "-" if v is None else f"{v:.3g}"  # noqa: E731
            n_rep = (b.get("measured", 0) or 0) + (b.get("unmeasured", 0) or 0)
            out.append(f"| {c['claim']} | {r['dataset']}{' (primary)' if r['primary'] else ''} | {a.get('call', '-')}, "
                       f"{num(a.get('est'))}, {num(a.get('p'))} | {b.get('call', '-')}, {num(b.get('est'))}, "
                       f"{b.get('measured', '-')}/{n_rep}, {b.get('tier', '-')} | {str(d.get('verdict', '-')).split(' — ')[0]} "
                       f"({d.get('cause', '-')}), {num(d.get('effective_sesoi_raw'))} | {r.get('flag') or '-'} |")
    sm = R.get("summary") or {}
    if sm:
        out += ["", "## In numbers", "",
                f"- claims run {sm['claims_run']}; (d) {', '.join(f'{k} {v}' for k, v in sm['d_verdicts'].items())}",
                f"- (a) over cells: {', '.join(f'{k} {v}' for k, v in sm['a_calls'].items())}; (b) over donors: "
                + ", ".join(f"{k} {v}" for k, v in sm["b_calls"].items())
                + f" ({', '.join(f'{k} {v}' for k, v in sm['b_conclusions'].items())})",
                f"- (a) finds the claimed change where (b) does not support it: {len(sm['a_effect_b_not'])} claims "
                f"({', '.join(sm['a_effect_b_not']) or 'none'})",
                f"- the negative controls: an effect claimed by (b) on {sm['negatives_effect_b']} of {sm['negatives']}, "
                f"by (d) on {sm['negatives_effect_d']}"]
        if "negatives_effect_d_resolved" in sm:
            out += [f"- **the judgment gates:** runs.py left them pending (the engine's default; validation v1 resolved "
                    f"them): a detected effect is then INCONCLUSIVE (judgment_pending), not SUPPORTED — on "
                    f"{len(sm['judgment_held_claims'])} claims and {len(sm['judgment_held_controls'])} controls; with "
                    f"them resolved (d) claims an effect on {sm['negatives_effect_d_resolved']} of {sm['negatives']} "
                    f"negative controls (J38)"]
    cb = R["count_b"]
    out += ["", "## 12.3's two counts", "",
            f"- **The test over donors does not support the claim or cannot run:** {cb['claims']} of {cb['of']} "
            f"claims ({', '.join(f'{k} {v}' for k, v in cb['reasons'].items())}); papers: {', '.join(cb['papers']) or 'none'}"]
    if R["count_origin"]:
        o = R["count_origin"]
        out.append(f"- **The check of origin (S5):** fails on every dataset {len(o['every'])} claims; on some "
                   f"{len(o['some'])} ({', '.join(o['some']) or 'none'})")
    out += ["", "## The first question", "",
            f"- papers where (d) changes (b)'s call on more than half of their claims: {fq['changed']} of {fq['papers']}"
            f" (share {fq['share']:.2f})" if fq["share"] is not None else "- no paper compared",
            f"- {'judged' if fq['judged'] else 'not judged'}: the rule (threshold {fq['threshold']}) needs at least "
            f"{fq['min_papers']} papers"]
    for rid, v in fq["per_paper"].items():
        out.append(f"  - {rid}: changed on {v['changed']} of {v['compared']} compared claims ({v['claims']} run)")
    ex = R["controls"]
    out += ["", "## The controls' exchange", ""]
    if "pi_star" in ex:
        out.append(f"- r {ex['r']:.3f}, r1 {ex['r1']:.3f}, l {ex['l']:.3f}; pi*_real {ex['pi_star']:.3f} "
                   f"(intervals over cards {ex['ci_cards']}, over the {ex['clusters']} control datasets {ex['ci_clusters']})")
        out.append(f"- false conclusions: (b) {ex['wrong_b']}, (d) {ex['wrong_d']} of {ex['rows']} control claims")
        er = R.get("controls_resolved") or {}
        if "pi_star" in er:
            out.append(f"- **with the judgment gates resolved** (as validation v1 ran the engine; J38): r {er['r']:.3f}, "
                       f"r1 {er['r1']:.3f}, l {er['l']:.3f}; pi*_real {er['pi_star']:.3f}; false conclusions: (b) "
                       f"{er['wrong_b']}, (d) {er['wrong_d']} of {er['rows']} control claims")
    else:
        out.append(f"- {ex.get('note')}")
    out += [f"- pi: {R['pi']}", ""]
    return "\n".join(out) + "\n"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--results", type=Path, required=True)
    ap.add_argument("--claims", type=Path, default=HERE / "runs_claims.json")
    ap.add_argument("--list", type=Path, default=HERE / "amendment1" / "list" / "list.json")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    R = report(a.results, a.claims, a.list)
    a.out.mkdir(parents=True, exist_ok=True)
    (a.out / "report.json").write_text(json.dumps(R, indent=1, default=str) + "\n")
    (a.out / "report.md").write_text(markdown(R))
    print(markdown(R))
    return 0


if __name__ == "__main__":
    sys.exit(main())
