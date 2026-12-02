#!/usr/bin/env python3
"""Pool nesprin-1α2 vs giant junction reads across the hiPSC-CM maturation time course.

Reads each sample's pipeline result (atlas/runs/<SRR>.json -> result.alpha2_unique / giant_unique,
produced by STAR with the α2 GC-AG junction forced via --sjdbFileChrStartEnd), groups by maturation
day (Day 20/30/40/50, triplicate; PRJNA1537832), and computes the pooled α2-share per day.

Question: does the cardiac nesprin-1α2 splice program switch ON as hiPSC-cardiomyocytes mature?
(The human in-vitro test of the α2-as-cardiomyocyte-maturation-marker hypothesis built from zebrafish.)
"""
from __future__ import annotations
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
SHEET = json.loads((HERE / "hipsc_cm_timecourse.json").read_text())
RUNS = HERE / "runs"
DAY_ORDER = ["d20", "d30", "d40", "d50"]


def result_for(srr):
    f = RUNS / f"{srr}.json"
    if not f.exists():
        return None, "no-state"
    st = json.loads(f.read_text())
    if "result" not in st:
        star = st.get("steps", {}).get("star", {})
        return None, f"pending(star={'launched' if star.get('job') else 'no'})"
    return st["result"], "ok"


def main():
    by_day = {d: {"samples": [], "a2": 0, "giant": 0} for d in DAY_ORDER}
    for s in SHEET["samples"]:
        day, srr = s["day"], s["srr"]
        res, status = result_for(srr)
        if res is None:
            by_day[day]["samples"].append({"srr": srr, "rep": s["rep"], "status": status})
            continue
        a2, gi = res["alpha2_unique"], res["giant_unique"]
        by_day[day]["a2"] += a2
        by_day[day]["giant"] += gi
        by_day[day]["samples"].append({"srr": srr, "rep": s["rep"], "alpha2": a2, "giant": gi,
                                        "alpha2_share": res.get("alpha2_share_unique"),
                                        "a2_motif": res.get("alpha2_motif")})
    out_days = {}
    print(f"{'day':<6}{'n':>3}  {'α2':>6} {'giant':>6} {'tot':>6}  α2-share")
    for d in DAY_ORDER:
        b = by_day[d]
        done = [x for x in b["samples"] if "alpha2" in x]
        tot = b["a2"] + b["giant"]
        share = (b["a2"] / tot) if tot else None
        out_days[d] = {"n": len(done), "n_total": len(b["samples"]),
                       "alpha2": b["a2"], "giant": b["giant"], "total": tot,
                       "alpha2_share": share, "samples": b["samples"]}
        ss = f"{share*100:.1f}%" if share is not None else "n/a"
        print(f"{d:<6}{len(done):>3}  {b['a2']:>6} {b['giant']:>6} {tot:>6}  {ss}")

    out = {
        "study": SHEET["study"], "title": SHEET["title"], "species": "human", "assembly": "GRCh38",
        "method": "STAR SJ.out.tab, α2 GC-AG + giant GT-AG junctions forced via --sjdbFileChrStartEnd "
                  "(chr6, SYNE1); α2-share = α2_unique / (α2_unique + giant_unique), pooled per day.",
        "days": out_days,
        "question": "Does nesprin-1α2 (the cardiac/striated SYNE1 isoform) switch on as hiPSC-CMs mature "
                    "(Day 20->50)? Human in-vitro test of the α2 cardiomyocyte-maturation-marker hypothesis.",
    }
    (HERE.parent / "results" / "human_hipsc_alpha2_maturation.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nwrote results/human_hipsc_alpha2_maturation.json")


if __name__ == "__main__":
    main()
