#!/usr/bin/env python3
"""Pool akap6 mAKAPα vs mAKAPβ usage across the hiPSC-CM maturation time course.

Downloads each run's STAR SJ.out.tab (the same alignments used for nesprin-α2) and extracts the
human AKAP6 α-marker (exon3->exon4, α-only) and shared (exon4->exon5) junctions; β = total − α,
pooled per maturation day. Question: does the muscle/heart isoform mAKAPβ — the nesprin-1α partner
— switch on as hiPSC-cardiomyocytes mature, alongside nesprin-α2?
"""
from __future__ import annotations
import json, sys, importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from galaxy_client import GX  # noqa: E402
_spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pl)

SHEET = json.loads((HERE / "hipsc_cm_timecourse.json").read_text())
RUNS = HERE / "runs"
DAY_ORDER = ["d20", "d30", "d40", "d50"]


def sj_akap6(gx, srr):
    st = json.loads((RUNS / f"{srr}.json").read_text())
    star = st.get("steps", {}).get("star", {})
    sj = star.get("sj_id")
    if not sj or gx.gi.jobs.show_job(star["job"]).get("state") != "ok":
        return None
    raw = gx.gi.datasets.download_dataset(sj)
    txt = raw.decode("utf-8", "replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
    return pl.extract_akap6(txt, "human")


def main():
    gx = GX()
    by_day = {d: {"samples": [], "a": 0, "tot": 0, "aqc": 0} for d in DAY_ORDER}
    for s in SHEET["samples"]:
        day, srr = s["day"], s["srr"]
        r = sj_akap6(gx, srr)
        if r is None:
            by_day[day]["samples"].append({"srr": srr, "rep": s["rep"], "status": "pending"})
            continue
        by_day[day]["a"] += r["alpha_marker"]; by_day[day]["tot"] += r["total"]
        by_day[day]["aqc"] += (r["alpha_marker_qc"] or 0)
        by_day[day]["samples"].append({"srr": srr, "rep": s["rep"], "alpha": r["alpha_marker"],
                                       "total": r["total"], "beta": r["beta"], "alpha_qc": r["alpha_marker_qc"]})
    days = {}
    print(f"{'day':<6}{'n':>3}  {'α':>6} {'β':>6} {'tot':>6}  α-share  (α_qc)")
    for d in DAY_ORDER:
        b = by_day[d]; done = [x for x in b["samples"] if "alpha" in x]
        beta = max(b["tot"] - b["a"], 0)
        share = (b["a"] / b["tot"]) if b["tot"] else None
        days[d] = {"n": len(done), "alpha": b["a"], "beta": beta, "total": b["tot"],
                   "alpha_qc": b["aqc"], "alpha_share": share,
                   "beta_share": (beta / b["tot"] if b["tot"] else None), "samples": b["samples"]}
        ss = f"{share*100:.0f}%" if share is not None else "n/a"
        print(f"{d:<6}{len(done):>3}  {b['a']:>6} {beta:>6} {b['tot']:>6}  {ss:>6}   ({b['aqc']})")
    out = {"study": SHEET["study"], "title": SHEET["title"], "species": "human", "assembly": "GRCh38",
           "method": "AKAP6 α-marker exon3->exon4 (α-only) vs shared exon4->exon5 from STAR SJ.out.tab "
                     "(chr14, GT-AG canonical); β = total − α, pooled per maturation day.",
           "days": days,
           "question": "Does mAKAPβ (muscle/heart isoform, the nesprin-1α partner) switch on as "
                       "hiPSC-CMs mature (Day 20->50), alongside nesprin-α2?"}
    (HERE.parent / "results" / "human_hipsc_akap6_maturation.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nwrote results/human_hipsc_akap6_maturation.json")


if __name__ == "__main__":
    main()
