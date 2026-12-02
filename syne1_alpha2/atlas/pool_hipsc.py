#!/usr/bin/env python3
"""Pool nesprin-1α2 share (+ akap6 α/β) across an hiPSC-CM sheet, grouped by day or by condition.

α2-share = α2_unique / (α2_unique + giant_unique) from each run's pipeline result (STAR with the
GC-AG α2 junction forced). akap6 α/β from the same SJ.out.tab (human AKAP6, canonical). Groups are
ranked by α2-share so the maturation axis — or the condition that maximises nesprin-1α2 — is read off
directly. α2(+akap6β)-share is a molecular proxy for NE-MTOC competence (nesprin-1α2/mAKAPβ recruit
the MTOC to the nuclear envelope as cardiomyocytes mature).

  python3 atlas/pool_hipsc.py --sheet atlas/hipsc_cm_timecourse.json --by day
  python3 atlas/pool_hipsc.py --sheet atlas/hipsc_cm_conditions.json --by condition --akap6
"""
from __future__ import annotations
import argparse, json, sys, importlib.util
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
_spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pl)
RUNS = HERE / "runs"


def group_key(s, by):
    if by == "day":
        return s["day"]
    if by == "condition":
        return f"{s.get('platform','?')}|{s.get('media','?')}|{s.get('stim','?')}"
    return s.get(by, "?")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--by", default="day")
    ap.add_argument("--akap6", action="store_true", help="also pool akap6 α/β (downloads each SJ.out.tab)")
    a = ap.parse_args()
    sheet = json.loads(Path(a.sheet).read_text())
    gx = pl.GX() if a.akap6 else None

    groups = {}
    for s in sheet["samples"]:
        g = group_key(s, a.by)
        gd = groups.setdefault(g, {"n": 0, "pending": 0, "a2": 0, "giant": 0,
                                   "ak_a": 0, "ak_tot": 0, "samples": []})
        st_f = RUNS / f"{s['srr']}.json"
        st = json.loads(st_f.read_text()) if st_f.exists() else {}
        res = st.get("result")
        if not res:
            gd["pending"] += 1; gd["samples"].append({"srr": s["srr"], "status": "pending"}); continue
        gd["n"] += 1; gd["a2"] += res["alpha2_unique"]; gd["giant"] += res["giant_unique"]
        row = {"srr": s["srr"], "alpha2": res["alpha2_unique"], "giant": res["giant_unique"],
               "alpha2_share": res.get("alpha2_share_unique")}
        if a.akap6:
            ak = st.get("akap6")
            if ak is None:
                star = st.get("steps", {}).get("star", {})
                if star.get("sj_id") and gx.gi.jobs.show_job(star["job"]).get("state") == "ok":
                    raw = gx.gi.datasets.download_dataset(star["sj_id"])
                    txt = raw.decode("utf-8", "replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
                    ak = pl.extract_akap6(txt, "human")
            if ak:
                gd["ak_a"] += ak["alpha_marker"]; gd["ak_tot"] += ak["total"]
                row["akap6_alpha"] = ak["alpha_marker"]; row["akap6_total"] = ak["total"]
        gd["samples"].append(row)

    out = {}
    for g, gd in groups.items():
        tot = gd["a2"] + gd["giant"]
        akb = max(gd["ak_tot"] - gd["ak_a"], 0)
        out[g] = {"n": gd["n"], "pending": gd["pending"], "alpha2": gd["a2"], "giant": gd["giant"],
                  "alpha2_share": (gd["a2"] / tot if tot else None),
                  "akap6_alpha": gd["ak_a"], "akap6_beta": akb, "akap6_total": gd["ak_tot"],
                  "akap6_beta_share": (akb / gd["ak_tot"] if gd["ak_tot"] else None),
                  "samples": gd["samples"]}
    ranked = sorted(out.items(), key=lambda kv: (kv[1]["alpha2_share"] is None, -(kv[1]["alpha2_share"] or 0)))
    print(f"{'group':<34}{'n':>3}  {'α2':>5} {'giant':>6}  {'α2-share':>9}  {'akap6-β share':>13}")
    for g, d in ranked:
        ss = f"{d['alpha2_share']*100:.1f}%" if d["alpha2_share"] is not None else "n/a"
        bs = f"{d['akap6_beta_share']*100:.0f}%" if d["akap6_beta_share"] is not None else "-"
        pend = f" (+{d['pending']} pending)" if d["pending"] else ""
        print(f"{g:<34}{d['n']:>3}  {d['alpha2']:>5} {d['giant']:>6}  {ss:>9}  {bs:>13}{pend}")

    name = Path(a.sheet).stem.replace("hipsc_cm_", "human_hipsc_")
    res = {"study": sheet.get("study"), "title": sheet.get("title"), "grouped_by": a.by,
           "ranked_by": "alpha2_share", "groups": out,
           "interpretation": "α2-share (and akap6-β share) as a molecular proxy for NE-MTOC maturation; "
                             "the top-ranked condition is the candidate NE-MTOC maturation driver."}
    (HERE.parent / "results" / f"{name}_alpha2.json").write_text(json.dumps(res, indent=2) + "\n")
    print(f"\nwrote results/{name}_alpha2.json")


if __name__ == "__main__":
    main()
