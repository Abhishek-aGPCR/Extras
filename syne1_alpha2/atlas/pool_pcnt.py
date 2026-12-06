#!/usr/bin/env python3
"""Pool PCNT Pcnt S (+ nesprin-a2 + mAKAPbeta) by condition from the backfilled per-run counts.

Per-sample within-locus shares are noise-dominated at low count; pooling the unique-read counts
across the replicates of each arm gives a depth-robust fraction (the same reason the nesprin work
reports pooled, depth-matched trends, not per-sample shares). Reads results/pcnt_existing_runs.json
(srr -> b_marker/total/a2/giant/akap6) and a sheet's arm labels, and prints per-arm pooled:
  Pcnt S share = 1 - b_marker/total   |   a2 share = a2/(a2+giant)   |   mAKAPbeta share = (total-alpha)/total

  python3 atlas/pool_pcnt.py --sheet atlas/hipsc_mm11_gse312218.json --by arm --order immature_ctrl mature_ctrl MM11 d35 d100 primary_RV primary_LV
"""
from __future__ import annotations
import argparse, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
BF = {r["srr"]: r for r in json.loads((HERE.parent / "results" / "pcnt_existing_runs.json").read_text())["rows"]}


def pool(sheet, by, order):
    d = json.loads(Path(sheet).read_text())
    groups = {}
    for s in d["samples"]:
        g = str(s.get(by))
        groups.setdefault(g, []).append(s["srr"])
    keys = [k for k in (order or []) if k in groups] + [k for k in groups if k not in (order or [])]
    print(f"\n### {d.get('geo', Path(sheet).stem)} — {d.get('title','')}")
    print(f"{'arm':16} {'n':>2} {'PcntS_sh':>8} {'totR':>5} {'bmk':>5} {'bad':>3} | {'a2_sh':>6} {'a2':>4} {'giant':>5} | {'beta_sh':>7} {'beta':>5} {'akTot':>5}")
    rowsout = {}
    for g in keys:
        srrs = groups[g]
        # coverage-robust total (median of the shared junctions), falling back to legacy total
        b = sum((BF[s].get("b_marker") or 0) for s in srrs if s in BF)
        tot = sum((BF[s].get("total_robust") if BF.get(s, {}).get("total_robust") is not None
                   else (BF[s].get("total") or 0)) for s in srrs if s in BF)
        nbad = sum(1 for s in srrs if s in BF and (BF[s].get("shared_spread") or 0) > 0.35)  # degraded/non-uniform coverage
        a2 = sum((BF[s].get("a2_unique") or 0) for s in srrs if s in BF)
        gi = sum((BF[s].get("giant_unique") or 0) for s in srrs if s in BF)
        aka = sum((BF[s].get("akap6_alpha") or 0) for s in srrs if s in BF)
        akt = sum((BF[s].get("akap6_total") or 0) for s in srrs if s in BF)
        ps_raw = (1 - b / tot) if tot else None
        ps = max(ps_raw, 0.0) if ps_raw is not None else None  # floor: negative = Pcnt S at/below detection (b_marker >= total)
        a2s = (a2 / (a2 + gi)) if (a2 + gi) else None
        beta = max(akt - aka, 0)
        bs = (beta / akt) if akt else None
        rowsout[g] = dict(n=len(srrs), pcnt_s_share=ps, total=tot, b_marker=b, a2_share=a2s,
                          a2=a2, giant=gi, beta_share=bs, beta=beta, akap6_total=akt)
        f = lambda x, p=3: ("%.*f" % (p, x)) if x is not None else "  -  "
        print(f"{g:16} {len(srrs):>2} {f(ps):>8} {tot:>5.0f} {b:>5} {nbad:>3} | {f(a2s):>6} {a2:>4} {gi:>5} | {f(bs):>7} {beta:>5} {akt:>5}")
    return rowsout


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--by", default="arm")
    ap.add_argument("--order", nargs="*", default=[])
    a = ap.parse_args()
    pool(a.sheet, a.by, a.order)


if __name__ == "__main__":
    main()
