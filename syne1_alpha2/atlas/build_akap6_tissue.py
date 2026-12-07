#!/usr/bin/env python3
"""Pool AKAP6 mAKAPalpha vs mAKAPbeta isoform usage across human tissues for the viewer.

Reads a tissue sheet (samples: srr, tissue, [source, readlen]) and each run's stored `akap6`
block (alpha_marker = exon3->exon4, the alpha-only junction upstream of the beta start;
total = exon7->exon8, shared by both isoforms; beta = total - alpha_marker). Pools the junction
counts per tissue and writes results/akap6_tissue_usage.json:

  alpha_frac = alpha_marker / total        (mAKAPalpha, neuronal full-length)
  beta_frac  = 1 - alpha_frac = beta/total (mAKAPbeta, muscle/cardiac internal-start isoform)

Within-gene isoform fractions from splice-junction reads: self-normalising (no library size).
NOTE (from akap6_junctions.json): the two junctions differ in mappability, so the ABSOLUTE
alpha/beta split is approximate and read-length/depth-sensitive (at 2x75 the alpha_marker is
over-counted, flooring beta). The robust readout is the TREND across MATCHED (same read length,
comparable depth, non-degraded) libraries -- this sheet is built from deep 2x150 samples only.

Usage: python3 atlas/build_akap6_tissue.py --sheet atlas/akap6_tissue.json
"""
from __future__ import annotations
import argparse, json
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = HERE / "runs"
RES = HERE.parent / "results"


def akap6_of(srr):
    f = RUNS / f"{srr}.json"
    if not f.exists():
        return None
    return json.loads(f.read_text()).get("akap6")


def pool(srrs):
    rows = [(s, akap6_of(s)) for s in srrs]
    have = [(s, ak) for s, ak in rows if ak]
    alpha = sum((ak.get("alpha_marker") or 0) for _, ak in have)
    total = sum((ak.get("total") or 0) for _, ak in have)
    aqc = sum((ak.get("alpha_marker_qc") or 0) for _, ak in have)
    beta = max(total - alpha, 0)
    per = [dict(srr=s, alpha=ak.get("alpha_marker"), total=ak.get("total"),
               beta=max((ak.get("total") or 0) - (ak.get("alpha_marker") or 0), 0),
               beta_frac=(round(max((ak.get("total") or 0) - (ak.get("alpha_marker") or 0), 0)
                                / ak["total"], 3) if ak.get("total") else None))
           for s, ak in have]
    return dict(n=len(have), alpha=alpha, total=total, beta=beta, alpha_qc=aqc,
                alpha_frac=(round(alpha / total, 3) if total else None),
                beta_frac=(round(beta / total, 3) if total else None),
                per_sample=per)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", default=str(HERE / "akap6_tissue.json"))
    a = ap.parse_args()
    sheet = json.loads(Path(a.sheet).read_text())
    groups, meta = {}, {}
    for s in sheet["samples"]:
        t = str(s.get("tissue"))
        groups.setdefault(t, []).append(s["srr"])
        meta.setdefault(t, s)  # keep first sample's descriptive fields
    order = sheet.get("tissue_order") or list(groups.keys())
    order = [t for t in order if t in groups] + [t for t in groups if t not in order]
    tissues = {}
    print(f"{'tissue':34} {'n':>2} {'alpha':>6} {'total':>6} {'beta':>6} {'alpha%':>6} {'beta%':>6}")
    for t in order:
        p = pool(groups[t])
        p["label"] = meta[t].get("label", t)
        p["arm"] = meta[t].get("arm")  # neuronal / muscle / osteoclast
        p["readlen"] = meta[t].get("readlen")
        p["source"] = meta[t].get("source")
        tissues[t] = p
        af = p["alpha_frac"]; bf = p["beta_frac"]
        print(f"{t:34} {p['n']:>2} {p['alpha']:>6} {p['total']:>6} {p['beta']:>6} "
              f"{('%.0f%%' % (af*100)) if af is not None else '  -':>6} "
              f"{('%.0f%%' % (bf*100)) if bf is not None else '  -':>6}")
    out = dict(
        built=__import__("datetime").date.today().isoformat(),
        title=sheet.get("title", "AKAP6 mAKAPalpha vs mAKAPbeta isoform usage across human tissues"),
        tissue_order=order, tissues=tissues,
        method=("alpha_marker = AKAP6 exon3->exon4 (mAKAPalpha-only, upstream of the mAKAPbeta "
                "internal start); total = exon7->exon8 (shared). beta = total - alpha_marker. "
                "alpha_frac = alpha/total, beta_frac = beta/total: within-gene isoform fractions "
                "from STAR splice-junction reads, pooled per tissue (no library-size normalisation). "
                "Deep 2x150 libraries only -- the ratio is read-length/depth-sensitive (2x75 "
                "over-counts the alpha_marker). Cross-junction mappability makes the ABSOLUTE split "
                "approximate; the robust readout is the TREND across these matched tissues."))
    (RES / "akap6_tissue_usage.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nwrote results/akap6_tissue_usage.json ({len(tissues)} tissues)")


if __name__ == "__main__":
    main()
