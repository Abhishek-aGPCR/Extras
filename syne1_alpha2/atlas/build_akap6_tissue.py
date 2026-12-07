#!/usr/bin/env python3
"""Pool AKAP6 mAKAPalpha vs mAKAPbeta isoform usage across human tissues for the viewer.

Reads a tissue sheet (samples: srr, tissue, [source, readlen]) and each run's stored `akap6`
block. The alpha-only (mAKAPalpha, neuronal full-length) marker is the UPSTREAM junction
`alpha_marker_qc`; `total` = exon7->exon8 (shared by both isoforms); beta = total - alpha.
Pools the junction counts per tissue and writes results/akap6_tissue_usage.json:

  alpha_frac = alpha_marker_qc / total     (mAKAPalpha, neuronal full-length)
  beta_frac  = 1 - alpha_frac = beta/total (mAKAPbeta, muscle/cardiac internal-start isoform)

CORRECTION (2026-12-07, from the full n=3 heart data): the exon3->exon4 junction originally
designated `alpha_marker` is NOT alpha-specific. mAKAPbeta initiates translation at an internal
AUG (residue 245, 157 bp into exon4) but its transcript still splices exon3->exon4, so that
junction is present in BOTH isoforms. Using it floored beta in heart (a canonical mAKAPbeta
tissue, alpha_marker >= total in 2/3 deep replicates). The upstream `alpha_marker_qc` junction
is the true alpha-only discriminator: in osteoclast (pure beta) it reads 0/0/0 even at total=285
depth, while exon3->exon4 reads 53/178/23 -- a clean internal falsification. The corrected
qc-based split matches known biology (neuronal alpha-dominant; heart/skeletal/osteoclast
beta-dominant; osteoclast ~pure beta). exon3->exon4 is kept per-sample as `alpha_e3e4_shared`
(diagnostic only). Within-gene isoform fractions from splice-junction reads: self-normalising
(no library size). Cross-junction mappability still makes the ABSOLUTE split approximate; the
robust readout is the tissue ordering across these matched deep libraries.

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
    # alpha-only marker = alpha_marker_qc (the UPSTREAM junction). The exon3->exon4
    # junction originally stored as alpha_marker is NOT alpha-specific: it is present in
    # the beta mRNA too (beta initiates translation at the internal AUG at residue 245,
    # 157 bp into exon4, but the transcript still splices exon3->exon4). Proof: in
    # osteoclast (a pure-beta tissue) alpha_marker_qc reads 0/0/0 even at total=285 depth,
    # while exon3->exon4 reads 53/178/23. So beta = total(exon7->exon8) - alpha_marker_qc.
    rows = [(s, akap6_of(s)) for s in srrs]
    have = [(s, ak) for s, ak in rows if ak]
    alpha = sum((ak.get("alpha_marker_qc") or 0) for _, ak in have)       # true alpha-only
    total = sum((ak.get("total") or 0) for _, ak in have)                 # exon7->exon8 (shared)
    e34 = sum((ak.get("alpha_marker") or 0) for _, ak in have)            # exon3->exon4 (shared; diagnostic)
    beta = max(total - alpha, 0)

    def samp(s, ak):
        a = ak.get("alpha_marker_qc") or 0
        t = ak.get("total") or 0
        b = max(t - a, 0)
        return dict(srr=s, alpha=a, total=t, beta=b,
                    alpha_e3e4_shared=ak.get("alpha_marker"),
                    beta_frac=(round(b / t, 3) if t else None))

    per = [samp(s, ak) for s, ak in have]
    return dict(n=len(have), alpha=alpha, total=total, beta=beta, alpha_e3e4_shared=e34,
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
        method=("alpha = AKAP6 alpha_marker_qc, the upstream alpha-ONLY junction; total = "
                "exon7->exon8 (shared by both isoforms). beta = total - alpha; alpha_frac = "
                "alpha/total, beta_frac = beta/total: within-gene isoform fractions from STAR "
                "splice-junction reads, pooled per tissue (no library-size normalisation). "
                "The exon3->exon4 junction (alpha_e3e4_shared, diagnostic) is NOT alpha-specific: "
                "mAKAPbeta's internal translation start (residue 245) lies 157 bp into exon4, so "
                "beta mRNA still splices exon3->exon4 -- osteoclast reads 0 alpha_marker_qc but "
                "nonzero exon3->exon4, proving the latter is shared. Cross-junction mappability "
                "makes the ABSOLUTE split approximate; the robust readout is the tissue ordering "
                "(neuronal alpha-dominant; heart/skeletal/osteoclast beta-dominant)."))
    (RES / "akap6_tissue_usage.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nwrote results/akap6_tissue_usage.json ({len(tissues)} tissues)")


if __name__ == "__main__":
    main()
