#!/usr/bin/env python3
"""Compute the genomic coordinates of the alpha2 and giant splice junctions per species.

STAR's SJ.out.tab reports each junction as (chrom, intron_first_base, intron_last_base, strand).
The alpha2 and giant isoforms CONVERGE on the same shared exon, so both junctions share the same
acceptor splice site but have different donors:
  - alpha2 junction: exon-1alpha2 donor  -> shared-exon acceptor
  - giant  junction: giant exon-~127 donor -> shared-exon acceptor
alpha2 share = alpha2_reads / (alpha2_reads + giant_reads).

We take the shared acceptor from the alpha2 transcript (its exon1alpha2 -> shared-exon intron) and
find, in a giant transcript, the intron that lands on that same acceptor splice site. Output:
atlas/junctions.json — per species {chrom, strand, star_strand, alpha2_intron:[s,e], giant_intron:[s,e]}.
"""
from __future__ import annotations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
MODELS = json.loads((HERE.parent / "data" / "models_built.json").read_text())

# (model key, preferred alpha2 transcript id). Giant is auto-selected (cat=giant, matching acceptor).
SPECIES = {
    "zebrafish": ("zebrafish_syne1a", "syne1a-alpha2-pred-plusDV23-GRCz11"),
    "human":     ("human_SYNE1", "NM_001347702.2"),
    "mouse":     ("mouse_Syne1", "NM_022027.3"),
    "rat":       ("rat_Syne1", "XM_006227852.6"),
}


def pick(txs, cat, prefer=None):
    cands = [t for t in txs if t.get("category") == cat]
    if prefer:
        for t in cands:
            if t["id"] == prefer:
                return t
    return cands[0] if cands else None


def compute(model_key, a2_id):
    m = MODELS[model_key]
    chrom = str(m["view"]["chrom"])
    txs = m["transcripts"]
    a2 = pick(txs, "alpha2", a2_id)
    strand = a2["strand"]
    ex = sorted([tuple(e) for e in a2["exons"]])
    if strand == 1:
        e1a2, shared = ex[0], ex[1]
        a2_intron = (e1a2[1] + 1, shared[0] - 1)        # donor+1 .. acceptor-1
        acceptor_boundary = shared[0]                    # shared-exon start (3' splice site)
    else:
        e1a2, shared = ex[-1], ex[-2]
        a2_intron = (shared[1] + 1, e1a2[0] - 1)
        acceptor_boundary = shared[1]                    # shared-exon end (3' splice site on - strand)

    # find a giant transcript whose shared exon has the SAME acceptor boundary; prefer most exons
    best = None
    for g in txs:
        if g.get("category") != "giant":
            continue
        gex = sorted([tuple(e) for e in g["exons"]])
        for i, e in enumerate(gex):
            bound = e[0] if strand == 1 else e[1]
            if bound == acceptor_boundary:
                donor = gex[i - 1] if strand == 1 else gex[i + 1]
                g_intron = (donor[1] + 1, acceptor_boundary - 1) if strand == 1 else \
                           (acceptor_boundary + 1, donor[0] - 1)
                if best is None or len(gex) > best[2]:
                    best = (g["id"], g_intron, len(gex), i)
                break
    if best is None:
        raise RuntimeError(f"{model_key}: no giant transcript shares the alpha2 acceptor {acceptor_boundary}")
    return {
        "model": model_key, "assembly": m["view"].get("assembly"), "chrom": chrom,
        "strand": "+" if strand == 1 else "-", "star_strand": 1 if strand == 1 else 2,
        "alpha2_tx": a2["id"], "giant_tx": best[0], "giant_shared_exon_idx": best[3],
        "alpha2_intron": list(a2_intron), "giant_intron": list(best[1]),
        "shared_acceptor_last_intron_base": a2_intron[1] if strand == 1 else a2_intron[0],
    }


def main():
    out = {}
    for sp, (mk, a2id) in SPECIES.items():
        j = compute(mk, a2id)
        out[sp] = j
        # consistency: both introns must share the acceptor-facing intron base
        a2_acc = j["alpha2_intron"][1] if j["strand"] == "+" else j["alpha2_intron"][0]
        g_acc = j["giant_intron"][1] if j["strand"] == "+" else j["giant_intron"][0]
        ok = a2_acc == g_acc and j["alpha2_intron"] != j["giant_intron"]
        print(f"{sp:<10} {j['assembly']:<8} chr{j['chrom']}({j['strand']})  "
              f"a2={tuple(j['alpha2_intron'])}  giant={tuple(j['giant_intron'])}  "
              f"giant_exon_idx={j['giant_shared_exon_idx']}  shared_acceptor={'OK' if ok else 'MISMATCH!'}")
    (HERE / "junctions.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nwrote {HERE/'junctions.json'}")


if __name__ == "__main__":
    main()
