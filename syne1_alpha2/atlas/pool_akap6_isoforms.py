#!/usr/bin/env python3
"""Pool akap6 α vs β isoform junction counts across replicate STAR alignments.

α/full-length transcripts carry the e2->e3 junction (chr17:9018212-9040164, GT-AG); the β/internal-
start isoform (ENSDART00000181846, mAKAPβ ortholog) begins at the internal exon and lacks it. e3->e4
(9040417-9041316) counts both, so β = e3->e4 - e2->e3. Sums junction reads across each tissue's
replicate libraries (full-depth Galaxy STAR SJ.out.tab) and writes the pooled fractions for the viewer.
"""
from __future__ import annotations
import json, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from galaxy_client import GX  # noqa: E402

E2E3 = (9018212, 9040164)   # α / full-length marker
E3E4 = (9040417, 9041316)   # total (α + β)
TISSUE_RUNS = {
    "brain":           ["DRR909780", "DRR909781", "DRR909782", "DRR909783", "DRR909784"],
    "larval muscle":   ["SRR26050759", "SRR26050760", "SRR26050761"],
    "larval heart":    ["SRR5855250", "SRR5855251", "SRR5855252", "SRR5855253"],
    "adult ventricle": ["SRR33394541", "SRR33394540"],
}


def counts_for(gx, srr):
    st = json.loads((HERE / "runs" / f"{srr}.json").read_text())
    sj = st.get("steps", {}).get("star", {}).get("sj_id")
    if not sj or gx.gi.jobs.show_job(st["steps"]["star"]["job"]).get("state") != "ok":
        return None
    raw = gx.gi.datasets.download_dataset(sj)
    txt = raw.decode() if isinstance(raw, (bytes, bytearray)) else str(raw)
    d = {}
    for l in txt.splitlines():
        c = l.split("\t")
        if len(c) < 9 or c[0].lstrip("chr") != "17":
            continue
        d[(int(c[1]), int(c[2]))] = int(c[6])
    return d.get(E2E3, 0), d.get(E3E4, 0)


def main():
    gx = GX()
    tissues = {}
    for tissue, runs in TISSUE_RUNS.items():
        a = tot = 0
        per = []
        for srr in runs:
            r = counts_for(gx, srr)
            if r is None:
                per.append({"sample": srr, "state": "pending"})
                continue
            a += r[0]; tot += r[1]
            per.append({"sample": srr, "alpha_e2e3": r[0], "total_e3e4": r[1]})
        beta = tot - a
        tissues[tissue] = {
            "n": sum(1 for p in per if "alpha_e2e3" in p), "samples": per,
            "alpha": a, "beta": beta, "total": tot,
            "alpha_frac": (a / tot) if tot else None, "beta_frac": (beta / tot) if tot else None,
        }
        done = tissues[tissue]["n"]
        af = f"{a/tot*100:.0f}%" if tot else "off"
        print(f"{tissue:<16} n={done}/{len(runs)}  α={a} β={beta} total={tot}  α-frac={af}")

    out = {
        "method": "α vs β akap6 isoform usage from full-depth STAR SJ.out.tab (danRer11/GRCz11, chr17), "
                  "pooled across replicates. α/full-length carries e2->e3 (9018212-9040164, GT-AG); "
                  "β/internal-start (ENSDART00000181846, mAKAPβ ortholog) lacks it. β = e3->e4 - e2->e3.",
        "ortholog_mapping": "human mAKAPβ start (Q13023 res 245) aligns to zebrafish α res 268; internal "
                            "start MQDDSNFG = res 343. mAKAPα neuronal; mAKAPβ striated muscle/heart (nesprin-1α partner).",
        "tissues": tissues,
        "conclusion": "Zebrafish conserves the mammalian mAKAPα(neuronal)/β(muscle) split: brain α-dominant, "
                      "skeletal muscle β-only (the nesprin-1α partner isoform). In the heart the muscle-β "
                      "program is NOT detected: pooled larval heart is low and α-biased with no β excess above "
                      "the noise floor (most consistent with neuronal mAKAPα carryover in the dissected 48hpf "
                      "prep, where elavl3 is high), and adult ventricle akap6 is off entirely.",
        "caveats": "Specific 5' junctions in a lowly-expressed gene, pooled across replicates. β = e3->e4 - "
                   "e2->e3 is noisy at low counts (per-sample values scatter around zero), so the direction is "
                   "robust but absolute fractions are modest-coverage; larval heart in particular shows no β "
                   "excess above that noise floor.",
    }
    (HERE.parent / "results" / "zebrafish_akap6_isoforms_junctions.json").write_text(json.dumps(out, indent=2) + "\n")
    print("\nwrote results/zebrafish_akap6_isoforms_junctions.json")


if __name__ == "__main__":
    main()
