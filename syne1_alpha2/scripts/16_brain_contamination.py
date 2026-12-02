#!/usr/bin/env python3
"""Is the akap6-β seen in zebrafish brain real, or muscle/cardiac contamination of one library?

The pooled brain β (29%) is carried almost entirely by one of five replicates (DRR909784).
If that library is muscle/cardiac-contaminated, it should show elevated striated-muscle markers
(mylpfa/smyhc1 skeletal, myl7 cardiac) relative to the other four brain replicates, while the
neuronal marker (elavl3) stays comparable. We stream each brain library from ENA and count
gene-specific 25-mers (reusing the step-15 marker + akap6 α/β k-mer panel), normalised to the
housekeeping gene rpl13a so libraries of different depth are comparable.
"""
from __future__ import annotations
import argparse, importlib.util, sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import RESULTS, save_json  # noqa: E402
# reuse step-15 build_kmers (markers + akap6 α/β) and step-12 scan_run
_s15 = importlib.util.spec_from_file_location("s15", HERE / "15_akap6_isoforms.py")
s15 = importlib.util.module_from_spec(_s15); _s15.loader.exec_module(s15)

BRAIN = ["DRR909780", "DRR909781", "DRR909782", "DRR909783", "DRR909784"]  # PRJDB40405 adult brain
CONTROLS = {"skeletal(SRR26050759)": "SRR26050759", "cardiac-larval(SRR5855250)": "SRR5855250"}
MARK = ["elavl3", "mylpfa", "smyhc1", "myl7", "rpl13a"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cap", type=int, default=600_000_000, help="bytes/run scanned")
    ap.add_argument("--controls", action="store_true", help="also scan 1 skeletal + 1 cardiac library")
    a = ap.parse_args()
    k2n, a_uni, b_uni, mseq = s15.build_kmers()
    patt = s15.CACHE / "iso_kmers.txt"; patt.write_text("\n".join(sorted(k2n)) + "\n")

    runs = {f"brain:{r}": r for r in BRAIN}
    if a.controls:
        runs.update(CONTROLS)

    out = {}
    print(f"{'library':<22}{'reads':>11}  {'elavl3':>7}{'mylpfa':>7}{'smyhc1':>7}{'myl7':>6}{'rpl13a':>7}   akap6 α/β")
    for label, run in runs.items():
        try:
            nr, p = s15._m12.scan_run(run, 1, patt, k2n, a.cap)
        except Exception as e:
            print(f"{label:<22} FAILED {str(e)[:60]}"); continue
        rpl = max(p["rpl13a"], 1)
        norm = {g: round(p[g] / rpl, 3) for g in MARK}
        out[label] = {"run": run, "reads": nr, "counts": {g: p[g] for g in MARK},
                      "per_rpl13a": norm, "akap6_alpha": p["alpha"], "akap6_beta": p["beta"]}
        print(f"{label:<22}{nr:>11,}  {p['elavl3']:>7}{p['mylpfa']:>7}{p['smyhc1']:>7}{p['myl7']:>6}{p['rpl13a']:>7}"
              f"   α={p['alpha']} β={p['beta']}", flush=True)

    RESULTS.mkdir(exist_ok=True)
    save_json(RESULTS / "zebrafish_brain_contamination.json",
              {"libraries": out, "markers": MARK,
               "question": "Is brain akap6-β muscle/cardiac contamination (concentrated in DRR909784)?",
               "note": "Counts are gene-specific 25-mer hits in a capped ENA stream; per_rpl13a normalises depth. "
                       "Elevated mylpfa/smyhc1/myl7 in DRR909784 vs other brain replicates => contamination."})
    print(f"\nwrote {RESULTS/'zebrafish_brain_contamination.json'}")


if __name__ == "__main__":
    main()
