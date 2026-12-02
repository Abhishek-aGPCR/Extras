#!/usr/bin/env python3
"""Brain akap6-β: muscle/cardiac contamination? — tested from the STAR alignments (no ENA).

The β is carried almost entirely by one of five brain replicates (DRR909784). If that library is
muscle/cardiac-contaminated it will show striated-muscle gene expression. We read each brain run's
STAR SJ.out.tab (already on Galaxy) and sum unique junction reads falling within each marker gene's
genomic span (GRCz11): neuronal elavl3/snap25 (should be high in all brain), skeletal mylpfa/acta1b,
cardiac myl7/tnnt2a. Normalised to housekeeping rpl13a. Elevated muscle/cardiac signal specific to
DRR909784 => contamination.
"""
from __future__ import annotations
import json, sys, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from galaxy_client import GX  # noqa: E402
RUNS = HERE.parent / "atlas" / "runs"
RESULTS = HERE.parent / "results"
BRAIN = ["DRR909780", "DRR909781", "DRR909782", "DRR909783", "DRR909784"]
MARKERS = {"elavl3": "neuronal", "snap25a": "neuronal", "mylpfa": "skeletal", "acta1b": "skeletal",
           "myl7": "cardiac", "tnnt2a": "cardiac", "rpl13a": "housekeeping"}


def gene_span(sym):
    url = f"https://rest.ensembl.org/lookup/symbol/danio_rerio/{sym}?content-type=application/json"
    req = urllib.request.Request(url, headers={"User-Agent": "research-client"})
    g = json.load(urllib.request.urlopen(req, timeout=40))
    return str(g["seq_region_name"]).lstrip("chr"), g["start"], g["end"]


def sj_reads_in_spans(sj_text, spans):
    tot = {k: 0 for k in spans}
    for line in sj_text.splitlines():
        c = line.split("\t")
        if len(c) < 9:
            continue
        chrom = c[0].lstrip("chr"); s = int(c[1]); uniq = int(c[6])
        for g, (gc, gs, ge) in spans.items():
            if chrom == gc and gs <= s <= ge:
                tot[g] += uniq
    return tot


def main():
    spans = {g: gene_span(g) for g in MARKERS}
    for g, sp in spans.items():
        print(f"  {g:<10} {MARKERS[g]:<12} chr{sp[0]}:{sp[1]}-{sp[2]}")
    gx = GX()
    out = {}
    print(f"\n{'run':<12}{'rpl13a':>7}  | per 1k rpl13a reads:  {'elavl3':>7}{'snap25a':>8}{'mylpfa':>7}{'acta1b':>7}{'myl7':>6}{'tnnt2a':>7}")
    for srr in BRAIN:
        st = json.loads((RUNS / f"{srr}.json").read_text())
        star = st.get("steps", {}).get("star", {})
        sj = star.get("sj_id")
        if not sj or gx.gi.jobs.show_job(star["job"]).get("state") != "ok":
            print(f"{srr:<12} SJ not available"); continue
        raw = gx.gi.datasets.download_dataset(sj)
        txt = raw.decode("utf-8", "replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
        t = sj_reads_in_spans(txt, spans)
        rpl = max(t["rpl13a"], 1)
        norm = {g: round(1000 * t[g] / rpl, 2) for g in MARKERS if g != "rpl13a"}
        out[srr] = {"raw": t, "per_1k_rpl13a": norm}
        print(f"{srr:<12}{t['rpl13a']:>7}  | {'':>21}{norm['elavl3']:>7}{norm['snap25a']:>8}"
              f"{norm['mylpfa']:>7}{norm['acta1b']:>7}{norm['myl7']:>6}{norm['tnnt2a']:>7}", flush=True)
    RESULTS.mkdir(exist_ok=True)
    (RESULTS / "zebrafish_brain_contamination.json").write_text(json.dumps(
        {"method": "unique junction reads within each marker gene span, from STAR SJ.out.tab (GRCz11); "
                   "normalised per 1000 rpl13a junction reads.",
         "markers": MARKERS, "spans": {g: f"chr{s[0]}:{s[1]}-{s[2]}" for g, s in spans.items()},
         "libraries": out,
         "question": "Is the brain akap6-β (concentrated in DRR909784) muscle/cardiac contamination?"},
        indent=2) + "\n")
    print(f"\nwrote {RESULTS/'zebrafish_brain_contamination.json'}")


if __name__ == "__main__":
    main()
