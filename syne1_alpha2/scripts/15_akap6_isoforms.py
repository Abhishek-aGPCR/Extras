#!/usr/bin/env python3
"""Step 15 - akap6 alpha vs beta isoform usage across zebrafish neuronal / muscle / heart tissue.

AKAP6/mAKAP has two isoforms from alternative transcription initiation (Michel/Kapiloff): mAKAPalpha
(longer, N-terminal extension, NEURONAL) and mAKAPbeta (shorter, starts internally at ~residue 245 of
alpha, STRIATED MUSCLE + HEART). mAKAPbeta is the isoform that partners nesprin-1alpha at the nuclear
envelope. Zebrafish akap6 (ENSDARG00000077295, chr17) conserves this: an alpha transcript
(ENSDART00000180856) with a coding N-terminal extension, and beta transcripts (ENSDART00000109573
etc.) that skip it and start at the shared body. The two share one acceptor but use different 5' exons.

We build 5'-UNIQUE k-mers for each isoform (alpha coding first exon; beta 5'UTR first exon), stream one
library per tissue from ENA, and count reads assigned to alpha vs beta. Tissue-identity markers
(elavl3 neuronal, mylpfa/smyhc1 muscle, myl7 cardiac) + rpl13a confirm the sample. Read counts are
length-normalised (alpha unique 51 nt, beta unique 110 nt) to an alpha coverage fraction.

Question: does alpha dominate in brain and beta in muscle/heart (as in mammals)? And is the larval-heart
akap6 signal the cardiac beta isoform (intrinsic) or the neuronal alpha (contamination)?
"""
from __future__ import annotations
import argparse, importlib.util, re, sys
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from common import DATA, ENSEMBL, RESULTS, http, revcomp, save_json  # noqa: E402
_spec = importlib.util.spec_from_file_location("rj", HERE / "10_rnaseq_junctions.py")
rj = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(rj)
m12 = importlib.util.spec_from_file_location("m12", HERE / "12_akap6_expression.py")
_m12 = importlib.util.module_from_spec(m12); m12.loader.exec_module(_m12)

K = 25
CACHE = DATA / "cache" / "akap6_iso"
ALPHA_TX = "ENSDART00000180856"   # alpha (N-terminal extension, neuronal-predicted)
BETA_TX = "ENSDART00000109573"    # beta  (shared-body start, muscle/cardiac-predicted)
# tissue-identity markers (gene -> Ensembl transcript); reuse step-12 canonical transcripts
MARKERS = {
    "elavl3": "ENSDART00000028610",  # neuronal
    "mylpfa": "ENSDART00000075465",  # fast muscle
    "smyhc1": "ENSDART00000171543",  # slow muscle
    "myl7":   "ENSDART00000040013",  # cardiac
    "rpl13a": "ENSDART00000064739",  # housekeeping
}
TISSUE_RUNS = {
    "brain":                ["DRR909780"],    # PRJDB40405 adult brain (left/right brain)
    "fast muscle":          ["SRR33394562"],  # PRJNA1257549 adult WT
    "slow muscle":          ["SRR33394549"],
    "larval muscle (72hpf)":["SRR26050759"],  # PRJNA1016321 mylz2+ sorted
    "ventricle":            ["SRR33394541"],  # adult heart
    "larval heart (48hpf)": ["SRR5855250"],   # PRJNA395216 dissected 48hpf heart
}


def cdna(tid):
    CACHE.mkdir(parents=True, exist_ok=True)
    f = CACHE / f"{tid}.fa"
    if not f.exists():
        f.write_text(http(f"{ENSEMBL}/sequence/id/{tid}", params={"type": "cdna", "content-type": "text/x-fasta"}))
    return "".join(l for l in f.read_text().splitlines() if not l.startswith(">")).upper()


def build_kmers():
    alpha, beta = cdna(ALPHA_TX), cdna(BETA_TX)
    # convergence: where beta's interior first matches alpha (= shared body start)
    conv_a = conv_b = None
    for i in range(0, 600):
        if beta[i:i + 40] and beta[i:i + 40] in alpha:
            conv_b, conv_a = i, alpha.index(beta[i:i + 40]); break
    a_uni, b_uni = conv_a, conv_b   # lengths of the 5'-unique regions
    # isoform k-mers: any 25-mer that still touches the unique region (start < unique length)
    kmer_iso = defaultdict(set)
    def add(seq, uni, name):
        for s in range(0, uni):                      # start positions that include unique sequence
            kk = seq[s:s + K]
            if len(kk) < K or "N" in kk or _m12.lowcomplex(kk):
                continue
            kmer_iso[kk].add(name); kmer_iso[revcomp(kk)].add(name)
    add(alpha, a_uni, "alpha")
    add(beta, b_uni, "beta")
    # markers (whole-cDNA k-mers)
    mseq = {g: cdna(t) for g, t in MARKERS.items()}
    for g, s in mseq.items():
        for i in range(len(s) - K + 1):
            kk = s[i:i + K]
            if "N" in kk or _m12.lowcomplex(kk):
                continue
            kmer_iso[kk].add(g); kmer_iso[revcomp(kk)].add(g)
    # keep only unambiguous k-mers (one isoform/gene)
    k2n = {k: next(iter(v)) for k, v in kmer_iso.items() if len(v) == 1}
    return k2n, a_uni, b_uni, mseq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tissues", nargs="*", default=None)
    ap.add_argument("--cap", type=int, default=900_000_000, help="bytes/run scanned (0 = whole file)")
    a = ap.parse_args()
    cap = a.cap or None
    todo = a.tissues or list(TISSUE_RUNS)
    k2n, a_uni, b_uni, mseq = build_kmers()
    na = sum(1 for v in k2n.values() if v == "alpha"); nb = sum(1 for v in k2n.values() if v == "beta")
    print(f"isoform k-mers: alpha={na} (unique 5' {a_uni} nt), beta={nb} (unique 5' {b_uni} nt)")
    patt = CACHE / "iso_kmers.txt"; patt.write_text("\n".join(sorted(k2n)) + "\n")

    out = {}
    for tissue in todo:
        per = Counter(); tot = 0
        for run in TISSUE_RUNS[tissue]:
            try:
                nr, p = _m12.scan_run(run, 1, patt, k2n, cap)
                tot += nr; per.update(p)
                print(f"  [{tissue}] {run}: {nr:,} reads | alpha={p['alpha']} beta={p['beta']} "
                      f"elavl3={p['elavl3']} myl7={p['myl7']} mylpfa={p['mylpfa']}", flush=True)
            except Exception as e:
                print(f"  [{tissue}] {run}: FAILED {str(e)[:100]}", flush=True)
        # length-normalised alpha coverage fraction
        ca, cb = per["alpha"] / a_uni, per["beta"] / b_uni
        frac = ca / (ca + cb) if (ca + cb) else None
        out[tissue] = {"reads_scanned": tot, "alpha_reads": per["alpha"], "beta_reads": per["beta"],
                       "alpha_cov": ca, "beta_cov": cb, "alpha_fraction": frac,
                       "markers": {g: per[g] for g in MARKERS}}

    RESULTS.mkdir(exist_ok=True)
    save_json(RESULTS / "zebrafish_akap6_isoforms.json",
              {"tissues": out, "alpha_tx": ALPHA_TX, "beta_tx": BETA_TX,
               "alpha_unique_nt": a_uni, "beta_unique_nt": b_uni, "markers": MARKERS,
               "note": "alpha=neuronal-predicted (N-terminal extension), beta=muscle/cardiac-predicted "
                       "(internal start, nesprin-1alpha partner). alpha_fraction is length-normalised."})
    # table
    print(f"\n{'tissue':<22}{'reads':>11}{'α':>7}{'β':>7}{'α-frac':>9}   identity (top marker)")
    mark_of = {"elavl3": "neuron", "mylpfa": "fast-m", "smyhc1": "slow-m", "myl7": "cardiac"}
    for t, d in out.items():
        top = max(mark_of, key=lambda g: d["markers"][g])
        fr = f"{d['alpha_fraction']*100:.0f}%" if d["alpha_fraction"] is not None else "n/a"
        print(f"{t:<22}{d['reads_scanned']:>11,}{d['alpha_reads']:>7}{d['beta_reads']:>7}{fr:>9}   "
              f"{mark_of[top]} ({d['markers'][top]})")
    print(f"\nwrote {RESULTS/'zebrafish_akap6_isoforms.json'}")


if __name__ == "__main__":
    main()
