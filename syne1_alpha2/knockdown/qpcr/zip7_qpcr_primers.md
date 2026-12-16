# Pan-species ZIP7 (SLC39A7) RT-qPCR primers

*2026-12-16. One primer pair to measure ZIP7 knockdown by RT-qPCR in **human, mouse and rat** —
the readout for the ZIP7 shRNA/miR-E panel. Designed against the three RefSeq CDS, intron map from
Ensembl, validated by in-silico PCR against the full RefSeq transcriptomes. Not yet wet-validated.*

## Why this was non-trivial

SLC39A7 is GC-rich and synonymously divergent, so a primer that is **exactly identical** in all
three species over its full length is rare, and such windows cluster away from introns. The standard
cross-species fix is used here: the **3′ ~15 nt of each primer (the priming-critical end) is 100 %
conserved** in human/mouse/rat, and the only differences sit at the **5′ ends**, where a mismatch
still anneals. Both pairs were then checked by in-silico PCR against every human/mouse/rat RefSeq
mRNA: **a single on-target product, zero off-target products.**

## Assay A — LEAD (intron-spanning, genomic-DNA-safe)

| | sequence (5′→3′) | len | Tm | GC | human CDS |
|---|---|---|---|---|---|
| **ZIP7-qF** | `TTGGTCCAGTCTGGCTGCAG` | 20 | 58.8 | 60 % | 1108–1127 |
| **ZIP7-qR** | `CTCCTTCAGTGAGAAGGGCACAG` | 23 | 58.8 | 57 % | 1188–1210 |

- **Amplicon 103 bp — identical in human, mouse and rat.**
- **Spans the exon 6/7 junction (intron F) in all three species** → genomic DNA gives a ~540–580 bp
  product (intron F ≈ 434 / 441 / 481 bp in h/m/r), not the 103 bp band, so contaminating gDNA is
  distinguishable (and largely suppressed at short extension).
- **Hits all seven ZIP7 transcripts** (human SLC39A7 var 1/2/3; mouse Slc39a7 ×2; rat Slc39a7 ×2).
- **In-silico PCR: 0 off-target products** in any of the three transcriptomes.
- Downstream of all three shRNA target sites (CDS 116, 962, 974), so it is a universal readout for
  sh1/sh2/sh3.

Cross-species conservation (dot = identical to human; the **3′ end of each primer is perfectly
conserved**, mismatches are at the 5′ ends only):

```
ZIP7-qF  (= sense, CDS 1108-1127)        ZIP7-qR site (sense; primer = reverse-complement, CDS 1188-1210)
 human  TTGGTCCAGTCTGGCTGCAG             human  CTGTGCCCTTCTCACTGAAGGAG
 mouse  C...................             mouse  ...............C..G....
 rat    ....................             rat    ..................G....
            ^5' base (mouse T→C)                 5'<── primer 3' end is here (conserved) ──
```

**Optional fully-degenerate version** (covers every species base with no mismatch; order if you want
maximal mouse/rat efficiency):
`ZIP7-qF = YTGGTCCAGTCTGGCTGCAG` · `ZIP7-qR = CTCCRTCYGTGAGAAGGGCACAG`

## Assay B — alternative / second amplicon (within-exon; requires −RT control)

| | sequence (5′→3′) | len | Tm | GC | human CDS |
|---|---|---|---|---|---|
| ZIP7-qF2 | `GAATCTGGCTGCTGACTTGGC` | 21 | 58.2 | 57 % | 963–983 |
| ZIP7-qR2 | `ACAGTCATTGTGGTCAGGATCCC` | 23 | 58.2 | 52 % | 1042–1064 |

- Amplicon 102 bp (h/m/r). **Forward primer is perfectly conserved in all three species.**
- **Does not span an intron** → always run a **−RT control** (and DNase-treat RNA); gDNA would give
  the same 102 bp band.
- The forward primer overlaps the sh1/sh2 target site, and the reverse primer has a rat mismatch a
  little closer to its 3′ end (lower rat efficiency). Best for human/mouse, or as an independent
  second amplicon to cross-check Assay A. Degenerate reverse: `ACWGTCATRGTGGTCAGGATCCC`.

## Use

- **Reverse-transcribe** with oligo-dT or random hexamers; the assays are in the coding region so
  both work. Assay A spans an intron, so it is robust to minor gDNA; still DNase-treat.
- Suggested conditions: 300–500 nM each primer, annealing/extension 60 °C, SYBR Green; run a
  **standard curve** (expect ~90–110 % efficiency) and a **melt curve** (single peak; the 103 bp
  product melts well below any ~540–580 bp gDNA product) on first use, per species.
- **Normalise** to ≥2 reference genes validated in your cells (I can design pan-species primers for
  e.g. *RPL13A, TBP, HPRT1, GAPDH* on request — don't normalise ZIP7 to a zinc- or stress-responsive
  gene).
- **Knockdown readout:** compare shZIP7 vs shSCR/shLuc; expect both sh1 and sh3 (independent sites)
  to lower the signal — two independent sites agreeing = on-target.

## Caveats

- Tm is nearest-neighbor (SantaLucia 1998; 250 nM primer, ~50 mM monovalent-equivalent) — a ranking
  guide; **validate efficiency empirically** with a standard curve per species.
- 5′-end mismatches (mouse/rat) marginally lower efficiency vs a perfect-match primer; the degenerate
  versions remove them. Efficiencies may differ slightly between species — use species-matched
  standard curves if comparing absolute levels across species.
- Specificity was checked against RefSeq mRNA by 3′-anchored in-silico PCR; rat RefSeq is less
  complete than human/mouse.

## Provenance / reproduce

- CDS: RefSeq human `NM_006979.3`, mouse `NM_008202.2`, rat `NM_001008885.2` (`knockdown/cds/`).
- Intron map (`slc39a7_intron_map.json`): Ensembl canonical transcripts `ENST00000374677` (human),
  `ENSMUST00000025186` (mouse), `ENSRNOT00000000541` (rat), exon junctions mapped onto each RefSeq
  CDS by flanking sequence. Six orthologous coding introns (human CDS nt 411/580/634/799/940/1137).
- `design_qpcr_primers.py` enumerates conserved-3′-anchor candidate pairs; `validate_qpcr_primers.py`
  recomputes Tm/amplicon/intron-span and runs the in-silico-PCR specificity check that produced
  `zip7_qpcr_primers.json`. Transcriptome DBs: `../offtarget/fetch_db.sh`.
