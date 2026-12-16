# ZIP7 miR-E guides — genome-wide (transcriptome) off-target screen

*2026-12-16. Screens the three pan-species ZIP7 guides (sh1/sh2/sh3) + scramble for
near-perfect antisense off-targets — the cleavage-pathway RNAi risk. Reproducible from
`knockdown/offtarget/scan_offtargets.py`.*

## Method

For each 22-nt guide we searched the **sense target** it silences (= reverse-complement of the
guide) against **every RefSeq mRNA** in human, mouse and rat, allowing **≤ 3 mismatches**. The
transcriptome — not the genome — is the right reference: an intronic/intergenic genomic match is
never transcribed and cannot be silenced. A pigeonhole chunk-seed (each 22-mer split into 4 blocks
of 6/6/5/5; ≤ 3 mismatches ⇒ at least one block is exact) makes the ≤ 3-mm search **exhaustive**,
not heuristic. Each mismatch is mapped to its guide position and we flag whether the **seed
(guide positions 2–8)** stays intact — a seed-intact near-match is the higher-risk case.

**Databases** (RefSeq mRNA; transcript sequences are assembly-independent, so vintage is irrelevant):
UCSC `hg38` refMrna (70,866), `mm10` refMrna (42,995), `rn6` refMrna (18,451).

## Result — one line

| guide | on-target (0 mm) | non-ZIP7 off-targets ≤3 mm | verdict |
|---|---|---|---|
| **ZIP7-sh1** *(lead)* | all 7 ZIP7 transcripts | **none** (human + mouse + rat) | **clean** |
| **ZIP7-sh2** | all 7 ZIP7 transcripts | **none** (human + mouse + rat) | **clean** (antisense); keep the `UGUGU` caveat |
| **ZIP7-sh3** | all 7 ZIP7 transcripts | 3 hits, **all 3 mm**, none human, none paralogs | good; one seed-intact rat hit (see below) |
| shSCR (control) | — | **none** in any species | validates the scan |

"All 7 ZIP7 transcripts" = human **SLC39A7 variants 1 + 2 + 3** (NM_006979, NM_001077516,
NM_001288777), mouse **Slc39a7** ×2 (NM_008202, NM_001077709), rat **Slc39a7** ×2 (NM_001008885,
NM_001164744). Every guide hits all seven at 0 mismatches — i.e. pan-species **and** pan-isoform,
including the two human variants beyond the one I had checked by hand.

## The only off-targets: ZIP7-sh3, all at 3 mismatches

| species | gene | transcript | mm | mismatch guide-pos | seed 2–8 | risk |
|---|---|---|---|---|---|---|
| mouse | **Col9a3** (collagen IX α3) | NM_009936 | 3 | 1, 2, 9 | **disrupted** (pos 2) | low |
| rat | **Ric8a** (GEF) | NM_001100520 | 3 | 1, 15, 22 | intact | low–moderate |
| rat | **Adhfe1** (Fe-ADH) | NM_001025423 | 3 | 4, 13, 21 | **disrupted** (pos 4) | low |

- **None are SLC39A paralogs (ZIP1–14)** — the main a priori worry — and none are human.
- *Col9a3* and *Adhfe1* carry a seed mismatch → cleavage- and seed-silencing both unlikely.
- *Ric8a* keeps the seed but has mismatches at the terminal (1, 22) **and** the 3′-supplementary
  position 15; cleavage-type knockdown needs near-perfect 3′ pairing, so this is low–moderate, and
  rat-only. If rat is a key model for you, qPCR *Ric8a* alongside *Slc39a7* when you use sh3.

## Ranking (combining this with the earlier design flags)

1. **sh1 — lead.** Perfect pan-species/pan-isoform on-target and a *genome-wide-clean* antisense
   profile (zero non-ZIP7 transcripts within 3 mm, all three species), with no `UGUGU` motif.
2. **sh2 — equal on off-target**, but it carries the `UGUGU` immunostimulatory motif, so sh1 wins.
3. **sh3 — best independent-site confirmer.** Clean in human and mouse (its three off-targets are
   all rat/mouse, 3 mm, non-paralog); ideal as the second, non-overlapping shRNA to prove an
   on-target phenotype. Note *Ric8a* if working in rat.

## Limitations (read before trusting this as "fully clean")

- This screens the **near-perfect antisense / cleavage** axis. It does **not** exhaustively screen
  **seed-mediated (miRNA-like) 3′UTR** off-targets, the pervasive 6–7-mer-seed class — use a
  dedicated tool (siSPOTR, or TargetScan-style seed matching) for that. We report seed-intact
  status per near-match as a partial proxy only.
- **Rat RefSeq is less complete** (18k transcripts vs 70k human): lower sensitivity in rat — fewer
  transcripts to hit but also some rat genes may simply be absent from the DB.
- **Passenger-strand** off-targets are not separately enumerated (guide-loading asymmetry makes
  these minor); the scanner can be pointed at the passenger if you want that too.

## Reproduce

```bash
# 1. databases (see fetch_db.sh)
bash knockdown/offtarget/fetch_db.sh /path/to/dbdir
# 2. scan (DB FASTAs are third-party → run isolated, paths as args)
python3 -I knockdown/offtarget/scan_offtargets.py \
  knockdown/zip7_knockdown_constructs.json \
  /path/to/dbdir/human/refMrna.fa.gz /path/to/dbdir/mouse/refMrna.fa.gz /path/to/dbdir/rat/refMrna.fa.gz \
  > knockdown/offtarget/zip7_offtarget_raw.json
# gene names for hit accessions: NCBI E-utilities esummary (db=nuccore)
```
`zip7_offtarget_results.json` is the cleaned, annotated output (on-target list + off-target table
per guide). Accession→gene resolution via NCBI E-utilities esummary.
