# Expression atlas of AKAP6 and nesprin-1α2 (parts 1–3)

Compute is offloaded to **usegalaxy.eu** (BioBlend via `scripts/galaxy_client.py`); heavy
intermediates live on the **scratch** object store (`s3_scratch_netapp01`), only final per-sample
summaries are kept + committed.

## Layout
| path | what |
|---|---|
| `screening_strategy.md` | pre-specified inclusion/exclusion rules + QC cutoffs (frozen before screening) |
| `inventory/screen.py` + `*_runs.tsv` / `*_studies.tsv` | study screening + full audit trail (6 cells so far) |
| `build_junctions.py` → `junctions.json` | genomic coords of the α2 vs giant splice junctions per species |
| `pipeline.py` + `runs/<SRR>.json` | per-sample Galaxy RNA-seq pipeline (resumable, non-blocking) |
| `results/` | per-group α2-share + AKAP6 tables (to come) |

## The per-sample pipeline (`pipeline.py`)

**Phase 1 (built + validating): the α2-share readout.**
`fasterq-dump(SRR)` → `RNA STAR` (built-in index, **2-pass Basic**, `SJ.out.tab`) → extract the α2
and giant junction read counts from `SJ.out.tab` and report **α2 share = α2 / (α2 + giant)**.
No GTF is needed here: STAR reports every novel junction, and the α2 donor is GC-AG/novel. The α2
and giant junctions share one acceptor splice site with different donors (see `build_junctions.py`),
so STAR emits them as two distinct `SJ.out.tab` rows with the same intron end (+ strand) and
different starts. Counting uses uniquely-mapped junction reads (`SJ.out.tab` col 7).

**Phase 2 (next): AKAP6 + QC + paired-end.**
add `fastp` (trim/QC), a naming-matched Ensembl **GTF** + STAR **GeneCounts** for AKAP6 (and tissue
markers / normalization), paired-end wiring, and `MultiQC`.

Runs are **resumable**: `pipeline.py` keeps state in `runs/<SRR>.json` and each call either launches
the next ready step or reports what it's waiting on — so a run survives container restarts and never
blocks.

## Cross-species reference status (built-in STAR indexes on usegalaxy.eu)
| species | model assembly (junctions.json) | built-in index | status |
|---|---|---|---|
| zebrafish | GRCz11 | danRer11 | ✅ match |
| human | GRCh38 | hg38 | ✅ match (coords identical; chrom `chr6`↔`6` normalized) |
| mouse | GRCm39 | mm39 | ✅ match |
| rat | GRCr8 | rn6 (Rnor_6.0) only | ⚠️ mismatch — needs a history genome (GRCr8 FASTA) or a junction remap; `pipeline.py` refuses rat until reconciled |

## Validation
First run: `SRR37486194` (zebrafish, a WT control) — proves the chain end-to-end and the junction
extraction. Command: `python3 atlas/pipeline.py --srr SRR37486194 --species zebrafish` (repeat to poll).
