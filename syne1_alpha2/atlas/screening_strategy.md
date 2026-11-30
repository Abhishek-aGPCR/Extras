# Expression atlas of AKAP6 and nesprin-1α2 — pre-specified study screening & analysis protocol

**Purpose.** Fix the inclusion/exclusion rules and quality cutoffs *before* screening any study, so that
shortlisting is unbiased, reproducible, and defensible. Nothing below is decided per-study after seeing the
result; studies are screened against these rules mechanically, and every include/exclude call is logged with its
reason in `atlas/inventory/`.

---

## 1. Biological scope

| Axis | Values |
|---|---|
| **Query 1** | **AKAP6** — gene-level expression |
| **Query 2** | **nesprin-1α2** — the isoform-specific **exon 1α2 → shared-exon splice junction**, with the **giant** junction (exon 127 → shared exon) as the internal positive control. Readout: **α2 share = α2 / (α2 + giant)**, plus α2 per 10 M reads and exon-1α2 coverage. |
| **Species** | human, mouse, rat, zebrafish |
| **Tissues** | brain, osteoclast, skeletal muscle, cardiac muscle — **plus any additional tissue identified in part (1)** |
| **Development** | embryonic/fetal → neonatal/larval → juvenile → adult → aged (species-specific bins, §5) |
| **hiPSC** (part 3) | human iPSC-derived cardiomyocytes (and other iPSC-derived tissues), binned by **differentiation day/week / maturation protocol** |

## 2. Critical data-type constraint (non-negotiable)

The α2 isoform is **defined by a 5′ splice junction** (exon 1α2). Detecting it **requires reads that span that
junction**, i.e. **full-length bulk RNA-seq**. Therefore:

- **INCLUDE:** bulk poly(A) or total RNA-seq with a **full-length** library prep.
- **EXCLUDE (cannot see the α2 junction):** single-cell / single-nucleus RNA-seq (10x, Drop-seq — 3′-biased),
  3′-tag / QuantSeq / Lexogen, 5′-only, CAGE, small-RNA, and any end-counting protocol.

AKAP6 gene-level could in principle use 3′ data, but for internal consistency the whole atlas uses one data type
(full-length bulk RNA-seq) so AKAP6 and α2 are measured on the same libraries.

## 3. Inclusion criteria (per study) — all must hold

1. Organism ∈ {Homo sapiens, Mus musculus, Rattus norvegicus, Danio rerio}.
2. Assay = RNA-seq, **bulk**, library source transcriptomic, **full-length** (poly(A) or total/ribo-depleted).
3. Layout: **paired-end preferred**; single-end accepted only if read length ≥ 75 nt.
4. Read length ≥ **75 nt** (so ≥ ~40 nt can fall on each side of a junction after trimming).
5. Tissue **and** developmental stage explicitly annotated (or unambiguously inferable from the paper).
6. Biological condition = **wild-type / healthy / untreated**, or a clearly-labelled WT/control arm within a
   perturbation study (only the WT/control samples are used).
7. **n ≥ 3** biological replicates in the WT/control group of interest.
8. Data public on SRA/ENA (FASTQ retrievable).

## 4. Exclusion criteria (any one excludes)

scRNA/snRNA-seq; 3′/5′-tag-seq, QuantSeq, CAGE, small-RNA; disease / mutant / treated samples with **no** WT arm;
pooled or ambiguous tissue; missing/ambiguous developmental stage; < 3 WT replicates; single-end < 75 nt; obvious
degradation flag where QC is available; amplified/low-input protocols known to distort splicing (e.g. some
SMART-seq variants are allowed only if full-length and flagged).

## 5. Developmental bins (species-specific)

| Bin | Human | Mouse | Rat | Zebrafish |
|---|---|---|---|---|
| embryonic | ≤ 8 wpc | E8.5–E18.5 | E-stages | ≤ 48 hpf |
| fetal / larval | 9 wpc–birth | — (use neonatal) | — | 3–29 dpf (larval) |
| neonatal / infant | 0–2 yr | P0–P21 | P0–P21 | — |
| juvenile | child (2–12 yr) | 3–6 wk | 3–6 wk | 30–89 dpf |
| adult | 18–60 yr | 8–24 wk | 10–24 wk | ≥ 90 dpf |
| aged | > 60 yr | > 18 mo | > 18 mo | > 18 mo |
| **hiPSC-CM** (human) | by **differentiation day** (e.g. d15, d30, d60, d90+) and/or maturation protocol (long-term culture, metabolic/hormonal, 3D/EHT, Biowire) | — | — | — |

## 6. Minimum evidence per cell

A claim about expression **level or dynamics** in a (species × tissue × timepoint-bin) cell requires
**≥ 3 independent studies** (distinct BioProjects / labs), each with n ≥ 3 WT replicates. Cells backed by only
1–2 studies are reported as **"provisional"** and visually flagged.

## 7. Per-sample quality cutoffs (QC gate)

| Metric | Cutoff | Action if failed |
|---|---|---|
| mapped reads | ≥ 20 M (≥ 10 M tolerated but flagged) | drop sample if < 10 M |
| STAR uniquely-mapped % | ≥ 60 % | drop |
| locus expressed | giant junction (control) detectable in the pooled group | if giant ≈ 0 too → report **"locus below sensitivity,"** NOT "α2 absent" |
| tissue identity | marker genes consistent (§8) | drop as mislabelled/contaminated |

## 8. Tissue-identity markers (QC, species-mapped orthologs)

- **Cardiac:** MYH6/MYH7, TNNT2, NPPA, MYL7/MYL2 (zebrafish myl7, myh6, tnnt2a).
- **Skeletal:** MYOD1, MYH1/2, ACTN3, MYLPF, CKM (zebrafish mylpfa, myod1, actn3).
- **Osteoclast:** CTSK, ACP5 (TRAP), NFATC1, OSCAR.
- **Brain/neuron:** RBFOX3 (NeuN), SNAP25, SYT1, GFAP (astro).
- Negative/cross-contamination checks as needed (e.g. cardiac MYH in a "skeletal" sample).

## 9. Junction-level counting rules

- A junction-spanning read is counted **once per fragment** (PCR/optical duplicates removed), with **≥ 8 nt on each
  side** of the junction; the junction is normalized to the best splice motif among equivalent positions.
- **α2 called:** ≥ 3 pooled junction fragments = **detected**; 1–2 = **trace**; 0 with giant present = **not detected**.
- Report **α2 share** with **Wilson 95 % CI**, α2 per 10 M reads, and mean exon-1α2 coverage.
- An exact k-mer across the α2 junction gives an alignment-free cross-check.

## 10. Analysis pipeline (on Galaxy — compute offloaded)

Per sample, as a Galaxy workflow (invoked via BioBlend):

1. **Faster Download and Extract Reads in FASTQ** (SRA accession → FASTQ) — on **scratch** object store.
2. **fastp** — adapter/quality trim, QC.
3. **RNA STAR** — 2-pass, to the species genome + Ensembl GTF; emit **SJ.out.tab** (splice junctions, incl. novel)
   and the coordinate-sorted BAM.
4. **featureCounts** (or **Salmon**) — AKAP6 gene quantification (counts + TPM).
5. **Extract junctions** — from `SJ.out.tab`, pull read counts at the **pre-computed α2 and giant junction
   coordinates** (per species, from the built gene models in `data/models_built.json`); the α2 junction is novel/
   unannotated so STAR must be run to report novel junctions.
6. **MultiQC** — aggregate QC.

**Storage discipline (per user):** all intermediates (FASTQ, BAM) live on **`s3_scratch_netapp01`** (temporary,
~2 TB) and are purged after extraction. Only the **final per-sample summary** (α2 & giant junction counts, AKAP6
TPM, QC metrics, identity markers) is copied to **permanent** storage (`files38`) and committed here.

## 11. GitHub organization

- `atlas/inventory/` — screened dataset inventory (TSV: species, tissue, timepoint bin, BioProject, n, layout,
  read length, assay, **include/exclude + reason**). The full audit trail of screening decisions.
- `atlas/results/` — per-group α2-share + AKAP6-TPM tables with CIs, per species × tissue × timepoint.
- `atlas/figures/` — atlas heatmaps / developmental trajectories.
- `atlas/workflows/` — the Galaxy workflow (.ga) definitions + the junction-extraction scripts.
- **Not committed:** raw FASTQ/BAM and large intermediates (stay on Galaxy scratch, then purged).

---

*Pre-specified. Changes to these rules after screening begins must be recorded here with a date and rationale.*
