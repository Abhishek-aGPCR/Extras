# Candidate datasets for "what raises nesprin-1α2" (compiled 2026-12-04)

Goal: find interventions that **increase α2 levels**. This shortlist is power-vetted for our
α2-unique-junction assay and annotated with the specific α2 question each dataset can answer.

## What we already know raises α2 (prior analyses in this repo)
- **Maturation/age is the base driver** — α2 and akap6 (NE-MTOC components) switch on together as
  hiPSC-CMs mature (d20 low → ~d62 high).
- **3D stromal co-culture** raises α2 *level* per RNA (GSE116464, 5.1× on the depth-normalized metric).
- **Medium can decouple α2 from maturation** — standard maintenance media (iCell/STEMCELL/RPMI+B27)
  give high α2, but the algorithm-optimized **"C16" metabolic medium SUPPRESSED α2** to baseline even in
  mature 2D cells (Callaghan = GSE214617 = PRJNA886404, already analyzed). **Key caveat: "maturation
  media" are NOT automatically α2-raising** — this is the open tension the metabolic-media runs below test.

## Method
NCBI GEO (`db=gds`) sweep across 6 lever axes → 89 real series; power-filtered via SRA
(want **PAIRED, ≥25M median spots, ≥75 bp, bulk** — the GSE209997 lesson: α2's rare 5′ junction needs
depth + PE, and 3′-biased scRNA-seq can't see it). Scripts: `scratchpad/geo_discover.py`,
`sra_power2.py`, `geo_designs.py`. Only powered + on-target datasets are listed.

## Powered, relevant candidates (ranked by relevance to "increase α2")

### Tier 1 — actionable maturation protocols (direct "do X → more α2?")
| GSE | BioProject | n | assay | design (arms) | α2 question |
|-----|-----------|---|-------|---------------|-------------|
| **GSE151279** | PRJNA635378 | 10 | PE 26M 300bp | baseline d21 → 3wk **RPMI/B27 vs Metabolic-Maturation-Media** (d41), ~3/arm | Does a metabolic maturation medium **raise or (like C16) suppress** α2 vs RPMI/B27? ← **best first test** |
| **GSE336395** | PRJNA1481535 | 11 | PE 42M 300bp | long-term culture **d30 → d60 → d113** (WTC11) | Does sustained maturation keep raising α2 (base lever), and where does it plateau? |
| **GSE312218** | PRJNA1372691 | 24 | PE 26M 300bp | **MM11** adult-like medium + immature/mature + d35/60/100 + **primary LV/RV** | Adult-like-medium effect, plus an **adult-heart α2 ceiling** reference |

### Tier 2 — specific physical / chemical cues
| GSE | BioProject | n | assay | design | α2 question |
|-----|-----------|---|-------|--------|-------------|
| **GSE290322** | PRJNA1227485 | 9 | PE 50M ~101bp | MM vs MM+nanopattern vs **MM+nanopattern+electrostim** (d42) | Which cue (medium / topography / e-stim) drives α2? (paper: e-stim is key) |
| **GSE201437** | PRJNA831794 | 14 | PE 36M ~101bp | **2×2 high/low Ca × ramped-pacing/none**, EHT | Is pacing and/or physiological Ca²⁺ an α2 lever? |

### Tier 3 — molecular regulators (mechanism / potentially druggable)
| GSE | BioProject | n | assay | design | α2 question |
|-----|-----------|---|-------|--------|-------------|
| **GSE335623** | PRJNA1479005 | 20 | PE 52M 300bp | WT vs **RBFOX2-het ± RBFOX2 Early/Late isoform overexpression** (rescue) | Is α2 **RBFOX2-controlled**? RBFOX2-Late-OE = a gain-of-function lever. SYNE1 is a plausible RBFOX2 splicing target (to be tested) |
| **GSE310127** | PRJNA1365176 | 13 | PE 45M 300bp | CTRL vs **RBFOX2-het vs RBFOX2-null** (dosage) | Does α2 scale with RBFOX2 dosage? |
| **GSE250210** | PRJNA950177 | 9 | PE 42M ~76bp | iPSC-CM ± **KDM5 inhibitor (C70)** vs DMSO | Is α2 dependent on KDM5 (H3K4 demethylase maturation regulator)? (loss-of-function direction) |

## Deprioritized (and why)
- **GSE350719** (QKI WT/KO, cardiogenesis d0–d8) — too early; α2 is a *late* maturation marker, ~0 at d8.
- **GSE329393** (RBM20 patient variants) — disease-variant contrast, not a maturation lever.
- **GSE93841** (SE 50bp), **GSE307782 / PRDM16** (SE, ~18M) — single-end/shallow; weak for the 5′ junction.
- scRNA-seq maturation atlases (e.g. **GSE200277**) — 3′-biased; cannot see the α2 5′ junction (the exact
  GSE209997 failure mode).

## Recommended run order
1. **GSE151279** — resolve the metabolic-media tension (does MM raise or suppress α2?).
2. **GSE336395** — confirm the maturation-time base lever at depth (d30→113).
3. **RBFOX2 pair (GSE335623 + GSE310127)** — test the molecular/druggable mechanism.

All runs use the existing atlas Galaxy α2-junction pipeline (`atlas/pipeline.py`); readout = α2-unique
**CPM (level)** per arm, identical to the GSE116464 / Callaghan analyses, so results are directly comparable.
