# Does KDM5 inhibition raise nesprin-1α2? — Tier-3 molecular test (2026-12-04)

**Question:** KDM5 (H3K4me1/2/3 demethylase) is a chromatin regulator of cardiomyocyte maturation.
The screen asks whether its small-molecule inhibitor **C70** changes nesprin-1α2 — a late cardiac
maturation isoform — in iPSC-CMs.

**Dataset:** GSE250210 (PRJNA950177) — *"Histone demethylase KDM5 regulates cardiomyocyte maturation
by promoting fatty acid oxidation, oxidative phosphorylation, and myofibrillar organization."* Human
iPSC-CMs, paired-end RNA-seq, 3 replicates/arm: **C70** (KDM5i) vs **DMSO** (vehicle) vs untreated
**Control**. Arms assigned by sample title (BioSample fields are generic Gibco cell-line boilerplate).

Readout = depth-normalized **α2-unique-junction CPM** (reads per million uniquely-mapped), with giant
nesprin as the α2-specificity control and AKAP6/mAKAPβ (the muscle NE-MTOC scaffold) from the same
alignments.

## Headline verdict

**No — and the dataset cannot test the lever anyway.** Two independent reasons:

1. **α2 is at the detection floor in every arm.** Despite adequate depth (~30–35M uniquely-mapped),
   α2 is 0–4 reads per sample (pooled CPM ≤0.13), *including the DMSO and untreated controls*. The
   cardiac α2 program has not switched on in these (immature) iPSC-CMs, so there is no dynamic range
   to detect any effect. The **muscle scaffold mAKAPβ is likewise absent** (β≈0 in 8/9 samples) —
   independent confirmation these cells have not run the striated-muscle NE-MTOC program.
2. **KDM5 inhibition is the wrong direction.** The study's own finding is that KDM5 *promotes*
   maturation (FAO, OXPHOS, myofibrillar organization). Inhibiting it (C70) therefore *blocks*
   maturation — the opposite of what would raise a maturation marker like α2.

The measured C70/DMSO contrast is a non-significant floor wiggle: **1.32× (giant 0.89×), p=1.0**.

## Per-arm (depth-normalized)

| arm | n | α2 reads (pooled) | α2 CPM | giant CPM | mAKAPβ |
|-----|---|-------------------|--------|-----------|--------|
| untreated Control | 3 | 1+3+4 = 8 | 0.085 | ~1.0 | ≈0 |
| DMSO (vehicle, ref) | 3 | 4+0+0 = 4 | 0.041 | ~1.1 | ≈0 |
| C70 (KDM5i, test) | 3 | 1+2+1 = 4 | 0.054 | ~1.0 | ≈0 |

Per-sample α2 (reads / uniquely-mapped): C70 1/8.2M, 2/34.1M, 1/31.4M · DMSO 4/30.6M, 0/31.6M,
0/35.0M · Control 1/30.8M, 3/32.7M, 4/30.6M. Every value sits at the 0–4-read floor.

## Interpretation — fits the screen's rule

This is the same lesson as every other single-knob test, from a chromatin angle:

- **No single molecular manipulation raises α2.** KDM5 inhibition joins RBFOX2 dosage/overexpression
  (Tier-3) and the physical/chemical cues (Tier-2) as single interventions that do **not** raise α2.
- α2 requires **integrative maturation** (culture time, 3D context, α2-permissive media). A chromatin
  regulator that *drives* maturation (KDM5) is a reasonable *upstream* node, but **inhibiting** it
  cannot raise a maturation marker, and the immature iPSC-CMs used here never reach the α2-expressing
  state to begin with.

## Caveats

1. **Uninformative floor, not a clean negative.** Like GSE201437 (shallow EHT), α2 lacks dynamic range
   here — but for a different reason: depth is adequate (~30M); the cells are simply too immature to
   express α2. The 1.32× is noise (4 vs 4 reads).
2. **Direction.** A *gain* of KDM5 activity, or a maturation push that acts partly through KDM5, is the
   on-thesis direction; C70 (loss of function) is the wrong sign to test "raises α2."
3. **mAKAPβ absolute level** is approximate (α-marker vs total junctions differ in mappability); here
   it floors to ≈0, read as "no detectable muscle mAKAPβ," consistent with the immature state.

## Practical bottom line

KDM5 inhibition is **not** an α2 lever (wrong direction, and untestable in these immature iPSC-CMs).
The robust ways to raise α2 remain the **integrative** ones — culture time (d100+), 3D context, and
α2-permissive media.

---
Data: `results/kdm5_gse250210_level.json`. Sheet: `atlas/kdm5_gse250210.json`
(arms from sample titles via `atlas/sra_attrs.py`). Rolled into the viewer's **α2 levers** tab
(`results/alpha2_upregulation_screen.json`, `atlas/build_screen.py`).
Study: GEO GSE250210 — *Histone demethylase KDM5 regulates cardiomyocyte maturation…* (Homo sapiens).
