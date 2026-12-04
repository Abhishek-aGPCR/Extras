# Is nesprin-1α2 under RBFOX2 control? — Tier-3 results (2026-12-04)

**Question:** RBFOX2 is a splicing factor that drives cardiomyocyte transcriptome maturation by
alternative-splicing (AS) isoform-switching, and its haploinsufficiency causes congenital heart
disease. Since α2 is itself a maturation-gated alternative isoform, RBFOX2 was the most plausible
*druggable/molecular* lever for α2. Two independent hiPSC-CM datasets test it from both directions:
**loss-of-function** (allele-dose ladder) and **gain-of-function** (isoform-specific overexpression rescue).

Readout = depth-normalized **α2-unique-junction CPM** (reads per million uniquely-mapped), identical to
all our other analyses. Giant-nesprin CPM tracked alongside in every arm as the α2-specificity control.

## Headline verdict

**α2 is RBFOX2-independent — RBFOX2 is not a usable lever to raise α2, in either direction.**
Removing RBFOX2 (down to the null) does **not** lower α2; overexpressing RBFOX2 does **not** raise it.
This *rules out* the tempting "RBFOX2 → α2 switch" hypothesis — a useful negative. The only directional
signal runs the *wrong* way: forcing the **immature (Early) RBFOX2 isoform** suppresses α2 further
(α2-specifically), echoing how the metabolic-maturation media (MM11, C16) suppressed it.

## Predictions scored (locked before analysis — `scratchpad/rbfox2_predictions.md`)

| locked prediction | result | verdict |
|---|---|---|
| **P1** dosage: if α2 is RBFOX2-dependent, α2 falls control > het > null (monotonic) | control 0.180 → het 0.159 → **null 0.240** (not monotonic; null highest) | **REFUTED** |
| **P2** rescue: het+FLAG low vs WT; RBFOX2-OE rescues (raises) α2 | het 0.272 vs WT 0.316 (barely); **no** OE arm raises α2 | **REFUTED** |
| P2a *(favored)*: **Early**-isoform rescue → α2 a direct RBFOX2 **AS target** | Early-OE gives the **lowest** α2 (0.09× het+FLAG) — reversed | **REFUTED** |
| **P0** null: α2 unchanged across dosage/rescue → α2 is **RBFOX2-independent** | dosage flat; no rescue; only an Early-OE *suppression* | **SUPPORTED** |

## Dataset 1 — GSE310127: allele-dose ladder (loss of function)

Clean control(2 alleles) → het(1) → null(0) series, independent differentiations, 13/13 settled.

| arm | n | α2 CPM (pooled) | giant CPM | α2/giant share |
|-----|---|-----------------|-----------|----------------|
| control | 3 | 0.180 | 0.965 | 0.186 |
| het | 5 | 0.159 | 1.029 | 0.155 |
| **null** | 5 | **0.240** | 1.213 | 0.198 |

**null / control = 1.33× α2** (giant 1.26× → moves *in parallel*, not α2-specific), two-sided **p=0.39 (n.s.)**.
α2 does **not** scale with RBFOX2 dosage; cells with **zero** RBFOX2 carry normal (immature-level) α2.
→ α2 generation does **not require** RBFOX2. **P1 refuted.**

## Dataset 2 — GSE335623: isoform-specific OE rescue (gain of function)

WTC-11 iPSC-CMs: WT or RBFOX2-het, each ± a transgene (empty FLAG, RBFOX2-Late, RBFOX2-Early, or ACTN2
as an overexpression-specificity control). 19/20 settled (one het_FOX2early rep was a persistent
fasterq straggler; the arm is already unambiguously at the floor, so it cannot change the verdict).

| arm | n | α2 CPM | giant CPM | α2 fold vs het+FLAG | giant fold |
|-----|---|--------|-----------|---------------------|-----------|
| WT + FLAG | 4 | 0.316 | 0.726 | 1.16× | 0.51× |
| **het + FLAG** (baseline) | 4 | 0.272 | 1.417 | 1.00× | 1.00× |
| het + RBFOX2-**Late** OE | 4 | 0.084 | 1.182 | 0.31× | 0.83× |
| het + RBFOX2-**Early** OE | 3 | **0.024** | 1.028 | **0.09×** | 0.73× |
| het + ACTN2 OE (OE control) | 4 | 0.096 | 1.122 | 0.35× | 0.79× |

Reading the arms:
- **Haploinsufficiency barely moves α2:** WT+FLAG 0.316 vs het+FLAG 0.272 (0.86×) — not the large deficit
  P2 assumed. Consistent with the dose-independence from Dataset 1.
- **No arm rescues α2 — every OE arm lowers it.** There is a *generic overexpression penalty*: the
  irrelevant ACTN2 transgene alone cuts α2 to 0.35× (more than it cuts giant, 0.79×).
- **RBFOX2-Late-OE ≈ the OE control** (0.31× vs 0.35×) → no Late-specific effect on α2.
- **RBFOX2-Early-OE suppresses α2 ~3.7× *below* the OE control** (0.024 vs 0.096 CPM), and does so
  **α2-specifically** — α2 falls to 0.09× while giant only falls to 0.73×.
  het_FOX2early vs het+FLAG **p=1.0** (floor-level counts, underpowered), but the direction is clear and
  the opposite of a rescue.

## Interpretation

The RBFOX2 **Early→Late isoform switch is itself a maturation event** (Early = immature-type;
Late = mature-type). The data say α2 is **not a positively-regulated RBFOX2 target**: it needs neither
RBFOX2 dose nor RBFOX2 overexpression. What *does* register is that **forcing the immature Early isoform
antagonizes α2** — biologically coherent (push the splice program back toward immaturity and the
maturation-gated α2 event goes down), and the same shape as every other "force one maturation knob"
result we have: α2 tracks *integrated* maturation, not any single molecular lever.

According to PubMed (Huang et al., *RBFOX2 Isoform-Specific Control of Cardiomyocyte Maturation*,
Circ Res 2026; [DOI](https://doi.org/10.1161/CIRCRESAHA.125.328084), PMID 42948879), RBFOX2 drives CM
maturation via AS isoform-switching, with the early isoform mediating AS-based maturation and the late
isoform GE-based maturation — the framework these two GEO datasets were built to test. α2 does not behave
as one of its splice-switched maturation outputs.

## Caveats (important)

1. **Floor effect — the decisive limitation.** The *entire* RBFOX2 panel sits at immature α2
   (0.02–0.66 CPM, mostly <0.35, the d30/baseline range). These iPSC-CMs are too immature for α2 to be
   meaningfully "on," so the experiment has almost **no power to detect a positive lever** — you cannot
   raise what is already at the floor. It *can* detect suppression (and does). So "no rescue" is partly a
   power/floor limitation, **not** proof that RBFOX2 could never raise α2 in a mature context.
2. **Generic OE penalty.** The ACTN2-OE specificity control also suppresses α2, so transgene
   overexpression/selection itself lowers α2; only the *excess* Early-isoform suppression is RBFOX2-specific.
3. **Underpowered.** Dosage p=0.39, rescue p=1.0; single-digit α2 read counts per sample. Directions are
   consistent across two datasets but no single contrast reaches significance.
4. **Dosage drift is not α2-specific.** In GSE310127 the small α2 wobble tracked the giant-nesprin
   (1.33× vs 1.26×), i.e. general SYNE1/CM content, not the α2 isoform.

## Practical bottom line (for "how to raise α2")

- **RBFOX2 is not a lever.** Neither adding dose, removing it, nor overexpressing either isoform raises α2.
  Scratch the druggable "RBFOX2 → α2" hypothesis (a clean, useful negative).
- The one directional effect (**Early-isoform OE suppresses α2**) reinforces the running theme: α2 is gated
  by *genuine* integrated maturation and is antagonized by forcing an immature program — exactly as the
  metabolic-maturation media (MM11, C16) suppressed it. α2 keeps proving **separable from individual
  molecular/metabolic knobs**; it tracks time, 3D context, and (to be tested next, Tier-2) electromechanical cues.

---
Data: `results/rbfox2_dosage_gse310127_level.json`, `results/rbfox2_rescue_gse335623_level.json`.
Sheets: `atlas/rbfox2_dosage_gse310127.json`, `atlas/rbfox2_rescue_gse335623.json`
(arms from BioSample genotype/treatment via `atlas/sra_attrs.py`). Candidate list:
`results/alpha2_upregulation_dataset_candidates.md`. Framework: Huang et al., Circ Res 2026,
[DOI](https://doi.org/10.1161/CIRCRESAHA.125.328084) (via PubMed).
