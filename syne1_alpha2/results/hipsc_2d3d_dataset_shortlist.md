# hiPSC-CM 2D-vs-3D datasets — vetted candidates for the α2 / akap6 junction analysis

Goal: test whether the finding *(2D monolayer → high nesprin-1α2 share; 3D engineered
tissue → high mAKAPβ, low α2-share)* reproduces across independent labs/platforms, ideally
in **matched within-study** 2D-vs-3D designs.

Feasibility filter: **human**, **bulk** RNA-seq (single-cell is too shallow per cell for the
rare non-canonical GC-AG α2 junction), enough depth + ideally paired-end. Found by GEO/SRA
search (scripts in scratchpad; eutils only — the GEO web host is blocked by the proxy).

| GEO | BioProject | n | layout | depth (median) | design | 2D-vs-3D? | status |
|-----|-----------|---|--------|----------------|--------|-----------|--------|
| **GSE209997** | PRJNA863293 | 12 | single | ~12M | hOCMT: **2D monolayer vs 3D organotypic microtissue, D30 & D50, triplicate** | ✅ matched, age-matched | **RAN → UNDERPOWERED (null)** |
| **GSE116464** | PRJNA478596 | 21 run | paired | ~27M | Giacomelli/Mummery (Cell Stem Cell 2020): 2D CM monolayer (CM_1-3) vs 3D microtissues (CM±EC±CF) | ✅ matched (3D is multicellular) | **RAN → 3D > 2D (direction REVERSED vs Callaghan)** |
| GSE229975 | PRJNA956913 | 36 | paired | ~33M | Perlecan: 2D maturation time course D0→D30 ± HSPG2-KO | ❌ (2D time course) | bonus — extends the time-course axis |
| GSE114976 | PRJNA473427 | 19 | single | ~21M | Radisic Biowire: ventricular/atrial ECT ± electrical stim | ❌ 3D-only (no internal 2D) | extra 3D points |
| GSE261628 | PRJNA1088134 | 26 | paired | ~20M | Biowire microtissues ± macrophages/fibroblasts | ❌ 3D-only | extra 3D points |
| GSE203102 | PRJNA838576 | 21 | single | ~36M | ERRγ agonist + mechanical stretch ECT, HCM mutants | ❌ 3D-only | extra 3D points |

## Recommendation
1. **GSE209997 (running)** — the cleanest test: same cells differentiated in 2D monolayer vs
   aggregated into 3D microtissues, at matched days D30 & D50. Directly isolates the format
   effect with age held constant. Only caveat: shallow single-end (~12M), mitigated by pooling
   triplicates (~36-45M per arm×day cell).
2. **GSE116464** — deep paired-end confirmation (2D CM vs 3D microtissue). Caveat: the 3D
   microtissues are multicellular (CM+EC+CF), so bulk α2/akap6 are diluted by non-CM cells;
   the CM-alone 2D arm is a clean cardiomyocyte reference.
3. **GSE229975** — not 2D-vs-3D, but a deep PE independent maturation time course to complement
   PRJNA1537832 (our existing d20→d50 series).

Our existing anchors: time course PRJNA1537832 (2D, d20→d50); condition screen PRJNA886404
(Callaghan et al., Nat Commun 2026; 2D monolayer vs 3D Biowire, d20+6wk).

## GSE209997 outcome (ran 2026-12-02): underpowered — null
STAR aligned fine (37k junctions genome-wide, 1,824 on chr6), but the whole SYNE1
locus carries only 17–19 junctions/sample (busiest 25 reads), and the α2/giant
junctions at chr6:152,164,326 are **0–1 reads in all 12 samples** (one 3D sample
had exactly 1 giant read). In our working datasets that junction runs 18–292.
Cause: shallow single-end (~12–18M) + low SYNE1 5′ coverage in these libraries →
the α2-share denominator (giant) is ~0, so α2-share is unmeasurable. The matched
2D-vs-3D design is ideal but the data cannot support the rare-junction assay.
Next option = **GSE116464** (PE, 27M, n=33): well-powered, but its 3D microtissues
are multicellular (CM+EC+CF) so α2-share needs the pure-CM arms (CM_1-3 vs CM-only
microtissues) to avoid non-CM giant-nesprin dilution.

### α2 *level* on GSE209997 — also unmeasurable (checked 2026-12-04)
Re-asked whether the denominator-free **LEVEL** metric (α2 reads / library size) could
rescue this matched design the way it rescued GSE116464. It cannot — and for a deeper
reason than the share's zero *giant denominator*: the α2 **numerator is flat zero by every
detection method** in all 12 samples. Per the stored runs (`atlas/runs/SRR206975{34..45}.json`):
α2-unique junction = 0 (12/12), α2 multi-mapped = 0 (12/12), α2 sequence-motif = 0 (12/12).
The entire α2/giant junction neighborhood carries **1 read across all 12 libraries** (a single
giant read in SRR20697543). LEVEL only helps a *healthy numerator with a distorted denominator*
(GSE116464: non-CM giant dilution) — here there is no α2 signal to normalize. Root cause is
library depth + 5′-poor single-end reads, not metric choice: you cannot normalize reads that were
never sequenced. The only α2-nonspecific thing measurable in these libraries is total SYNE1
gene-level (all isoforms pooled), and even that locus is read-sparse. **Both share and level are
definitively closed for GSE209997.**

## GSE116464 outcome (ran 2026-12-02): well-powered — DIRECTION REVERSED vs Callaghan
All 21 samples settled (0 errors). Pooled same-acceptor α2-share by arm
(`results/hipsc_2d3d_gse116464_alpha2.json`):

| arm | n | α2 / giant (pooled) | **α2-share** | akap6/sample |
|-----|---|---------------------|----------|-----------|
| 2D_CM (pure CM monolayer) | 3 | 11 / 89  | **0.110** | 62 |
| 3D_MT (CM+EC±CF microtissue) | 12 | 208 / 640 | **0.245** | 88 |
| 2D_EC (endothelial mono) | 3 | 0 / 90 | 0.000 | 1.7 |
| 2D_CF (fibroblast mono) | 3 | 0 / 101 | 0.000 | 2.7 |

**3D > 2D here**, the opposite of Callaghan (2D monolayer 41.5% ≫ 3D Biowire 12.8%).
Per-sample: 3D_MT median 0.273 vs 2D_CM median 0.069; Mann-Whitney exact two-sided
p≈0.048 (n=3 vs 12; one-sided 3D>2D p≈0.024). The pooled read-ratio (0.110 vs 0.245)
is the more stable estimate given n=3 in the 2D arm.

**Reconciliation — α2-share tracks maturation, not 2D/3D geometry:**
1. The 3D microtissues are multicellular; EC and CF carry giant nesprin (giant 90–101)
   but **zero α2** (both mono arms = 0.000), so blending them *dilutes* 3D α2-share
   downward. 3D still beats pure-CM 2D → the CMs inside the 3D tissue are markedly more
   α2-mature. This is Giacomelli/Mummery's own thesis (3D stromal co-culture enhances
   CM maturation).
2. The GSE116464 2D_CM (0.110) is far below the Callaghan 2D monolayer (0.415) → "2D
   monolayer" is not a fixed state; these CMs are simply less mature.
3. **akap6 is CM-specific here** (EC/CF ≈ 0: 1.7 and 2.7 per sample) and *undiluted* by
   non-CM cells, so its higher value in 3D (88 vs 62/sample) directly reflects more/
   more-mature CMs. Both NE-MTOC components (α2 **and** akap6) rise together in the
   more-mature 3D arm — consistent with NE-MTOC assembly increasing with maturation.

Net: the two studies disagree on geometry but agree on the axis — **maturation drives
α2-share**, which is the 3-factor model (format / medium / **age**) with age/maturation
shown to dominate format. Both 2D-vs-3D datasets are now consistent with a single
maturation-driven picture.

### α2 *level* (not share) — the denominator-free test (added 2026-12-03)
Since α2 is cardiomyocyte-specific, the fairer metric in this multicellular design is
**α2 abundance**, not share. Normalizing α2-unique reads to library size (uniquely-mapped
reads from STAR `Log.final.out`):

| arm | n | uniq-mapped (mean) | **α2 CPM** (pooled) | giant CPM |
|-----|---|--------------------|-----------------|-----------|
| 2D_CM | 3 | 29.0M | **0.127** | 1.02 |
| 3D_MT | 12 | 26.9M | **0.645** | 1.99 |
| 2D_EC | 3 | 27.5M | 0.000 | 1.09 |
| 2D_CF | 3 | 25.9M | 0.000 | 1.30 |

**α2 level is 5.1× higher in 3D microtissue than 2D CM** (pooled; 5.4× mean-of-samples;
Mann-Whitney exact two-sided p≈0.018; 10/12 of 3D exceed the top 2D_CM sample). Library
depth is uniform (22.6–31.5M) so depth is not the driver, and EC/CF = 0.000 CPM confirms
the readout is CM-specific. The **α2-share understated this (2.2×)** purely because giant
also rose 1.9× (the EC/CF contribution). ~~Because the 3D tissue has a smaller CM fraction,
5.1× is a lower bound on the per-cardiomyocyte α2 increase.~~ **[SUPERSEDED — see the
per-CM section below.** The premise was wrong: TNNT2 shows the 3D arm has *more* CM/
sarcomere content, so 5.1× is a **ceiling** inflated by CM content; the true per-CM increase
is ~2.2× and n.s. The level finding itself — *3D makes 5.1× more α2 per total RNA* — stands;
only the per-cardiomyocyte extrapolation was wrong.] The level comparison is the cleanest
single denominator-free statement from the dataset: *cardiomyocytes switch on α2 markedly
more in 3D stromal co-culture than in 2D monolayer* — direct support for maturation as the
driver. Depth/level block stored in `results/hipsc_2d3d_gse116464_alpha2.json`
(`alpha2_level_depthnorm`).

### Cross-check: the same level metric on Callaghan (added 2026-12-03)
Ran `atlas/alpha2_level_depth.py` on PRJNA886404 and regrouped medium-matched
(`results/hipsc_cm_conditions_level.json`). **RPMI+B27, 2D monolayer vs 3D Biowire:**
α2-share 52% vs 11% (2D 4.6×); α2-**level** 1.08 vs 0.26 CPM (**2D 4.1×**, MWU two-sided
p≈0.024). So — unlike GSE116464 — the level metric **tracks** the share here, because the
Callaghan Biowire is **CM-enriched** (its ~2× giant rise is CM-intrinsic, not non-CM
dilution). Two consequences: (1) the level metric changes the magnitude only where non-CM
cells dilute (GSE116464: share 2.2× → level 5.1×), and is a near-no-op in CM-enriched 3D
(Callaghan: 4.6× → 4.1×); (2) on the denominator-free level the two studies **still** point
opposite ways (Callaghan 2D>3D; GSE116464 3D>2D), so α2 *abundance* is a maturation
readout, not a geometry readout — the platform that wins is whichever matured the CMs more.
Bonus interaction: within **C16** medium the order flips even in Callaghan (C16 monolayer
0.07 vs C16 Biowire 0.31 CPM) because C16 suppresses 2D α2.

### α2 *per cardiomyocyte* (α2 / TNNT2) — the within-CM test (added 2026-12-03)
The most stringent CM-intrinsic metric: normalize α2-unique reads to **TNNT2** (pan-CM
marker), using the **16 exact MANE splice junctions** (ENST00000656932, GRCh38) — *not*
a whole-locus window, which the abutting neighbour gene **LAD1** contaminates (it inflated
the fibroblast/EC arms to 90–240 spurious "TNNT2" reads). Both α2 and TNNT2 are read only
from cardiomyocytes, so α2/TNNT2 cancels the CM fraction → α2 abundance per cardiomyocyte.
Specificity check (exact junctions): EC/CF arms = **383–538 TNNT2 reads total** vs
2×10⁵–1.9×10⁶ in CM arms → clean.

| dataset / arm | n | α2 | TNNT2 | TNNT2 CPM | α2/TNNT2 (×10⁴) |
|---|---|---|---|---|---|
| GSE116464 2D_CM | 3 | 11 | 213,572 | 2,458 | 0.515 |
| GSE116464 3D_MT | 12 | 208 | 1,871,112 | 5,804 | 1.112 |
| Callaghan 2D_mono | 3 | 71 | 37,851 | 573 | 18.76 |
| Callaghan 3D_biowire | 6 | 49 | 399,481 | 2,125 | 1.227 |

- **GSE116464: per-CM 3D/2D = 2.2×** (Mann-Whitney exact two-sided **p = 0.29, n.s.**).
- **Callaghan: per-CM 2D/3D = 15.3×** (Mann-Whitney exact **p = 0.024**, perfect separation).

**Correction to the α2-level section above.** This supersedes the line *"5.1× is a lower
bound on the per-cardiomyocyte α2 increase"* for GSE116464. That assumed the 3D microtissue
had *fewer* CMs (EC/CF dilution), so per-CM would be even higher. TNNT2 shows the **opposite**:
the more-mature 3D arm carries **2.4× more** TNNT2 per unit RNA than the 2D monolayer
(5,804 vs 2,458 CPM) — more/more-mature CMs, not fewer. So accounting for CM-sarcomere
content **reduces** the GSE116464 3D advantage from 5.1× (level) to 2.2× (per-CM), and it is
**no longer significant**. The 5.1× was a ceiling inflated by CM content, not a floor.

**Interpretation — α2 (NE-MTOC) and TNNT2 (sarcomere) are *separable* maturation axes.**
Because TNNT2 per CM itself rises with maturation, α2/TNNT2 asks the sharper question:
*is α2 elevated beyond the general sarcomere-maturation programme?*
- **Callaghan — yes, strongly.** The 2D monolayer makes **15× more α2 per unit sarcomere**
  than the Biowire. The Biowire has high TNNT2 (its mechanical/electrical conditioning
  drives *contractile* maturation) but low α2 → **NE-MTOC maturation is decoupled from
  contractile maturation, and the Biowire does not deliver it.**
- **GSE116464 — weakly / proportionally.** Per-CM α2 is only 2.2× and n.s., i.e. α2 rises
  roughly *in step* with sarcomere (TNNT2) in 3D stromal co-culture — 3D matures both
  modules together rather than α2 specifically.

Net: the per-CM view (the cleanest CM-intrinsic measure) says **α2 is separately regulated
from bulk contractile maturation** — it is not a passive mirror of sarcomere content. Which
platform drives α2 *specifically* differs by study (Callaghan 2D, robustly; GSE116464 3D,
weakly), reinforcing α2 as its own NE-MTOC maturation readout. Stored in
`results/hipsc_alpha2_per_cm_tnnt2.json`; reproducible via `atlas/alpha2_per_cm.py`.
