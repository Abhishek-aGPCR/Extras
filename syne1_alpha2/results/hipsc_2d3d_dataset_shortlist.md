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
| **GSE116464** | PRJNA478596 | 33 | paired | ~27M | Giacomelli/Mummery (Cell Stem Cell 2020): 2D CM monolayer (CM_1-3) vs 3D microtissues (CM±EC±CF) | ✅ matched (3D is multicellular) | recommended next |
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
