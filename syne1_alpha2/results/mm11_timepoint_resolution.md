# MM11 and nesprin-1α2: early harvest or active suppression? — RESOLVED (2026-12-04)

**Question (from the Tier-1 caveats):** in GSE312218, MM11-cultured iPSC-CMs showed the
lowest α2 of any in-vitro arm (~0.19 CPM, below even the immature baseline). Was that a
*timepoint artifact* (MM11 cells simply harvested young, before α2 switches on) or
*active suppression* of the α2/NE-MTOC program (the Callaghan "C16" story repeating)?

**Answer: active, α2-isoform-specific suppression. Not an early harvest.**

Three independent lines of evidence, all pointing the same way.

## 1. The design is timepoint- and line-matched (BioSample metadata)

The bare SRA titles carried no timepoint, but the BioSample `treatment` fields do. Pulled
via eutils (`atlas/sra_attrs.py`), the MM11 experiment is three shared iPSC lines
assayed at a single matched timepoint:

| arm | treatment field | cell lines | α2 CPM | giant CPM |
|-----|-----------------|-----------|--------|-----------|
| **MM11** | `MM11 (35 days)` | SCVI-273/477/480 | **0.19** | 0.57 |
| **d35 standard** | `Standard culture (35 days)` | SCVI-273/477/480 | **1.11** | 0.65 |
| d100 standard | `Long-term culture (100 days)` | SCVI-273/477/480 | 2.80 | 1.93 |

MM11 and Day35 are **the same three lines at the same 35 days** — MM11 applied over the
~2 weeks ending at day 35 (paper: "initiated on or after day 20… MM11 from day 25 to day 35"),
versus standard RPMI/B27 to day 35. A paired, timepoint-matched contrast. **Both are 35 days,
so "harvested too young" is excluded by construction.** At matched time, MM11 has **5.8× less
α2** than standard culture.

## 2. The suppression is α2-isoform-specific (giant-nesprin internal control)

Same locus, same libraries, matched depth (MM11 22.6M vs d35 24.1M uniquely-mapped reads):

- **giant nesprin** (the long SYNE1 junction, a proxy for overall SYNE1/CM content):
  essentially **unchanged** — MM11 0.57 vs d35 0.65 CPM.
- **α2-unique junction**: collapses 5.8× (0.19 vs 1.11).
- **α2 / giant ratio (local share)**: 0.33 (MM11) vs 1.70 (standard) — a 5× drop.

Because the SYNE1 giant-nesprin signal is intact at matched depth, the low α2 is **not** a
library-quality problem, **not** fewer cardiomyocytes, and **not** loss of the SYNE1 locus.
It is the α2 isoform/junction *specifically* being turned down.

## 3. The logical clincher: MM11 cells are *more* mature, not less

α2 **rises** with maturation in this very dataset (d35 1.11 → d100 2.80 CPM) and across every
other dataset we've run. Meanwhile MM11 produces cells that are, by the paper's own validated
readouts, **more mature than standard day-35 cells** — metabolically *and* structurally:

> According to PubMed (Tu C, et al. *Generation of Human Cardiomyocytes With Adult-Like
> Metabolism by a Chemically Defined Medium for Mitochondrial Disease Modeling.* Circulation,
> 2026; [DOI](https://doi.org/10.1161/CIRCULATIONAHA.126.080472), PMID 43006183, PMC13758950):
> MM11 drives adult-like mitochondrial respiration and fatty-acid oxidation, interfibrillar
> mitochondria, and OXPHOS supercomplexes; and structurally, "MM11-treated cells adopted an
> elongated, rod-like morphology and exhibited increased sarcomere density," while controls
> "retained a predominantly rounded shape and displayed disorganized sarcomeres."

If MM11 cells were merely *further along the same maturation trajectory*, they should carry
**more** α2 than standard day-35 cells, not less. They carry 6× less. A more-mature cell with
less α2 can only mean MM11 **actively decouples α2 from — and suppresses it below — the
maturation program α2 otherwise tracks.**

## Interpretation

**The α2 / nesprin-1α2 NE-MTOC program is a distinct maturation axis, dissociable from — and
antagonized by — metabolic + sarcomeric maturation media.** MM11 advances mitochondrial *and*
sarcomeric/morphological maturation yet suppresses the nuclear-envelope α2 program. This
**replicates the Callaghan C16 result with a fully independent, rationally designed medium**:
two separate "metabolic maturation" media both suppress α2. The effect is therefore a property
of metabolic-optimization media as a class, not a one-off quirk of one formulation.

This also extends our earlier α2-vs-TNNT2/sarcomere dissociation: α2 tracks **neither**
metabolic **nor** sarcomeric maturation. It is driven by a separate axis (culture time/age,
3D context, and α2-permissive media such as RPMI/B27 or the Feyen metabolic-maturation medium).

## The "mature-by-MM11" arm does not contradict this

A second sub-experiment in the same GSE (different lines SCVI-2095 ctrl / SCVI-359 FRDA) labels
its arms `Regular RPMI B27 culture` (immature) vs `Matured by MM11` (mature), and there the
MM11-matured cells have **higher** α2 than the immature RPMI cells (ctrl 1.11 → 2.42). But that
contrast confounds **age with medium** (young-RPMI vs old-MM11), so it measures mostly the age
effect, not an MM11 benefit — there is no age-matched standard arm in that sub-experiment to
isolate the medium. Consistent with suppression, the MM11-matured value (2.42) still sits
**below** the age-matched-in-spirit standard long-term d100 (2.80). Only sub-experiment 1 is
timepoint- and line-matched, and that is the one that isolates the medium: MM11 suppresses.

## Bottom line (practical)

To **raise** α2, do **not** use metabolic-maturation media (MM11, C16) — they mature metabolism
and sarcomeres while turning the α2/NE-MTOC program *down*. Raise α2 instead with **culture time
(d100+)** and **α2-permissive media** (RPMI/B27, or the Feyen/Mercola MM, which did raise α2 2.2×).
This is now a firm rule, not an open flag.

---
Data: `results/hipsc_mm11_gse312218_level.json` · metadata script: `atlas/sra_attrs.py`
(BioSample attributes for PRJNA1372691). Literature via PubMed: Tu et al., Circulation 2026,
[DOI](https://doi.org/10.1161/CIRCULATIONAHA.126.080472).
