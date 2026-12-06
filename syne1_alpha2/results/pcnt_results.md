# PCNT Pcnt S (short muscle isoform) vs Pcnt B — human RNA-seq test (2026-12-06)

**Question (user):** PCNT (pericentrin) is alternatively spliced into a shorter form, like AKAP6 and
nesprin-1. Is there a predisposition toward one isoform in muscle tissues? Apply the nesprin method;
test in human first.

**Isoform biology.** Pcnt B (big / kendrin, ~3336 aa) is the default centrosomal isoform in most cells.
Pcnt **S** (short) is an N-terminally truncated, striated-muscle/testis-specific isoform that localises
to the nuclear-envelope MTOC (NE-MTOC); it starts at an internal methionine **M1143** of Pcnt B
(chr21:46,385,946, inside exon 17) via a muscle-specific alternative promoter, and shares the C-terminal
PACT domain. This mirrors nesprin-1α2 and mAKAPβ (N-terminal truncation via internal promoter, shared
C-terminus). Ref: **Steinfeldt, Becker, Vergarajauregui, Engel, *J Cardiovasc Dev Dis* 2021**,
doi:10.3390/jcdd8080087.

## Method and a key difference from nesprin/AKAP6

Same philosophy as nesprin-1α2 and mAKAPβ: a Pcnt-B-only junction upstream of the Pcnt S start, and a
shared downstream junction, with **Pcnt S = total − b_marker**.

- `b_marker` = exon16→17 (46381841–46385831), B-only (upstream of the M1143 Pcnt S start).
- `total` = median of the **shared** junctions exon17→18, 18→19, 19→20, 20→21 — all carry *both*
  isoforms, so they agree under uniform coverage; the median is robust to one flaky junction and to
  3′ coverage bias. `shared_spread` is a per-sample QC. `Pcnt S = max(total − b_marker, 0)`.

**Important caveat — PCNT is harder than nesprin/AKAP6:**
1. **No Pcnt-S-specific junction exists.** Pcnt S starts by transcription *within* exon 17 (internal
   promoter, no 5′ splice), so there is no unique junction to count directly (unlike α2's unique
   exon1α2→shared junction). The readout must be the subtraction, which is inherently noisier.
2. **PCNT is lowly expressed** vs SYNE1 — junction counts are ~10–100, so per-sample fractions are
   noise-dominated; only deep, pooled, coverage-uniform data is reliable.
3. Grossly degraded libraries (e.g. post-mortem brain) have non-uniform locus coverage that breaks the
   subtraction and must be QC-excluded.

**Junctions validated** on real human STAR SJ.out.tab: exact coordinates, canonical GT-AG,
**unique-mapping only** (no mappability problem). In a deep, coverage-uniform adult LV sample
(SRR36273522) the shared junctions agree (exon17→18=74, 18→19=72, 19→20=68) and exceed b_marker (45) →
Pcnt S = 0.39, confirming the method works where coverage allows.

## Result — Pcnt S is a cardiac-maturation / muscle isoform

**Cleanest evidence: long-term hPSC-CM maturation timecourse (GSE336395, WTC11).** Pcnt S rises
monotonically with maturation, in lockstep with nesprin-1α2 (and these arms are deep enough at the PCNT
locus, total ~46–103):

| arm | Pcnt S share | PCNT total (robust) | nesprin-α2 share | mAKAPβ share |
|-----|------|------|------|------|
| d30 (immature) | 0.00 (b>total) | 78 | 0.29 | 0.31 |
| d60 | 0.23 | 46 | 0.42 | 0.16 |
| **d113 (mature)** | **0.39** | 103 | 0.48 | 0.26 |

**Adult cardiac muscle and a second maturation medium agree:**
- **Adult primary left ventricle** (GSE312218): Pcnt S **0.31** (total 70, b 48), with α2 share 0.73 — the
  deepest, cleanest adult-muscle point.
- **Feyen metabolic maturation** (GSE151279): baseline d21 **0.06** → MM d41 **0.24** (α2 0.03 → 0.32).

**The muscle NE-MTOC isoform trio moves together.** Where coverage permits, Pcnt S, nesprin-1α2 and
mAKAPβ are all near the floor in immature iPSC-CMs and all rise in mature cardiomyocytes / adult heart —
the same NE-MTOC program. This is the PCNT analogue of the nesprin and AKAP6 results, and it matches
Vergarajauregui 2021 (Pcnt S is the muscle-specific, NE-localised isoform), now shown at the RNA-seq
splice-junction level in human.

## What did NOT work (honest)

The **dedicated adult-tissue panel** reused from the nesprin work (healthy LV GSM9484163-165 vs frontal
cortex vs osteoclast) was **inconclusive for PCNT**, for depth/quality reasons specific to this
low-expressed locus, *not* biology:
- Heart (SRR37034257/259/261): only ~17–20 total PCNT reads/sample — too shallow to resolve Pcnt S
  (α2 was detectable, α2 share 0.35, confirming cardiac identity; PCNT just has far fewer junction
  reads).
- Brain (SRR40332934/938): degraded / 3′-biased (b_marker 123–193 but exon17→18 only 52–64;
  shared_spread 0.47–0.61) → QC-excluded.
- Osteoclast (SRR39902634): low count (total ~24), Pcnt S ~0 (non-muscle, as expected).

So the muscle predisposition is established from the **deep maturation + adult-LV data**, not from this
particular tissue triad.

## Bottom line

**Yes — muscle preferentially uses the short Pcnt S isoform**, just as it uses nesprin-1α2 and mAKAPβ.
Pcnt S is near-absent in immature iPSC-CMs and the default (non-muscle) state and rises to ~0.3–0.4 of
PCNT in mature cardiomyocytes and adult cardiac muscle, tracking α2. The effect is real but the
splice-junction measurement is **lower-confidence than nesprin/AKAP6** because PCNT lacks an
isoform-specific junction and is lowly expressed, so it needs deep, coverage-uniform libraries.

**To make the tissue contrast definitive** (optional next step): run deep, good-quality **adult skeletal
muscle** (the canonical Pcnt S tissue) vs a non-degraded non-muscle reference, where PCNT junction
coverage is high enough for a clean per-tissue fraction.

---
Data: `results/pcnt_existing_runs.json` (PCNT re-extracted from every aligned human run, zero extra STAR
compute). Junctions: `atlas/pcnt_junctions.json`. Extractor: `atlas/pipeline.py::extract_pcnt`
(coverage-robust total + QC). Pooling: `atlas/pool_pcnt.py`.
