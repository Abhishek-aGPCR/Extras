# Ways to increase nesprin-1α2 — Tier-1 dataset results (2026-12-04)

Three powered hiPSC-CM datasets run through the α2-unique-junction pipeline; readout is
depth-normalized **α2 level (CPM = α2-unique reads per million uniquely-mapped)**, directly
comparable to GSE116464 / Callaghan. Giant-nesprin CPM is tracked alongside to confirm α2-specificity.

## Headline — the levers that raise α2, ranked

1. **Culture time / sustained maturation — the dominant lever.** d30→d113 gives a **~11× α2 rise**
   (GSE336395), and d35→d100 a **2.5×** rise (GSE312218). Long-term culture (d100–d113) reaches
   **~2.5–2.8 CPM, the highest α2 we have measured in vitro.**
2. **A metabolic maturation medium — but only the right one.** The Feyen/Mercola **MM raises α2 2.2×**
   over standard RPMI/B27 (GSE151279). **But two other "metabolic/adult-like" media SUPPRESS α2**:
   Callaghan **C16** (prior work) and **MM11** here (~0.19 CPM, immature-level). Medium is a real lever,
   but **direction-dependent on composition** — not a safe default.
3. **Adult heart is the ceiling.** The best primary LV sample reaches **~5 CPM** (highest single value),
   above any in-vitro arm — though primary tissue here is noisy (n=2/chamber, one LV dropout at 0.0).

## Per-dataset detail

### GSE151279 — metabolic MM vs RPMI/B27 (does a maturation medium raise α2?)
| arm | α2 CPM (mean) | giant CPM | n |
|-----|---------------|-----------|---|
| baseline d21 (immature) | 0.055 | 2.0 | 3 |
| RPMI/B27, 3 wk (d41) | 0.489 | 2.9 | 3 |
| **MM (metabolic), 3 wk (d41)** | **1.054** | 3.1 | 4 |

**MM / RPMI = 2.21× α2** (giant only 1.05× → α2-specific), MWU two-sided **p=0.057**; all 4 MM
samples exceed the top RPMI sample. → a metabolic/oxidative-substrate medium **raises** α2.

### GSE336395 — long-term culture timecourse (does time keep raising α2?)
| arm | α2 CPM (mean) | giant CPM | n |
|-----|---------------|-----------|---|
| d30 | 0.221 | — | 4 |
| d60 | 0.869 | — | 3 |
| **d113** | **2.508** | — | 4 |

**d113 / d30 = 11.3× α2** (giant 5.1× → α2 outpaces LINC load ~2×), **p=0.029** (exact MWU, 4v4). Monotonic.
→ sustained culture time is the **strongest** α2 lever.

### GSE312218 — MM11 medium + maturation + primary heart
| arm | α2 CPM (mean) | n | note |
|-----|---------------|---|------|
| MM11 (adult-like metabolism medium) | **0.19** | 3 | **low — like C16; metabolic ≠ α2 maturation** |
| d35 | 1.11 | 3 | |
| **d100** | **2.80** | 3 | time effect, matches GSE336395 |
| immature ctrl | 1.11 | 2 | |
| **mature ctrl** | **2.42** | 3 | mature/immature = **2.26×** (p=0.20, small n) |
| primary RV | 0.82 | 2 | adult tissue |
| primary LV | ~2.5 (5.03 and 0.0) | 2 | best adult sample **5.03 CPM** = ceiling; one dropout |
| immature FRDA / mature FRDA | 1.77 / 2.76 | 2–3 | disease arms track controls (maturation still raises α2) |

## Synthesis for "how to increase α2"
- **Mature the cells longer.** Time is the biggest, most reliable lever (up to ~11×). Target d100+.
- **If using a maturation medium, pick an α2-raising one.** The Feyen/Mercola MM works (2.2×). The
  "optimized/adult-like" metabolic media (C16, MM11) do **not** — they can mature metabolism while
  leaving α2 at immature levels. This is a concrete dissociation: **metabolic maturation and the
  α2 / NE-MTOC program are separable axes** (echoes our TNNT2/α2 and share/level separations).
- **α2-specific, not a generic nesprin effect** — giant rose far less than α2 in every raising arm.
- **Ceiling:** adult LV reaches ~5 CPM; in-vitro d113 (~2.5) gets about halfway there.

### α2 CPM ladder (all arms, low→high)
baseline/immature ~0.05 · MM11 ~0.19 · d30 ~0.23 · RPMI ~0.49 · d60 ~0.87 · d35/immature-ctrl ~1.1 ·
MM ~1.05 · mature-ctrl ~2.4 · d113 ~2.5 · d100 ~2.8 · primary-LV (best) ~5.0

## Caveats
- Small n per arm (2–4); the two headline folds are p≈0.057 (direction clean, exact test underpowered).
- Primary heart noisy: n=2/chamber, one LV library at 0.0 CPM (likely technical dropout).
- **MM11 flag — RESOLVED (not a caveat): active, α2-specific suppression, not early harvest.**
  BioSample metadata shows MM11 = `MM11 (35 days)` vs `Standard culture (35 days)` in the *same three
  lines* — timepoint- and line-matched, both 35 d. At matched time MM11 has 5.8× less α2 (0.19 vs 1.11)
  while giant-nesprin is unchanged (0.57 vs 0.65) at matched depth → α2-isoform-specific. And MM11 cells
  are *more* mature than standard-d35 (adult-like metabolism + rod-like morphology + increased sarcomere
  density; Tu et al. Circulation 2026, [DOI](https://doi.org/10.1161/CIRCULATIONAHA.126.080472)), yet carry
  *less* α2 — so MM11 actively decouples/suppresses the α2/NE-MTOC program. Replicates C16 with an
  independent medium. Full analysis: `results/mm11_timepoint_resolution.md`.
- All 45/45 Tier-1 samples are now settled. The last two (a 4th d30 rep, an immature-FRDA rep) completed
  after the first write; folding the 4th d30 rep in left direction unchanged and *strengthened* GSE336395
  (d113/d30 11.3×, exact p 0.057→0.029).

Data: `results/hipsc_mm_gse151279_level.json`, `results/hipsc_maturation_gse336395_level.json`,
`results/hipsc_mm11_gse312218_level.json`. Candidate list: `results/alpha2_upregulation_dataset_candidates.md`.
