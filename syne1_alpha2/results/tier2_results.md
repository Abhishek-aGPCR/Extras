# Do physical/chemical cues raise nesprin-1α2? — Tier-2 results (2026-12-04)

**Question:** α2 tracks *electromechanical* maturation, the axis that metabolic-maturation media (MM11,
C16) and the molecular regulator RBFOX2 all failed to move. Tier-2 tests the physical/chemical cues that
drive electromechanical maturation directly — **nanopatterning (topography), electrical stimulation,
ramped pacing, and physiological calcium** — the most on-thesis candidates for a defined α2 lever.

Readout = depth-normalized **α2-unique-junction CPM** (reads per million uniquely-mapped), with
giant-nesprin CPM as the α2-specificity control. Two hiPSC-CM datasets.

## Headline verdict

**No single physical/chemical cue produced a significant, α2-specific increase.** Nanopatterning gave a
weak non-significant bump (~1.3×); electrical stimulation added nothing; pacing and calcium did not move
α2 reliably. α2 again resists single-intervention levers — consistent with everything else we have run:
the cues that *do* raise α2 are **integrative** (culture time, 3D context, permissive media), not
individual knobs.

**Methodological note that mattered here:** in GSE290322 the α2/giant *share* appeared to rise
monotonically with each added cue — but that was an artifact of the giant-nesprin denominator *falling*
in the e-stim arm, not of α2 rising. On the primary depth-normalized **CPM** metric the monotonic rise
disappears. This is exactly why α2 CPM (not the share) is our primary readout, and why giant is tracked
in every arm.

## Dataset 1 — GSE290322: physical-cue escalation (the better-powered test)

WT iPSC-CMs, day42, 3 paired batches/arm, healthy depth (42–56M uniquely-mapped) and off-floor α2 counts
(11–31 reads/sample). Stepwise addition of cues: MM → +nanopattern (NP) → +nanopattern+electrostim (ES).

| arm | n | α2 CPM | giant CPM | α2/giant share | α2 vs MM |
|-----|---|--------|-----------|----------------|----------|
| MM (medium only) | 3 | 0.315 | 1.012 | 0.311 | 1.00× |
| MM + NP (nanopattern) | 3 | **0.404** | 1.154 | 0.350 | 1.31× |
| MM + NP + ES (+electrostim) | 3 | 0.365 | **0.793** | 0.461 | 1.16× |

Pairwise (exact MWU, n=3 each, all two-sided **p=0.70**):
- **MM → MM+NP (nanopattern): 1.31×** — a positive hint, not significant; driven partly by one high sample.
- **MM+NP → MM+NP+ES (add e-stim): 0.88×** — e-stim does **not** add to α2; if anything slightly lowers it.
- **MM → MM+NP+ES (full stack): 1.16×** — not significant.

The share's apparent monotonic climb (0.311 → 0.350 → 0.461) is produced by giant falling in the ES arm
(1.012 → 1.154 → **0.793**), i.e. a smaller denominator — **not** by α2 rising. The paper flags
electrostimulation as its key maturation driver; on the α2 junction specifically, **e-stim is not a lever.**
With good depth and off-floor counts, this is a reasonably-powered **null for a large cue effect** (n=3
still can't exclude a <~1.5× effect).

## Dataset 2 — GSE201437: 2×2 calcium × pacing in engineered heart tissue

WT iPSC-CM EHT (GM23338). **Underpowered:** shallow libraries (median ~22M uniquely-mapped) and 8/14
samples at α2=0; giant is also floored (0.1–0.27 CPM), so the whole SYNE1 locus is poorly sampled.

| arm | n | α2 CPM | giant CPM |
|-----|---|--------|-----------|
| LCNP (low Ca, no pace) | 4 | 0.147 | 0.105 |
| LCRP (low Ca, ramp pace) | 3 | 0.000 | 0.272 |
| HCNP (high Ca, no pace) | 3 | 0.254 | 0.111 |
| HCRP (high Ca, ramp pace) | 4 | 0.182 | 0.182 |

Main effects (pooled CPM; exact MWU, n=7 vs 7):
- **Pacing** (paced vs unpaced): α2 **0.56×** (giant 2.04×) — pacing does **not** raise α2; **p=1.0**.
- **Calcium** (high vs low): α2 **2.35×**, and α2-specific (giant 0.90×) — the only directional hint, but
  **p=0.62 (n.s.)**, riding on 2 of 7 samples amid many zeros.

No reliable lever; the one positive direction (high Ca) is underpowered and not significant.

## Synthesis — α2 keeps resisting single knobs

Across everything we've now run, a consistent rule has emerged:

| intervention class | effect on α2 | examples |
|---|---|---|
| **Integrative maturation** | **raises α2** (robust) | culture time/age up to **11×**; 3D co-culture **5.1×**; permissive media (Feyen MM) **2.2×** |
| Metabolic-maturation media | **suppress** α2 | MM11, C16 (adult-like metabolism, α2 down) |
| Molecular regulator (RBFOX2) | no raise (Early-OE suppresses) | Tier-3 |
| **Single physical/chemical cue** | **no significant raise** | nanopattern ~1.3× n.s.; e-stim none; pacing none; high-Ca 2.35× n.s. (this tier) |

α2 is driven by *integrated* maturation — time, three-dimensional context, and α2-permissive media — and is
remarkably unmoved by any single maturation knob tested in isolation, whether metabolic, molecular, or
electromechanical. For the practical goal of raising α2, the integrative levers remain the answer.

## Caveats

1. **Power.** n=3/arm (GSE290322) and shallow/zero-inflated (GSE201437). These cannot detect modest
   (<~1.5×) effects; the nanopattern (1.3×) and high-Ca (2.35×) hints are directionally positive but n.s.
2. **Maturation stage.** GSE290322 is day42 with α2 ~0.3–0.4 CPM (sub-maturation); a cue effect that only
   emerges in more mature cells, or over longer stimulation, would be missed here.
3. **α2 CPM is primary, not share.** GSE290322 is a concrete case where the α2/giant share would have
   given a false "monotonic rise"; the depth-normalized CPM corrects it.
4. GSE201437's EHT libraries are too shallow for the rare α2 5′ junction (the recurring depth lesson); its
   null is uninformative rather than a clean negative.

## Practical bottom line

- **No tested physical/chemical cue is a demonstrated α2 lever.** Electrical stimulation and pacing — the
  cues most expected to help — did nothing for α2. Nanopatterning and physiological calcium gave the only
  positive hints, both non-significant and worth a *powered* follow-up but not a claim.
- The robust ways to raise α2 remain **culture time (d100+), 3D context, and α2-permissive media** — the
  integrative levers from Tier-1 and the 2D→3D work.

---
Data: `results/tier2_cues_gse290322_level.json`, `results/tier2_capacing_gse201437_level.json`.
Sheets: `atlas/tier2_cues_gse290322.json`, `atlas/tier2_capacing_gse201437.json`
(arms from BioSample treatment fields via `atlas/sra_attrs.py`). Candidate list:
`results/alpha2_upregulation_dataset_candidates.md`.
