# AF3 cysteine‑mutant test of the α2–AKAP6 zinc clasp (nesprin‑1α2 C25A/C27A)

**Contact numbering follows `alpha2_akap6_two_contact_model.md`:**
**Contact 1 = constitutive spectrin contact (Pare, zinc‑independent); Contact 2 = isoform‑specific
zinc clasp (nesprin Cys25/Cys27 ↔ AKAP6 His822/His879).** This run tests that note's
**"Separability"** prediction — *C25A/C27A should abolish Contact 2 but leave Contact 1 intact* —
on the full‑length model with a clean two‑cysteine mutant.

**Question.** Does mutating the two N‑terminal cysteines of the nesprin‑1α2 α2‑unique N‑terminus
(the `CxCD` motif, C25/C27) break the inter‑molecular **zinc clasp (Contact 2)** with AKAP6 —
*selectively*, leaving the **spectrin contact (Contact 1)** intact? This is the structural
counterpart of the pan‑species **ZIP7 knockdown** (remove the Zn²⁺ supply vs. remove the
Zn²⁺‑coordinating residues).

**Input (AlphaFold3 Server).** Two matched jobs, each = nesprin‑1α2(1–450) + AKAP6(585–1187,
603 aa) + one Zn²⁺ ion, monomer:monomer.
- **WT:** `af3_output/nesWT_AKAP6_585_1180_Zn/` (repo).
- **Mutant:** `af3_output/nes2CA_AKAP6_585_1180_Zn/` (uploaded; job `nes2CA__AKAP6_585_1180__Zn`,
  seed 1849507651). Chain A carries **C25A + C27A**, **Asp28 retained** (`…LPD`**`A`**`N`**`A`**`DV…`
  vs WT `…LPDCNCDV…`); C17 untouched. A clean two‑cysteine substitution isolating the Zn‑ligating
  pair (cleaner than the earlier CxCD→Ala triple, which also removed Asp28).
- Naming: the folder/job say "585_1180" but the modeled AKAP6 chain is 603 aa = native **585–1187**
  (matches `constructs/akap6_human_585_1187.fasta`); "1180" is nominal, as in the WT folder.
- Chains: **A** = nesprin (1–450), **B** = AKAP6 (1–603 → native +584), **C** = Zn²⁺.
  cif B‑factor column = per‑atom pLDDT.

---

## 1. Headline

**C25A/C27A abolishes Contact 2 (the zinc clasp) while fully preserving Contact 1 (the spectrin
interface)** — the predicted separation‑of‑function result. The protein–protein complex still
forms (ipTM ≈ 0.5 in both; nesprin↔AKAP6 PAE_min ≈ 1.5 Å), but the Zn loses any defined
relationship to AKAP6 and the α2‑unique N‑terminus detaches from the AKAP6 His face. A
weakened‑but‑retained, now zinc‑*independent* interaction — not a clean knockout — exactly as
the two‑contact model predicts.

**Confirmed from the other side (§7):** the symmetric mutant **AKAP6 H822A/H879A** (nesprin WT)
phenocopies C25A/C27A on every axis — Zn bridging lost (0/5, AKAP6 never coordinates Zn), N‑terminal
Contact 2 undocked (20.4 → 0.6 residues), spectrin Contact 1 kept (~52/55), AKAP6 compacted
(Rg 63 → 45 Å). Two independent symmetric mutants giving the same separation‑of‑function result is
strong evidence that His822/His879 are the genuine AKAP6 Zn ligands.

**Interactive viewers** (self‑contained, offline):
- ⭐ [`viewer/alpha2_akap6_structure_atlas.html`](../viewer/alpha2_akap6_structure_atlas.html) —
  **master viewer: all structure data in one file.** 5 tabs — (1) complex overview (two contacts),
  (2) clasp 3‑way, (3) spectrin‑repeat fold, (4) AKAP6 extension, (5) full‑length control. The
  single‑file consolidation of everything below.
- [`viewer/alpha2_akap6_3way_wt_cys_his.html`](../viewer/alpha2_akap6_3way_wt_cys_his.html) — **3‑way
  WT / C25A·C27A / H822A·H879A.** Tab 1 clasp (live Zn bonds; WT bridges both chains, C25A/C27A broken
  from the nesprin side, H822A/H879A from the AKAP6 side). Tab 2 spectrin‑repeat fold (SR1 of all three
  superposed — the fold is unchanged; answers "does the His mutation perturb the repeat?"). Tab 3 AKAP6
  extension (WT extended, both mutants compact).
- [`viewer/alpha2_akap6_wt_vs_2CA.html`](../viewer/alpha2_akap6_wt_vs_2CA.html) — side‑by‑side WT vs
  2CA, Zn–ligand bonds drawn live from the coordinates (WT = 4 clasp bonds; mutant = 0–2).
- [`viewer/alpha2_akap6_hisface_extension.html`](../viewer/alpha2_akap6_hisface_extension.html) —
  (1) His‑face overlay: mutant superposed on WT on SR1 (Cα RMSD ≈ 3 Å) showing the His side chains
  barely move while the N‑terminus undocks; (2) AKAP6 extension: WT (Rg 62 Å, extended) vs mutant
  (Rg 41 Å, compact) at matched scale.

## 2. Confidence (best model each; all 5 mutant models consistent)

| metric | WT (m0) | Mutant (m2, best) | Mutant range (5 models) |
|---|---|---|---|
| ranking_score | 0.67 | 0.63 | 0.58–0.63 |
| ipTM / pTM | 0.50 / 0.51 | 0.52 / 0.45 | ipTM 0.46–0.52 |
| PAE_min **nesprin↔AKAP6** | 1.70 | 1.53 | 1.44–1.63 |
| PAE_min **nesprin↔Zn** | **3.13** | 8.94 | 7.14–12.09 |
| PAE_min **AKAP6↔Zn** | **2.17** | **21.35** | **10.57–24.65** |

The protein–protein interface confidence is unchanged by the mutation; only the **Zn↔partner**
terms collapse. In WT the Zn is confidently placed against *both* chains (2–3 Å PAE); in all five
mutant models the Zn↔AKAP6 PAE is 10–25 Å — no defined Zn–AKAP6 geometry.

## 3. Zn²⁺ coordination (coordinate level)

**WT model_0 — a bridging Cys₂His₂ clasp (shell ≤2.9 Å):**

| donor | atom | d (Å) | chain |
|---|---|---|---|
| nesprin **Cys27** | SG | **1.82** | A |
| AKAP6 **His822** | NE2 | **2.01** | B |
| AKAP6 **His879** | ND1 | **2.69** | B |
| nesprin **Cys25** | SG | 2.87 | A |

→ Zn **stapled between the two proteins**: two cysteines from the nesprin α2 N‑terminus, two
histidines from AKAP6. This *is* Contact 2, and it is literally zinc‑dependent. (Matches the WT
geometry already in `two_contact_model.md`: C27 1.82, C25 2.87, His822 2.01, His879 2.69.)

**Mutant — clasp never reconstituted (true shell ≤2.8 Å, all 5 models):**

| model | Zn coordinated by | interpretation |
|---|---|---|
| m0 | AKAP6 Asp1149/Leu1148 **backbone O** only | non‑specific main‑chain trap, no His |
| m1 | nesprin **C115/C121 SG** (internal, in SR) | scavenged by unrelated spectrin‑repeat Cys |
| m2 | **nothing** within 2.8 Å | Zn free / expelled |
| m3 | nesprin **C207 SG** (internal) | scavenged intramolecularly |
| m4 | nesprin C115 + backbone | scavenged intramolecularly |

In **no** mutant model do AKAP6 His822/His879 coordinate Zn, and in **no** model does Zn bridge the
two chains. Removing C25/C27 leaves the Zn without its interfacial site; it is expelled or captured
by buried cysteines far from the interface.

Site residues (nesprin), key‑atom→Zn distance and pLDDT:

| res | WT | Mutant |
|---|---|---|
| 25 | **Cys**, SG→Zn 2.87 Å, pLDDT 76 | **Ala**, CB→Zn 26.8 Å, pLDDT 65 |
| 27 | **Cys**, SG→Zn 1.82 Å, pLDDT 73 | **Ala**, CB→Zn 20.7 Å, pLDDT 70 |
| 17 | Cys, SG→Zn 16.4 Å, pLDDT 49 | Cys, SG→Zn 40.8 Å, pLDDT 32 |

The clasp loop (24–28) swings ~20–27 Å away from the Zn in the mutant, and the N‑terminal segment
becomes less ordered (C17 pLDDT 49→32).

## 4. Interface decomposition (nesprin↔AKAP6 heavy‑atom contacts ≤4.0 Å)

WT: 448 atom‑contacts (73 nesprin / 72 AKAP6 residues). Mutant: 389 (67 / 62). Splitting into
**shared** (both models) vs **WT‑only** (abolished by the mutation):

**Contact 1 — constitutive spectrin, PRESERVED (shared WT ∩ mutant):**
- nesprin: 205–212, 215, 219, 222–223, 234, 237–245, 248, 277, 281, 284–295, 299, 302–314, 440, 446 (+107, 136)
- AKAP6 (native): 976–1002, 1095–1109, 1164–1187 (+873)
- → the spectrin‑repeat / SR2 interface (the Pare contact). Robust and Zn‑independent.

**Contact 2 — the zinc clasp, ABOLISHED (WT‑only; gone in C25A/C27A):**
- nesprin: **9–53 (α2‑unique N‑terminus, incl. the CxCD motif 24–28)** + first‑SR 103–144
- AKAP6 (native): **807–896 (His‑rich SR1 face, incl. His822 and His879)** + 640/647
- → exactly the surface that disengages when the two cysteines are removed.

The mutant re‑docks almost entirely through Contact 1; the N‑terminal clasp face
(nesprin 9–53 ↔ AKAP6 807–896) is deleted from the interface.

## 5. Model

```
          WT                                   C25A / C27A
  nesprin N-term (C25,C27)                nesprin N-term (A25,A27)
        \   Zn   /  <- CLASP                   (detached, disordered)
   AKAP6 His822/His879                     Zn -> free / internal Cys (C115/C121/C207)
      [CONTACT 2: Zn-bridged clasp]        [CONTACT 2 ABOLISHED]
  nesprin SR ===== AKAP6 SR2               nesprin SR ===== AKAP6 SR2
      [CONTACT 1: spectrin / Pare]         [CONTACT 1 INTACT]
```

- **Contact 1** = spectrin‑repeat interface (nesprin ~205–316 ↔ AKAP6 ~976–1187, Zn‑independent) — kept.
- **Contact 2** = N‑terminal zinc clasp (nesprin Cys25/Cys27 ↔ AKAP6 His822/His879, Zn‑bridged) — lost.
- **C25A/C27A** removes Contact 2 only → separation of function.

## 6. Testable predictions
1. **AKAP6 His822 and His879** are the partner ligands — AKAP6 **H822A/H879A** should phenocopy
   nesprin C25A/C27A (break Contact 2, keep Contact 1). The symmetric 2+2 metal‑ligand test.
   ✅ **Tested & confirmed in silico (§7)** — H822A/H879A phenocopies on every axis.
2. C25A/C27A should **not** abolish co‑IP outright (Contact 1 remains) but should abolish the
   **Zn‑dependent / ZIP7‑sensitive** component and any clasp‑specific readout (NE‑MTOC assembly,
   recruitment avidity).
3. Converges with the **ZIP7 knockdown**: genetic removal of the Zn ligands (this mutant) and
   removal of the Zn supply (ZIP7 KD) should disrupt the *same* Contact 2 — two orthogonal tests of
   one mechanism. Worth checking His822/His879 conservation in mouse/rat AKAP6 (the KD panel is
   pan‑species).

## 7. CONFIRMED — AKAP6 H822A/H879A phenocopies C25A/C27A (symmetric 2+2 test)

Prediction #1, tested in silico. A new 5‑model AF3 ensemble with **nesprin WT (Cys25/Cys27 intact)**
and **AKAP6 H822A + H879A** (Zn kept; otherwise the identical construct —
`af3_jobs/job_nesWT_AKAP6_H822A_H879A_Zn.json`, seed 424242424). Mutating the two AKAP6 histidines
reproduces the C25A/C27A phenotype on every axis — the clasp is **bivalent, and either pair of
ligands is individually required.**

| readout (n=5 each) | WT | nesprin C25A/C27A | AKAP6 H822A/H879A |
|---|---|---|---|
| Zn bridges both chains | **5/5** | 0/5 | **0/5** |
| chain(s) coordinating Zn (≤2.8 Å) | A + B | A‑only / none | **A‑only / none** (B never) |
| Zn↔AKAP6 PAE_min (Å) | 2.1–2.4 | 10.6–24.7 | **21.4–26.7** |
| Contact 2 — nesprin N‑term (5–53) contacts | 18–22 | 0–1 | **0–3 (mean 0.6)** |
| Contact 1 — nesprin body (54–450) contacts | ~55 | retained | **~52 (same 208–248 / 277–316 core)** |
| AKAP6 Rg (Å) | 61–66 (extended) | 41–48 (compact) | **43–47 (compact)** |
| His‑face (178–300) pLDDT | 79.6–81.9 | 71.0–73.6 | **70.8–73.6** |
| nesprin N‑term (5–43) pLDDT | 66–70 | 59.5–62.5 | **60.2–62.2** |

**What it proves.** Removing the AKAP6 histidines (not the nesprin cysteines) still (i) abolishes Zn
bridging — AKAP6 chain B **never** coordinates Zn in any model (vs 5/5 WT); (ii) collapses the
Zn↔AKAP6 PAE to ~23 Å (the mirror of the Zn↔nesprin collapse that C25A/C27A produced); (iii) undocks
the α2‑unique N‑terminus almost completely (Contact 2: 20.4 → **0.6** residues) while leaving the
constitutive spectrin contact intact (Contact 1: 55.2 → **52.0**, same core residues); and
(iv) reproducibly compacts AKAP6 from extended (Rg ~63 Å) to compact (~45 Å) — the **same**
bivalent‑tethering effect, now triggered from the AKAP6 side. Two independent, symmetric mutants
(Cys→Ala on nesprin; His→Ala on AKAP6) giving the identical separation‑of‑function result is strong
evidence that **His822/His879 are the genuine AKAP6 Zn ligands** and the Cys₂His₂ clasp is real.

His822 and His879 are **conserved** across human/mouse/rat AKAP6, so the clasp and *both* mutants
transfer to the pan‑species ZIP7 knockdown — genetic removal of the ligands (these mutants) and
removal of the Zn supply (ZIP7 KD) are two orthogonal tests of the same Contact 2.

Same low‑confidence caveat as §8: AKAP6's global arrangement is low‑pLDDT, so the extension/compaction
is a reproducible AF3 tendency to test (SAXS), not established structure. (`akap6_ensemble.py`,
`contact_decomp.py` → `nesH822A_H879A_vs_WT_ensemble.json`.)

## 8. Does the mutation change AKAP6's conformation? (WT n=5 vs mutant n=5)

Full ensemble comparison — 5 WT + 5 mutant models, each a single-seed AF3 job (`akap6_ensemble.py`,
`nes2CA_vs_WT_ensemble.json`). Answer in three parts: **the fold does not change; both halves of the
clasp site are reproducibly more ordered in WT; and AKAP6's overall *extension* does change
reproducibly (a tethering effect, not a refold).**

**Clasp is reproducible, not a single-model artifact.**
- Zn bridges *both* chains (nesprin Cys25/Cys27 + AKAP6 His822/His879) in **5/5 WT** models; in
  **0/5 mutant** models (Zn → AKAP6 backbone, internal nesprin Cys, or free).
- Zn↔AKAP6 PAE_min: WT **2.1–2.4 Å** (all 5) vs mutant **10.6–24.7 Å** (all 5) — non-overlapping.
- nesprin N-term (res 5–53) residues contacting AKAP6: WT **18–22** per model, mutant **0–1**.

**AKAP6 fold unchanged; global 3D RMSD is noise.** Per spectrin repeat, superposed separately:
SR1/His face within-WT **1.2 Å**, within-MUT 4.3, between 4.4; SR2/Pare within-WT **1.0**, within-MUT
2.3, between 1.9. Each repeat keeps its structure. Global AKAP6 CA RMSD is dominated by sampling:
within-WT **37 Å**, within-MUT **40 Å**, between **54 Å** — the floppy 3-repeat rod is strung at
different hinge angles in every sample, so no global-shape claim is made from RMSD.

**Both clasp halves are reproducibly more ordered in WT (now airtight, non-overlapping n=5):**
- His-face loop (178–300) pLDDT: WT **79.6–81.9** vs mutant **71.0–73.6** (min WT > max MUT).
- nesprin N-term (5–43) pLDDT: WT **66.0–69.8** vs mutant **59.5–62.5** (min WT > max MUT).
The clasp orders *its own binding site on both sides*; removing it loosens both.

**AKAP6 is reproducibly more extended in WT than in the mutant** — the kernel of truth in "the
cysteines change AKAP6": AKAP6 radius of gyration (chain B alone) WT **61.3–65.9 Å** (mean 62.8) vs
mutant **40.7–47.6 Å** (mean 45.0) — fully separated across 5+5 models. The fold is identical
(above), so this is a change in **overall extension**, not structure: most plausibly, bivalent
tethering (clasp at SR1 *and* spectrin contact at SR2) holds the AKAP6 rod splayed out in WT, and
losing the clasp lets it relax into a more compact rod. Interpretation, not established structure —
AKAP6's global arrangement is low-confidence (mean pLDDT ≈ 59–62), so treat the extension change as a
reproducible AF3 tendency to test, not proof. It is a *consequence of losing one of two tethers*, not
the cysteines refolding AKAP6.

## 9. Caveats (honest)
- WT and mutant are **independent** AF3 predictions (different jobs/seeds). The robust,
  model‑averaged readouts are the **Zn coordination chemistry** (coordinate level, all 5 models),
  the **Zn↔AKAP6 PAE collapse** (all 5), and the **interface composition** (Contact 1 shared,
  Contact 2 WT‑only). A global WT‑vs‑mutant superposition is **not** interpretable here (rigid‑body
  fit on the long, multi‑repeat AKAP6 fragment gives ~46 Å CA RMSD — overall curvature differs
  between runs), so no RMSD / "nesprin moved X Å" claim is made.
- AF3 models a lone Zn²⁺ ion **heuristically** (not QM); the WT site is chemically sensible
  (Cys₂His₂, 1.8–2.9 Å) but the His822/His879 assignment is a **prediction** for the bench.
- Full ensembles now in hand: **5 WT + 5 mutant** models (each a single-seed job; §8). The §3/§4
  coordinate tables quote WT model_0 / mutant best, but the clasp and ordering results hold across all
  5+5 (§8).

## 10. Reproduce
```
# symmetric H822A/H879A confirmation (§7)
python3 -I complex/akap6_ensemble.py \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_H822A_H879A_Zn \
    complex/nesH822A_H879A_vs_WT_ensemble.json
python3 -I complex/contact_decomp.py \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_H822A_H879A_Zn

python3 -I complex/cys_mutant_clasp_analysis.py \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn \
    complex/nes2CA_clasp_analysis.json
python3 -I complex/zn_coordination_scan.py \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif
# AKAP6 conformation: mutation effect vs run-to-run noise (§8, single WT model)
python3 -I complex/akap6_conformation.py \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn
# Full ensemble: 5 WT vs 5 mutant (§8, clasp reproducibility + extension)
python3 -I complex/akap6_ensemble.py \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn \
    complex/nes2CA_vs_WT_ensemble.json
```
Archived: `af3_output/nes2CA_AKAP6_585_1180_Zn/` holds the 5 model cif + 5 summary_confidences +
job_request.json (full_data / MSA / templates omitted for size; regenerable). Results:
`nes2CA_clasp_analysis.json`. Scripts run isolated (`python3 -I`), paths passed as arguments.
