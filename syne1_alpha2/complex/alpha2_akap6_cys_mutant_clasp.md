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

**Interactive viewer:** [`viewer/alpha2_akap6_wt_vs_2CA.html`](../viewer/alpha2_akap6_wt_vs_2CA.html)
— self‑contained side‑by‑side WT vs 2CA, with the Zn–ligand bonds drawn live from the coordinates
(WT = 4 clasp bonds; mutant = 0–2, backbone/internal only).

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
2. C25A/C27A should **not** abolish co‑IP outright (Contact 1 remains) but should abolish the
   **Zn‑dependent / ZIP7‑sensitive** component and any clasp‑specific readout (NE‑MTOC assembly,
   recruitment avidity).
3. Converges with the **ZIP7 knockdown**: genetic removal of the Zn ligands (this mutant) and
   removal of the Zn supply (ZIP7 KD) should disrupt the *same* Contact 2 — two orthogonal tests of
   one mechanism. Worth checking His822/His879 conservation in mouse/rat AKAP6 (the KD panel is
   pan‑species).

## 7. Does the mutation change AKAP6's conformation? (noise-floor control)

**No — the global AKAP6 shape difference between WT and mutant is run-to-run AF3 noise, not a
mutation-induced refold.** The only reproducible effect is *local ordering* at the His face.
(Compare AKAP6 chain B across WT model_0 + all 5 mutant models; `akap6_conformation.py`.)

- **Noise floor.** The 5 mutant models (identical sequence, different seeds only) already disagree on
  global AKAP6 CA position by **40.5 Å mean (27–53)**. WT-vs-mutant is **54.1 Å (46–62)** — barely above
  that floor. AKAP6(585–1187) is a 3-spectrin-repeat rod; AF3 strings the repeats at different hinge
  angles every run.
- **Fold unchanged.** Superposed on each repeat *separately*, WT = mutant and = within-mutant spread:
  SR1/His face **4.7 Å** (within-MUT 4.3), SR2/Pare **2.0 Å** (2.3), C-term **1.2 Å** (1.8). Only the
  inter-repeat bending differs (the 40–54 Å global number), and that is noise.
- **Low confidence anyway.** AKAP6 mean pLDDT ≈ 59–62 in every model, ~36% of CA < 50 — its global
  arrangement is not reliably predicted, so the curvature is not interpretable.
- **The real, local effect.** The His-face loop (model 178–300, His822/His879) is **consistently
  ~9 pLDDT points more ordered in WT (81.5) than in all 5 mutant models (71–74)** — the clasp staples
  and orders that loop; losing it lets the loop relax. A local ordering effect at the clasp, not a
  domain refold.

Caveat: only 1 WT model is in hand (n=1 on the WT side), so WT's own spread is unmeasured; the
per-repeat and within-mutant results are robust regardless. The 5 WT models would make the His-face
ordering claim airtight.

## 8. Caveats (honest)
- WT and mutant are **independent** AF3 predictions (different jobs/seeds). The robust,
  model‑averaged readouts are the **Zn coordination chemistry** (coordinate level, all 5 models),
  the **Zn↔AKAP6 PAE collapse** (all 5), and the **interface composition** (Contact 1 shared,
  Contact 2 WT‑only). A global WT‑vs‑mutant superposition is **not** interpretable here (rigid‑body
  fit on the long, multi‑repeat AKAP6 fragment gives ~46 Å CA RMSD — overall curvature differs
  between runs), so no RMSD / "nesprin moved X Å" claim is made.
- AF3 models a lone Zn²⁺ ion **heuristically** (not QM); the WT site is chemically sensible
  (Cys₂His₂, 1.8–2.9 Å) but the His822/His879 assignment is a **prediction** for the bench.
- Only WT model_0 was available for coordinate comparison (repo); all 5 mutant models were analyzed.

## 9. Reproduce
```
python3 -I complex/cys_mutant_clasp_analysis.py \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn \
    complex/nes2CA_clasp_analysis.json
python3 -I complex/zn_coordination_scan.py \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif
# AKAP6 conformation: mutation effect vs run-to-run noise (§7)
python3 -I complex/akap6_conformation.py \
    complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif \
    complex/af3_output/nes2CA_AKAP6_585_1180_Zn
```
Archived: `af3_output/nes2CA_AKAP6_585_1180_Zn/` holds the 5 model cif + 5 summary_confidences +
job_request.json (full_data / MSA / templates omitted for size; regenerable). Results:
`nes2CA_clasp_analysis.json`. Scripts run isolated (`python3 -I`), paths passed as arguments.
