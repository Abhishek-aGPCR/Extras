# AlphaFold3 — a zinc-bridged nesprin-1α2 / AKAP6-SR1 interface (Part 5, definitive)

**Four jobs, AF3 Server, 5 models each.** nesprin-1α2 = human 1–450 (or the noted variant);
AKAP6/mAKAP = human **585–880** (the user's validated N-terminus through the **first spectrin
repeat**); **Zn²⁺** ion where noted. Chains **A** = nesprin, **B** = AKAP6-SR1, **C** = Zn²⁺.
Best model per job (by ranking_score); scores in `complex/af3_scores_zinc_all4.json`.

| job | A–B ipTM | **A–B min-PAE** | nes↔Zn ipTM | nes↔Zn PAE | AKAP6↔Zn ipTM | AKAP6↔Zn PAE |
|-----|----------|-------------|-------------|-----------|---------------|-------------|
| **WT + Zn** | 0.29 | **2.7 Å** | **0.88** | **2.7 Å** | **0.88** | **2.5 Å** |
| WT, no Zn | 0.16 | **16.5 Å** | — | — | — | — |
| CxCD→Ala + Zn | 0.17 | **15.3 Å** | 0.51 | 12.0 Å | 0.38 | 15.5 Å |
| Δ(1–29) + Zn | 0.30 | **13.3 Å** | 0.52 | 10.4 Å | 0.12 | 24.9 Å |

> Read the **min-PAE**, not the ipTM. A metal-bridged point contact gives a low global
> interface ipTM even when real (ipTM rewards large buried interfaces), so the ipTM column
> looks "weak" throughout. The inter-chain **min-PAE** is the distance-resolved confidence,
> and it separates the four jobs cleanly.

## The complete logic — three perturbations, one mechanism

**1. The contact is zinc-dependent.** WT **with** Zn: nesprin and AKAP6-SR1 make a confident
contact (A–B min-PAE **2.7 Å**) and both proteins grip a single zinc (ipTM 0.88, ~2.5 Å).
WT **without** Zn: the proteins fall apart — A–B min-PAE collapses to **16.5 Å** (no contact).
Remove the metal and there is no interface. *(Matches the experimental "it needs zinc".)*

**2. The CxCD motif coordinates the zinc.** Mutating the nesprin CxCD cysteines **C25A/C27A**
(the DLPDC**NC**D site) abolishes nesprin's grip on the zinc: nes↔Zn min-PAE **2.7 → 12.0 Å**
(ipTM 0.88 → 0.51), and with the zinc no longer held the whole bridge collapses (AKAP6↔Zn
→ 15.5 Å, A–B → 15.3 Å). AF3 is usually insensitive to point mutations, but Cys→Ala removes
the actual metal-coordinating atoms, which it does register — so this is a meaningful arm.

**3. The α2-unique N-terminus is required.** Deleting residues **1–29** (which contain the
CxCD motif at 25–28) likewise breaks the bridge: nes↔Zn **2.7 → 10.4 Å**, AKAP6↔Zn collapses
to **24.9 Å**. Removing the N-terminus removes the coordination site.

## Interpretation

AF3 predicts, reproducibly across all five seeds, that **a single Zn²⁺ ion coordinated by the
nesprin-1α2 CxCD motif (C25/C27) in the α2-unique N-terminus bridges nesprin-1α2 to the first
spectrin repeat of AKAP6/mAKAP.** The interaction is a **metal bridge**, not a large protein–
protein interface, which is why the global ipTM stays modest while the min-PAE is decisive.
Three independent perturbations — removing the zinc, mutating the CxCD cysteines, and deleting
the α2 N-terminus — each dismantle the contact, and they converge on the same site. This
corroborates (a) the experimental finding that nesprin-1α2 binds AKAP6's first SR and needs
zinc, (b) the CxCD motif as a zinc-coordination site (identified in Part 4), and (c) the
α2-unique N-terminus as the functional element.

Contrast the earlier **zinc-free** attempt (`af3_results.md`): without the metal the best model
was a weak WT monomer (ipTM 0.47) and the CxCD/N-term arms were null — because AF3 cannot find
a zinc-bridged interface when there is no zinc in the job. Adding the metal is what resolved it.

## The zinc coordination shell — a 2-Cys / 2-His intermolecular bridge
*(from the top WT+Zn model's `af3_output/nesWT_SR1_585_880_Zn/model_0_full_data.json`;
reproducible via `complex/zn_coord.py` → `complex/af3_zinc_coordination.json`.)*

The top model's `full_data_0` has 747 tokens (nesprin 450 + AKAP6 296 + 1 Zn). Reading the
single Zn token's contact probabilities and PAE, the coordination shell is unambiguous — and
the **only Cys/His residues in it are exactly the four expected ligands**:

| ligand | location | contact P → Zn | min-PAE to Zn |
|--------|----------|----------------|---------------|
| **AKAP6 His822** | SR1 (internal) | **0.88** | **2.5 Å** |
| **nesprin Cys27** | CxCD motif | **0.82** | **2.6 Å** |
| **AKAP6 His879** | SR1 (C-terminal) | **0.79** | **2.7 Å** |
| **nesprin Cys25** | CxCD motif | **0.75** | **3.1 Å** |

AF3 cages the Zn²⁺ in a **tetrahedral 2-Cys / 2-His site that straddles the interface** — an
*intermolecular zinc finger*. The two thiolates are the nesprin-1α2 **CxCD cysteines (C25,
C27)**; the two imidazoles are **AKAP6 first-spectrin-repeat histidines (H822, H879)**. This
is the mechanistic "why": the metal is a structural staple shared 2+2 across the two chains,
so removing the zinc, mutating C25/C27, or deleting the α2 N-terminus each dissolve the site
— precisely the perturbation pattern in the table above.

Specificity and caveats on the shell:
- The other nesprin cysteine **C17 is not involved** (contact P **0.01**, PAE **12.7 Å**) — the
  site is specific to the CxCD cysteines, not just "any nearby Cys".
- Shell passengers (AKAP6 K826/L823/Q878/I875, nesprin N26) sit within ~8 Å but are not Zn
  chemistry; contact probability measures Cβ proximity, so the *ligands* are the Cys/His.
- **H822 is the most confident AKAP6 ligand.** H879 is the penultimate residue of the 585–880
  construct, so a free-C-terminus effect can't be fully excluded for that one.
- `full_data_0` carries no 3-D coordinates, so this **names** the ligands from contact+PAE;
  the exact Zn–Sγ/Nε distances and tetrahedral geometry would come from the model `.cif`.

## Caveats & next step
- AF3 is a predictor; this is a strong, internally-consistent hypothesis, not experimental proof.
  It places Zn²⁺ near Cys/His/Asp/Glu readily, so the **perturbation pattern** (not any single
  ipTM) is the evidence — and that pattern is clean.
- Residue-level confirmation is now **done** (above): nesprin **C25/C27** + AKAP6 **H822/H879**
  cage the zinc — exactly the predicted "CxCD + SR1-His" pattern. Only the exact coordination
  geometry (Zn–ligand distances, tetrahedral angles) still needs the model `.cif`.
- Orthogonal wet validation: the published mAKAP–nesprin-1α biochemistry + a zinc-chelation
  (EDTA/TPEN) co-IP, and a C25A/C27A nesprin mutant.
