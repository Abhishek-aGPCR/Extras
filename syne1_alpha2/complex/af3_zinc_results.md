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
(This holds *with only AKAP6's first spectrin repeat modeled*; a longer AKAP6 construct
reveals an additional SR-extended interface — see "Longer AKAP6" below — so the modest-ipTM /
small-interface picture is partly a truncation effect of the 585–880 construct.)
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
- `full_data_0` carries no 3-D coordinates, so the shell above **names** the ligands from
  contact+PAE; the model `.cif` (below) then confirms them by actual distance.

### Measured geometry (from `model_0.cif`)
*(reproducible via `complex/zn_geometry.py` → `complex/af3_zinc_geometry.json`; an interactive
3-D view of the site is in `complex/af3_zinc_site.html`, self-contained, rebuilt by
`complex/build_zn_viewer.py`.)* The coordinates confirm the site directly — all four predicted
ligands contact the Zn within 2.5 Å, and nothing else does:

| ligand atom | Zn–ligand distance |
|-------------|--------------------|
| AKAP6 His822 **Nε2** | **1.63 Å** |
| nesprin Cys27 **Sγ** | **2.41 Å** |
| nesprin Cys25 **Sγ** | **2.46 Å** |
| AKAP6 His879 **Nδ1** | **2.31 Å** |

The **Cys–Zn–Cys angle is 108.3°** (tetrahedral ideal 109.5°), and the full four-ligand site is
a **distorted tetrahedron** (mean |angle − 109.5°| = 14.8°, with the His–Zn–His angle stretched
to 131°). So the **identity of the four ligands is unambiguous** — contact+PAE *and* distance
agree — and the geometry is recognisably, if imperfectly, tetrahedral.

Two honest flags on the numbers: (i) the His822 Nε2–Zn distance (1.63 Å) is **unphysically
short** (real Zn–N ≈ 2.0–2.1 Å) — AF3 models metal sites geometrically, not with quantum
chemistry, so the exact distances/angles are approximate even though the coordination is real;
(ii) the site's pLDDT is **moderate** (ligand-atom B-factors ≈ 61–75, Zn ≈ 68) — confidently
placed, but not a 90+ high-confidence region.

## Caveats & next step
- AF3 is a predictor; this is a strong, internally-consistent hypothesis, not experimental proof.
  It places Zn²⁺ near Cys/His/Asp/Glu readily, so the **perturbation pattern** (not any single
  ipTM) is the evidence — and that pattern is clean.
- Residue-level confirmation **and geometry** are now done (above): nesprin **C25/C27** Sγ +
  AKAP6 **H822/H879** imidazole N all contact the Zn within 2.5 Å in a (distorted) tetrahedron
  — exactly the predicted "CxCD + SR1-His" pattern. AF3's exact distances are approximate (one
  is unphysically short at 1.63 Å), so the **ligand identity** is the firm result; the precise
  distances/angles are softer.
- Sharp wet-lab test of the 2+2 model: **AKAP6 H822A/H879A should break the interaction as
  cleanly as nesprin C25A/C27A does** — a symmetric, falsifiable prediction, orthogonal to a
  zinc-chelation (EDTA/TPEN) co-IP.

## Stoichiometry probe — does the 1:1 unit oligomerize? (added 2026-12-04)
*(job JSON `af3_nesprin_akap6_585_880_stoich.json`; scored by `af3_stoich_analyze.py` →
`af3_stoich_results.json`; model 0 of one seed each. Inter-chain min-PAE <8 Å = contact, >15 Å = none.)*

**1) 2×nesprin + 2×AKAP6 + 2×Zn → two independent 1:1:1 units, no 2:2.** AF3 rebuilt the zinc
bridge twice and kept the copies apart:

| pair | min-PAE | ipTM | call |
|------|---------|------|------|
| nesprin A ↔ AKAP6 C (+Zn E) | 4.3 Å | 0.31 | **unit 1** |
| nesprin B ↔ AKAP6 D (+Zn F) | 5.0 Å | 0.29 | **unit 2** |
| nesprin A ↔ AKAP6 D (cross) | 20.2 Å | 0.13 | none |
| nesprin B ↔ AKAP6 C (cross) | 21.3 Å | 0.12 | none |
| nesprin A ↔ nesprin B | 27.7 Å | 0.10 | none |
| AKAP6 C ↔ AKAP6 D | 27.6 Å | 0.07 | none |

Each Zn bridges its own unit (nes↔Zn / AKAP6↔Zn ipTM 0.69–0.79) and sits ~30 Å from the other
unit. → the **"just two copies"** outcome: AF3 does **not** build a 2:2; the zinc-bridged unit is **1:1**.

**2) 2×nesprin alone → no self-association** (min-PAE 24.4 Å, ipTM 0.13). Nesprin-1α2 (1–450) is
monomeric in AF3 — it is **not** the oligomerization driver.

**3) 2×AKAP6 (585–880) alone → confident self-association** (min-PAE **1.24 Å**, ipTM **0.44**,
ranking 0.74). The AKAP6 N-term+SR1 fragment **dimerizes** — the one positive hint for higher-order
assembly, matching mAKAP/AKAP6's known role as the oligomeric perinuclear scaffold. *Caveat:*
isolated spectrin repeats pack readily in AF3 and the fragment is 61% disordered, so suggestive,
not decisive; localizing the interface to SR1 needs the model.

**Synthesis.** The minimal functional unit is **1:1:1** and the 2:2:2 probe did not improve on it,
so the zinc-bridged binding unit is **1:1**. Because nesprin does not self-associate but AKAP6-SR1
does, any physiological multivalency is likely driven by **AKAP6/mAKAP self-association (via its
spectrin repeats), not nesprin** — a refinement of the earlier "both are scaffolds" bet. AF3 did
not realize AKAP6 dimerization and nesprin-binding *simultaneously* (the two AKAP6 stayed apart when
each was nesprin-bound), so whether a **2:2** (two 1:1 units cross-linked by an AKAP6 dimer) can form
is unresolved — more seeds or a longer AKAP6 construct would test it. Definitive stoichiometry still
needs biophysics (SEC-MALS / native MS / mass photometry).
- Orthogonal wet validation: the published mAKAP–nesprin-1α biochemistry + a zinc-chelation
  (EDTA/TPEN) co-IP, and a C25A/C27A nesprin mutant.

## Longer AKAP6 (585–1180) — the 1:1 interface is zinc-anchored *and* extended (added 2026-12-04)
*(`af3_output/nesWT_AKAP6_585_1180_Zn/model_0_summary_confidences.json`; 1 nesprin + 1 AKAP6
585–1180 (~596 aa, spanning several more spectrin repeats) + 1 Zn, model 0.)* Extending AKAP6
beyond SR1 sharply raises the interface confidence while keeping the zinc bridge intact:

| metric | AKAP6 585–880 (SR1 only) | AKAP6 585–1180 (longer) |
|--------|--------------------------|-------------------------|
| nesprin–AKAP6 ipTM | 0.29 | **0.50** |
| nesprin–AKAP6 min-PAE | 2.7 Å | **1.7 Å** |
| overall ipTM | 0.29 | **0.50** |
| ranking_score | 0.52 | **0.67** |
| nesprin–Zn / AKAP6–Zn ipTM | 0.88 / 0.88 | 0.86 / **0.93** |
| fraction disordered | 0.38 | 0.33 |

The **zinc bridge is preserved** (AKAP6↔Zn ipTM rises to 0.93; both metal PAEs stay 2–3 Å), but the
**protein–protein interface roughly doubles in confidence** (ipTM 0.29 → 0.50, min-PAE 2.7 → 1.7 Å,
ranking 0.52 → 0.67). Because ipTM rewards buried interface *area*, the longer AKAP6 makes
**additional spectrin-repeat contacts with nesprin beyond the zinc point** — a **zinc-anchored,
SR-extended interface**, not a bare metal staple. The SR1-only construct under-represented it (its
low ipTM was a truncation artifact — the reason we read min-PAE, not ipTM, for the short run).

**Caveats.** Still 1:1:1 — this tests the *extent* of the single-unit interface, not 2:2. ipTM
rewards interface size and isolated spectrin repeats pack readily in AF3, so some gain could be
generic SR packing — but the zinc staying coordinated *and* the interface tightening to 1.7 Å argue
for a specific, zinc-anchored arrangement. Model 0 / one seed; more seeds, and reading which SRs
contact nesprin from the model, would firm it up.

**Resolved (2026-12-15):** reading the per-residue interface of the long model (coordinates now in
hand) shows the "SR-extended interface" is a **second, distinct contact** — nesprin's spectrin region
(~res 277–449) packing against AKAP6 **Spectrin-2 (1036–1150)**, ~135 Å from the zinc clasp and using
no N-terminal/zinc residues. This is the published Pare 2005 spectrin–spectrin contact; the zinc clasp
at SR1 is the novel, α2-specific second tether. Full analysis + the two-contact synthesis:
**`complex/alpha2_akap6_two_contact_model.md`** (tool: `complex/interface_two_contact.py` →
`complex/af3_interface_two_contact.json`).
