# The nesprin-1α2 — AKAP6 interface is bipartite: a constitutive spectrin contact + an isoform-specific zinc clasp

*Part 5 synthesis (2026-12-15). Model-based hypothesis from AlphaFold3 + the published
biochemistry; not yet experimental proof. Reproduces from `complex/` scripts + AF3 outputs.*

## Summary

The nesprin-1α2 / AKAP6(mAKAP) interaction is made of **two spatially distinct, compositionally
disjoint contacts** that can form independently:

| | Contact 1 — constitutive | Contact 2 — isoform-specific |
|---|---|---|
| nesprin-1α2 element | folded **spectrin region, res ~277–449** | **α2-unique N-terminus, res ~5–43** (CxCD C25/C27) |
| AKAP6 element | **Spectrin-2 (1036–1150)** + C-terminal | **Spectrin-1 (762–848)**: His822 (+His879) |
| chemistry | spectrin–spectrin protein interface | **Zn²⁺ clasp** (2-Cys/2-His) |
| zinc-dependent? | **no** | **yes** |
| needs α2 N-terminus? | **no** | **yes** |
| literature | **published** (Pare et al. 2005) | **novel** (this work) |

The two contacts are **~135 Å apart** in the model and share **no residues** on either protein, so
they are genuine independent tethers, not one interface counted twice. Together they make the
interaction **bivalent**: a constitutive, isoform-general spectrin anchor plus a **zinc-gated,
α2-specific reinforcement**.

## Evidence — AF3 long-AKAP6 model localizes both contacts

The SR1-only construct (AKAP6 585–880) could only ever show Contact 2 — it **structurally lacks
Spectrin-2** (1036–1150), so Contact 1 cannot form. Extending AKAP6 to **585–1187** (which includes
Spectrin-2) and re-reading the interface from the model coordinates resolves both contacts at once.

Per-residue interface (`complex/interface_two_contact.py` on the 585–1187 + Zn model `.cif` +
`full_data.json`; heavy-atom contacts < 4.5 Å; PAE from the token matrix):

| AKAP6 region | contact pairs | nesprin residues | AKAP6 residues | best PAE | median PAE |
|---|---|---|---|---|---|
| **SR1 (Spectrin-1)** | 26 | **5–43** (CxCD) | 807–826 (His822) | **2.5 Å** | 5.4 Å |
| SR1–SR2 linker | 96 | 12–252 | 873–1005 (His879) | 2.2 Å | 12.6 Å* |
| **SR2 (Spectrin-2)** | 21 | **277–449** | 1075–1143 | **1.7 Å** | 5.0 Å |
| post-SR2 (C-term) | 36 | 278–316 | 1161–1187 | 1.8 Å | 3.3 Å† |

\* the inter-repeat linker is flexible; its only high-confidence element is the His879 arm of the
zinc clasp (contiguous with Contact 2). † the 1161–1187 patch is at the construct's free C-terminus
(end-effect caveat), but the Spectrin-2 core (1075–1143) is internal and confident.

- **Contact 2 (zinc clasp) is preserved in the long model.** The Zn coordination shell is unchanged:
  nesprin **C27 Sγ 1.82 Å, C25 Sγ 2.87 Å; AKAP6 His822 Nε 2.01 Å, His879 N 2.69 Å** — the same
  tetrahedral 2-Cys/2-His intermolecular site found in the 585–880 model.
- **Contact 1 is a distinct spectrin–spectrin interface.** nesprin's folded region (~277–449) packs
  against AKAP6 **Spectrin-2** (1075–1143) with good confidence (best inter-chain PAE 1.7 Å), using
  **none** of the N-terminal residues and **no zinc** (the Zn is ~135 Å away at SR1).
- This explains the chain-level jump when AKAP6 was extended (SR1-only → long): nesprin–AKAP6
  ipTM 0.29 → 0.50 and min-PAE 2.7 → 1.7 Å — the longer construct adds Contact 1 on top of Contact 2.

## Contact 1 = the published Pare interaction

According to PubMed, the constitutive contact is the one already in the literature: Pare, Easlick,
Mislow, McNally & Kapiloff, *Exp Cell Res* 2005 ([DOI](https://doi.org/10.1016/j.yexcr.2004.10.009))
showed nesprin-1α's **N-terminal spectrin dimerization domain binds mAKAP's "third spectrin repeat"**
and targets mAKAP to the cardiomyocyte nuclear envelope — with **no zinc** and **no role for the
α2-unique peptide**. Our Contact 1 (nesprin spectrin region ↔ AKAP6 Spectrin-2, 1036–1150) is the
structural correlate of that interaction. (Human AKAP6/Q13023 is UniProt-annotated with two spectrin
repeats, SR1 762–848 and SR2 1036–1150; "third repeat" is Pare's rat-mAKAP numbering — the identity
of the downstream repeat is consistent, the ordinal differs by annotation.) The downstream
mAKAPβ–nesprin-1α perinuclear signalosome is confirmed by Turcotte et al., *J Mol Cell Cardiol* 2022
([DOI](https://doi.org/10.1016/j.yjmcc.2022.07.007)), again without zinc.

**Contact 2 — the zinc clasp — is novel.** No published nesprin–mAKAP study invokes zinc or the
α2-unique N-terminus (PubMed search, 2026-12).

## What Contact 2 is, structurally: an isoform-specific intermolecular zinc clasp

There is a named taxonomy of structural zinc sites by stoichiometry (reviewed by Padjasek, Kocyła …
Krężel, *J Inorg Biochem* 2020, [DOI](https://doi.org/10.1016/j.jinorgbio.2019.110955); classes in
Kocyła, Adamczyk & Krężel, *Metallomics* 2018, [DOI](https://doi.org/10.1039/c7mt00301c)):

- zinc **finger** — Zn·P, intramolecular (one chain).
- **LIM domain** — Zn₂·P, intramolecular; the muscle cytoskeleton's own Cys/His-zinc modules
  (MLP/CSRP3, ALP) — but the metal is internal, the interaction surface is the folded domain.
- zinc **hook** — Zn·P₂, **intermolecular homodimer**; Rad50 (CXXC + CXXC from two identical chains)
  (Tatebe et al., *Nat Commun* 2020, [DOI](https://doi.org/10.1038/s41467-019-14025-0)).
- zinc **clasp** — Zn·P¹P², **intermolecular heterodimer**; two *different* proteins each donate
  ligands. Exemplar: the CD4/CD8α–Lck clasp (Kim, Sun, Blacklow, Wagner & Eck, *Science* 2003,
  [DOI](https://doi.org/10.1126/science.1085643)): the coreceptor tails and the **Lck N-terminus are
  unstructured alone but cofold with zinc** into a compact heterodimeric domain. Engineered into a
  reversible heterodimerization tag by Kocyła & Krężel, *Chem Commun* 2018
  ([DOI](https://doi.org/10.1039/c8cc06301j)).

Contact 2 is architecturally a **zinc clasp**: heterodimeric, two different proteins, a tetrahedral
site with **2 Cys from nesprin-1α2 (C25/C27) + 2 His from AKAP6 (H822/H879)**. The "disordered-until-
zinc-then-cofolds" behavior matches CD4–Lck point-for-point (the α2 N-terminus is predicted disordered
— see `domains/alpha2_nterm_analysis.md` — and folds against AKAP6 only with Zn).

## Novelty — the specific combination has no precedent

Two axes, each precedented; their **conjunction is not**:

1. **Intermolecular zinc clasps** (CD4/CD8–Lck; the PER2–CRY2 circadian "molecular clasp", Nangle et
   al. *eLife* 2014) exist — but their ligand-bearing segments are **not** alternative-promoter
   isoform-specific N-termini.
2. **Alternative-promoter isoform-specific N-termini carrying a zinc module** exist — the cleanest is
   **TET3CXXC** (an alternative-promoter TET3 isoform whose unique N-terminus adds a CXXC zinc finger)
   — but those zincs are **intramolecular** (DNA-reading), not intermolecular clasps.

No published case combines them. So α2's N-terminus is, as far as the literature shows, **the first
isoform-specific intermolecular zinc clasp** — a known architecture (clasp) deployed in an
unprecedented context (an alternative-promoter N-terminal extension), and used here not as a
stand-alone interface but as a **zinc-gated reinforcement of a pre-existing spectrin contact**. This
corroborates the Part 4 conclusion that the acidic DLP-[DE]C-x-C-[DE] block is a bona fide
isoform-specific signature carried by no other reviewed protein.

## Why a two-contact, zinc-gated design is functionally interesting

1. **Avidity + defined geometry.** Two tethers 135 Å apart clamp the complex in a fixed orientation
   — a single contact leaves it floppy. Building an *organized* MTOC scaffold at the nuclear envelope
   wants defined geometry.
2. **Zinc as a regulatory switch on an otherwise constitutive interaction.** Only Contact 2 needs the
   metal, so local labile [Zn²⁺] tunes the strength/residence of a complex that Contact 1 keeps
   baseline-on. Zinc-clasp assembly is demonstrably sensitive to both free [Zn²⁺] and partner
   concentration (Kocyła 2018, [DOI](https://doi.org/10.1039/c7mt00301c)) — so NE-MTOC assembly is
   predicted to be **zinc- and dose-gated**, a candidate knob for *when* it switches on during
   cardiomyocyte maturation.
3. **Mechanistic isoform specificity.** Contact 1 is in the shared spectrin region (isoform-general);
   Contact 2 is α2-unique. So the α2 N-terminus is neither the NE anchor (KASH does that) nor the only
   AKAP6 contact — it is the **isoform-specific, zinc-gated upgrade** that distinguishes α2 from other
   nesprin-1 isoforms. A clean answer to "why α2."

## Falsifiable predictions

- **Separability.** Deleting the α2 N-terminus (Δ1–29) or mutating C25A/C27A should **abolish Contact
  2 but leave Contact 1 intact** → a weakened-but-retained, now zinc-*independent* interaction (not a
  clean knockout). AF3 Δ1–29 and CxCD→Ala runs already collapse the zinc bridge (`af3_zinc_results.md`).
- **Symmetric metal-ligand test.** AKAP6 **H822A/H879A** should break the interaction as cleanly as
  nesprin **C25A/C27A** — a 2+2 prediction orthogonal to zinc chelation (EDTA/TPEN) co-IP.
- **Zinc-titratable saturable binding** of the α2 N-terminal peptide to AKAP6-SR1 by the same
  biophysics used for CD4–Lck (ITC/fluorescence under buffered Zn).

## Caveats

- AF3 is a predictor; the clasp *architecture* is well-precedented (which raises prior plausibility),
  but precedent is not proof. AF3 places Zn²⁺ near Cys/His readily, so the **perturbation pattern**
  (not any single ipTM) is the evidence.
- Isolated spectrin repeats pack readily in AF3; Contact 1's confidence (median PAE 5.0 Å at the SR2
  core, best 1.7 Å) argues for a specific interface rather than generic packing, but wet validation
  (the Pare displacement assay) is the ground truth.
- The post-SR2 patch (1161–1187) is at the construct's free C-terminus (end effect); the SR2 core
  (1075–1143) is internal and is the solid part of Contact 1.

## Provenance / reproduce

- Model: AF3 Server, nesprin-1α2 (1–450) + AKAP6 **585–1187** + Zn²⁺, model 0. Coordinates +
  token data in `complex/af3_output/nesWT_AKAP6_585_1180_Zn/` (`model_0.cif`, `model_0_full_data.json`;
  the `585_1180` directory name predates confirming the construct spans 585–1187 = 603 AKAP6 residues).
- `complex/interface_two_contact.py <cif> <full_data.json>` → `complex/af3_interface_two_contact.json`
  (per-residue interface, patch classification, PAE). Run isolated (`python3 -I`), paths as args:
  `python3 -I complex/interface_two_contact.py complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0.cif complex/af3_output/nesWT_AKAP6_585_1180_Zn/model_0_full_data.json`
- SR1-only zinc site: `complex/zn_coord.py`, `complex/zn_geometry.py` →
  `complex/af3_zinc_coordination.json`, `complex/af3_zinc_geometry.json`; narrative in
  `complex/af3_zinc_results.md`. α2 N-terminus features: `domains/alpha2_nterm_analysis.md`.
- AKAP6 spectrin-repeat boundaries: UniProt Q13023 (Spectrin-1 762–848, Spectrin-2 1036–1150).

*Literature accessed via PubMed; DOIs linked inline.*
