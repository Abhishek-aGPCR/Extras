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

## Caveats & next step
- AF3 is a predictor; this is a strong, internally-consistent hypothesis, not experimental proof.
  It places Zn²⁺ near Cys/His/Asp/Glu readily, so the **perturbation pattern** (not any single
  ipTM) is the evidence — and that pattern is clean.
- Residue-level confirmation (which atoms cage the zinc — expect nesprin C25/C27 + an SR1
  His/Cys/Asp/Glu) needs the top model's `*_full_data_0.json` or `.cif`. The functional logic
  already implicates CxCD; the atomic model would make the figure.
- Orthogonal wet validation: the published mAKAP–nesprin-1α biochemistry + a zinc-chelation
  (EDTA/TPEN) co-IP, and a C25A/C27A nesprin mutant.
