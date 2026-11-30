# AKAP6 (mAKAP)–nesprin-1α2 complex: prediction + MD protocol

Literature-grounded, pre-specified. Executed per species in the order **zebrafish → mouse → human → rat**.
Sources are cited inline (DOIs). Residue numbers are from the papers/reviews and **must be re-mapped onto each
species' live UniProt / transcript** before freezing construct boundaries (human AKAP6 **Q13023**, 2319 aa; SYNE1 Q8NF91 — note: "Q13685" cited in the first draft is the WRONG protein, AAMP).

## 1. The interface (what is actually known)

- **Defining experiment (Pare et al. 2005, Exp Cell Res 303:388, doi:10.1016/j.yexcr.2004.10.009):** the **3rd
  spectrin repeat of mAKAP (AKAP6), res ≈ 1074–1187**, binds directly to the **N-terminal spectrin-repeat
  "dimerization domain" of nesprin-1α**, targeting mAKAP to the cardiomyocyte nuclear envelope. Either isolated SR
  displaces mAKAP from nesprin-1α.
- **mAKAP:** not transmembrane; UniProt (Q13023) annotates **Spectrin 1 = 762–848** and **Spectrin 2 = 1036–1150** (only two; the Pare-2005 literature describes three, so the UniProt repeat annotation is incomplete). The nesprin-binding **SR3 ≈ 1074–1187** is necessary
  and sufficient for NE localization and is the nesprin-binding element.
- **nesprin-1α / -1α2:** homodimerizes **antiparallel** through its N-terminal spectrin region; in giant SYNE1
  numbering this is the last six SRs (SR69–74) + KASH, and the **N-terminal triple SR69–71 is the most conserved,
  carries the predicted hot-spots, and mediates both self-association and mAKAP binding** (Autore et al. 2013, PLoS
  One 8:e63633, doi:10.1371/journal.pone.0063633; nominated hot-spots incl. Trp8123/Glu8112/Arg8117/Asp8118/
  Glu8126/Phe8137 in giant numbering). nesprin-1α2 = unique ~31-aa N-terminus + these six C-terminal SRs + LEWD +
  TM + KASH.
- **No experimental 3D structure** of either partner or the complex exists. Validation is therefore against (a)
  the Pare mutagenesis/displacement data, (b) Autore conservation hot-spots, and (c) physical stability in MD —
  **not** against a crystal structure.

## 2. Constructs to model

**Phase A — focused fragment complex (DO THIS FIRST, per user):**
- **AKAP6 fragment** = the spectrin-repeat region, **res ≈ 585–1187** (start at the **first SR ~585** per the
  construct decision — N-terminal of UniProt's annotated Spectrin 1 at 762, to capture the full first repeat +
  helix capping; saved: `complex/constructs/akap6_human_585_1187.fasta`, 603 aa). Spectrin repeats share helices
  with neighbours, so never truncate mid-repeat.
- **nesprin-1α2 fragment** = the **first ~450 aa** (unique N-terminus + N-terminal spectrin repeats), modelled as
  an **antiparallel homodimer** (physiological state).
- Test three stoichiometries: **1 nesprin + 1 AKAP6-SR; 2 nesprin (dimer) + 1 AKAP6-SR; 2 + 2.** Let the metrics
  and interface consistency discriminate.

**Phase B — full-length (background, after Phase A succeeds):** full nesprin-1α2 (~900–1010 aa, incl. LEWD/TM/KASH)
and larger AKAP6 context; expect disordered regions to dominate — judge only the ordered interface block. Model
the KASH–SUN1/2 arm separately (Gurusaran & Davies 2021, eLife, doi:10.7554/eLife.60175) if assembling the full
anchor.

## 3. Complex prediction (method + acceptance)

- **Primary:** run **AlphaFold-Multimer (LocalColabFold)** and **AlphaFold3** in parallel; **≥ 5 seeds × 5 models**
  per stoichiometry (coiled-coil/helical predictions are seed-dependent for parallel vs antiparallel + register).
- **Cross-check:** **HADDOCK3** information-driven docking using the Pare-2005 interface residues as **ambiguous
  interaction restraints**; **ClusPro** for orthogonal poses; **PRODIGY** for a coarse ΔG.
- **Metrics (report all):** ipTM, pTM, inter-chain **PAE** block, **pDockQ/pDockQ2**. AF3 ranking = compute
  0.8·ipTM + 0.2·pTM yourself.
- **Acceptance rule (strict):** accept a model for MD only if, across seeds, topology is concordant **and**
  inter-chain interface PAE is low (< ~10–15 Å) **and** **ipTM ≥ 0.6** **and** **pDockQ ≥ 0.23** **and** predicted
  contacts overlap the Pare-2005 functional residues / Autore conserved hot-spots. Treat ipTM 0.6–0.8 as a
  hypothesis. Verify the **antiparallel** nesprin dimer and (for any coiled-coil) heptad register with **SOCKET2**.

## 4. MD refinement

- **Engine:** GROMACS 2024 (free; default). OpenMM (MIT) acceptable. Avoid legacy GROMOS/SPC.
- **Force field + water:** **Amber ff19SB + OPC** (doi:10.1021/acs.jctc.9b00591; 10.1021/jz501780a) **or**
  **CHARMM36m + TIP3P** (doi:10.1038/nmeth.4067).
- **System:** rhombic-dodecahedral box, ≥ 1.0–1.2 nm clearance; neutralize + **0.15 M NaCl**; pH-7.4 protonation
  (PROPKA/H++ on interface His/Asp/Glu).
- **Equilibration:** SD minimization → NVT 100–500 ps (restrained) → NPT 1–2 ns (restraints released);
  V-rescale thermostat, Parrinello-Rahman barostat, PME, 2 fs (LINCS) or 4 fs (HMR).
- **Production:** **minimal = 3 replicas × 100 ns**; **gold = 5 replicas × 300–500 ns + one 1 µs** (seed from the
  top-3 distinct AF models). Report block-averaged uncertainties + per-replicate spread (LiveCoMS best practice,
  doi:10.33011/LIVECOMS.1.1.5067).
- **Interface read-outs:** interface RMSD, native-contact persistence (Q) on the Pare contacts, buried SASA,
  interface H-bonds/salt bridges, per-residue RMSF.
- **Energetics:** **gmx_MMPBSA** (doi:10.1021/acs.jctc.1c00645) on the equilibrated tail of each replica (relative/
  ranking use only — absolute MM-PBSA on charged SR–SR interfaces is unreliable). **Gold-standard:** umbrella-
  sampling PMF of SR–SR separation and/or **alchemical FEP/TI ΔΔG of the Pare-2005 point mutants** — the strongest
  cross-validation available without new experiments.

## 5. Compute + access

| Step | Tool (free/academic) | Where | Notes |
|---|---|---|---|
| MSA + structure prediction | **AlphaFold2** (`galaxy-australia/alphafold2`, ≤2.3.x — multimer from 2.3) | **usegalaxy.eu GPU** | focused complex (~1.5k aa) queued + run on Galaxy's GPU; **no local GPU needed** |
| AF3 (optional) | AlphaFold3 weights **or** AlphaFold Server | server free (non-commercial) | optional; AF2-multimer suffices for the minimal pipeline (AF3 weights need a Google academic request) |
| Docking cross-check | HADDOCK3 / ClusPro (web) | CPU / web | hours |
| System setup + MD | **GROMACS** suite (`chemteam/gmx_setup`, `gmx_solvate`, `gmx_md`, …) | **usegalaxy.eu** | 3×100 ns **offloaded to Galaxy**; trajectories on scratch |
| Binding energy | gmx_MMPBSA / FEP | Galaxy / CPU-GPU | ranking + per-residue decomposition |

**Compute routing (resolved):** all heavy compute **offloads to usegalaxy.eu**, which hosts both AlphaFold2 and the
full GROMACS MD suite — so the earlier Kaggle free-GPU **queue is no longer on the critical path** (Kaggle stays a
fallback for bespoke GPU work). Galaxy runs each AF/MD job on its own GPU/compute and we poll via BioBlend
(`scripts/galaxy_client.py`). **Storage discipline (per user):** FASTQ/BAM/trajectories and all large intermediates
live on **`s3_scratch_netapp01`** (temporary ~2 TB); only final useful outputs — accepted models, representative
frames, interface/energy tables — are copied to **`files38`** (permanent) and committed here. AF3 academic weights
remain optional.

## 6. Pitfalls (be critical)

1. AlphaFold emits **confident-but-wrong** coiled-coil dimers — require PAE + cross-seed concordance + Pare/Autore
   overlap, not ipTM alone.
2. Parallel/antiparallel + heptad-register ambiguity — nesprin-1α self-associates **antiparallel**; verify (SOCKET2).
3. Keep **disordered regions out** of the complex job (they form spurious contacts, tank PAE).
4. **Spectrin-repeat capping:** never truncate mid-repeat — include a flanking repeat.
5. Report **distributions** across seeds/replicates, not a single score.
6. Test **stoichiometry** explicitly (self-association + mAKAP binding compete for the same N-terminal SR).
7. **MM-PBSA absolute ΔG unreliable** for charged SR–SR — use for ranking + per-residue decomposition; FEP/PMF for
   quantitative ΔG.
8. **No ground truth** — validate against Pare mutagenesis, conservation, and MD stability; ideally predict the
   Pare mutants' ΔΔG as a prospective check.

---

### Key sources
Pare 2005 doi:10.1016/j.yexcr.2004.10.009 · Autore 2013 doi:10.1371/journal.pone.0063633 · Simpson & Roberts 2008
doi:10.1042/BST0361359 · Turcotte 2022 doi:10.1016/j.yjmcc.2022.07.007 · AKAP6 NE-MTOC doi:10.7554/eLife.61669 ·
KASH–SUN doi:10.7554/eLife.60175 · AlphaFold3 doi:10.1038/s41586-024-07487-w · pDockQ doi:10.1038/s41467-022-28865-w
· pDockQ2 doi:10.1093/bioinformatics/btad424 · DockQ doi:10.1371/journal.pone.0161879 · ff19SB
doi:10.1021/acs.jctc.9b00591 · OPC doi:10.1021/jz501780a · CHARMM36m doi:10.1038/nmeth.4067 · gmx_MMPBSA
doi:10.1021/acs.jctc.1c00645 · PRODIGY doi:10.1093/bioinformatics/btw514 · ClusPro doi:10.1038/nprot.2016.169 ·
LiveCoMS doi:10.33011/LIVECOMS.1.1.5067
