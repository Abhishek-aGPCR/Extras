# AlphaFold3 — nesprin-1α2 / AKAP6 fragment complex (Part 5)

AF3 Server, 5 models/job, seed 1. nesprin-1α2 = human residues 1–450; AKAP6/mAKAP = human
585–1187. Chains: dimer jobs = A,B nesprin + C AKAP6; monomer = A nesprin + B AKAP6.
Scores = best (top-ranked) model per job (`complex/af3_scores.json`, `score_af3.py`).

| Job | ipTM | pTM | nes↔AKAP6 ipTM | min-PAE Å | nes-dimer ipTM |
|-----|------|-----|----------------|-----------|----------------|
| WT dimer            | 0.26 | 0.34 | 0.34 | 7.0 | 0.11 |
| Δ(1–29) dimer       | 0.27 | 0.34 | 0.35 | 6.4 | 0.11 |
| CxCD→Ala dimer      | 0.26 | 0.34 | 0.34 | 6.9 | 0.11 |
| WT monomer (1:1)    | 0.47 | 0.46 | 0.47 | 2.7 | —    |

## Verdict (weak / inconclusive for the α2-specific hypothesis)
1. **No confident interface** — all interface ipTM < 0.6 (best 0.47). AF3 does not confidently
   dock these two fragments. The monomer's min-PAE 2.7 Å shows one small confident contact patch,
   but the global interface score stays weak.
2. **Antiparallel self-dimer not recovered** (nes–nes ipTM 0.11) and it *degraded* the AKAP6
   interface (monomer 0.47/2.7 Å > dimer 0.34/7.0 Å). The 1:1 monomer is the better model.
3. **α2 N-terminus / CxCD is not the determinant**: Δ(1–29) and CxCD→Ala leave the interface
   unchanged (0.34–0.35, ~7 Å). The Δ29 deletion is the meaningful control (deletions normally
   move AF3); its null means the weak contact lies in the shared spectrin backbone, not the α2 tag.

## Caveats
AF3 is conservative for elongated spectrin-repeat proteins and transient/avidity-driven binding
(low ipTM ≠ no interaction); fragment boundaries may exclude the true interface; AF3 is insensitive
to point mutations (limits the CxCD arm, but not Δ29).

## Suggested next steps
- Locate the 2.7 Å contact patch in the WT-monomer model (needs the `*_full_data_*.json` PAE map or
  the model `.cif`) to see which nesprin/AKAP6 regions touch — this guides better fragment choices.
- Fragment-scan: pair the nesprin α2 N-term (1–150) against individual AKAP6 spectrin repeats, and/or
  test other AKAP6 regions, rather than one large 603-aa block.
- Treat as hypothesis-level; the interaction (if real) likely needs experimental validation (co-IP,
  the published mAKAP–nesprin-1α biochemistry) rather than fragment AF3.
