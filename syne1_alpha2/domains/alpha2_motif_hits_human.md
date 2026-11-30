# alpha2 acidic-CxC motif scan — human SwissProt (reviewed)

- Proteome: **20429 proteins, 11,417,710 residues** (organism_id 9606).
- **Positive control** (regex vs the known alpha2 peptides, which are isoform-specific and absent from the canonical giant nesprin-1 entry): human_nesprin1a2_Nterm P1✓/P2✓/P3✓, mouse_nesprin1a2_Nterm P1✓/P2✓/P3✓, rat_nesprin1a2_Nterm P1✓/P2✓/P3✓, zebrafish_nesprin1a2_Nterm P1✓/P2✓/P3✓.
- Motif **P1 `[DE]C.C[DE]`**: 79 proteins match (expected by chance ≈ **32** proteins-worth of sites).
- **P2 `DLP[DE]C.C[DE]`** (contextual) non-nesprin hits: **0**.
- **P3 `D.DLP[DE]C.C[DE]`** (full block) non-nesprin hits: **0**.

## Interpretation
P1 alone is not specific (observed 79 ≈ chance 32); a bare CxC in an acidic patch is common. Specificity comes from the **DLP context (P2/P3)**. **No non-nesprin protein carries the P2/P3 contextual motif** — the alpha2 DLP-DCxCD block is, within this proteome, essentially nesprin-1-private, i.e. a bona fide isoform-specific signature rather than a reused generic module.
