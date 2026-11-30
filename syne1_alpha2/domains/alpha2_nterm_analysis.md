# Nesprin-1alpha2-unique N-terminus (exon 1alpha2 peptide)

| species | len | unique N-terminal peptide | shared region starts | net charge | Cys | Cys pos |
|---|---|---|---|---|---|---|
| human | 30 | `MVVAEDLSALRMAEDSCVDADLPDCNCDVT` | `RVKKLKETLVAV` | -7 | 3 | [17, 25, 27] |
| mouse | 30 | `MVVAEDLHGPRMAEDSSVDADLPDCDCDVS` | `RVKKLKETLVAV` | -8 | 2 | [25, 27] |
| rat | 30 | `MVVAEDLRALRMAEDGSVDADLPDCDCDVS` | `RVKKLKETLVAV` | -7 | 2 | [25, 27] |
| zebrafish | 28 | `MVLDMGTDNMAGCPGQDSDLPECDCDIN` | `` | -7 | 3 | [13, 23, 25] |

## Conserved features
- **Strongly acidic**: net charge -7 to -8 in every species (many Asp/Glu, almost no Lys/Arg).
- **Conserved paired-cysteine (C-x-C) motif** near the C-terminal end, within a conserved `D-x-DLP-[DE]C-x-CD-[VI]` block: human DC**N**CD, mouse/rat DC**D**CD, zebrafish EC**D**CD. Two cysteines separated by one residue (CxC) in an acidic context are a candidate structural/metal-binding/redox element.
- Hydrophobic Met-Val-Val/Leu start; the mammalian peptides share `MVVAEDL...RMAED` and the zebrafish is divergent upstream but conserves the acidic-CxC block.

## Next (other proteins with this region)
- BLASTp each peptide vs SwissProt/nr on **Galaxy** (short query -> expect mostly nesprin-1 orthologs; any non-nesprin hit is the interesting signal).
- Motif scan for the acidic-CxC pattern (regex `[DE].{0,2}C.C[DE]`) across reference proteomes; annotate hits' function (candidate shared-function proteins).
- Check ELM / PROSITE / InterPro for a defined motif over the peptide; disorder (the acidic N-terminal extension is likely intrinsically disordered / a short cap on the first spectrin repeat).

## Discovery result — is the acidic-CxC block shared with other proteins?

Scanned reference proteomes (SwissProt reviewed, UniProt REST) for the motif at three
specificities: **P1** `[DE]C.C[DE]` (paired-Cys in acidic context), **P2** `DLP[DE]C.C[DE]`
(the α2 contextual signature), **P3** `D.DLP[DE]C.C[DE]` (full conserved block).

| proteome | proteins | P1 hits (vs chance) | P2 non-nesprin | P3 non-nesprin |
|---|---|---|---|---|
| human (9606) | 20,429 | 79 (≈32) | **0** | **0** |
| zebrafish (7955) | 3,388 | 13 (≈5) | **0** | **0** |

Positive control: the regex matches all four species' α2 peptides at P1/P2/P3 (the α2 N-terminus is
exon-1α2–encoded, so it is absent from the canonical *giant* nesprin-1 SwissProt entry — scanning the
reference proteome legitimately returns no nesprin, which is why the peptides are tested directly).

**Conclusion:** a bare acidic CxC (P1) is mildly enriched but common (real disulfide/metal/redox
motifs); the **DLP-[DE]C-x-C-[DE] context (P2/P3) is carried by no other reviewed protein** in either
proteome. The α2 N-terminal block is a *bona fide isoform-specific signature*, not a reused generic
module. Caveats: SwissProt-reviewed only (zebrafish is under-curated there — ~3.4k reviewed); a TrEMBL
scan and an ELM/PROSITE lookup are optional deepenings. Tool: `domains/motif_scan.py`.
