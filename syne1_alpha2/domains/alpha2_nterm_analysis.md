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
