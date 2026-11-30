#!/usr/bin/env python3
"""Part 4 - characterize the nesprin-1alpha2-UNIQUE N-terminal peptide (exon 1alpha2).

nesprin-1alpha2 is a C-terminal fragment of giant nesprin-1 PLUS a unique N-terminus encoded by the
internal first exon (exon 1alpha2). Everything after the conserved [RK]VKKL spectrin motif is shared
with the giant isoform; the ~28-30 aa before it is the only strictly alpha2-specific sequence. This
script extracts that unique peptide in human/mouse/rat/zebrafish, writes a FASTA, and reports its
conserved features (acidity, the paired-cysteine C-x-C motif) that make it a candidate functional
element. Downstream: search for other proteins carrying a similar acidic-CxC motif (run on Galaxy).
"""
from __future__ import annotations
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from common import translate  # noqa: E402
from importlib import import_module
m13 = import_module("13_mammalian_alpha2_primers")   # build_mrna

SPEC = {
    "human": ("human_SYNE1", "NM_001347702.2"),
    "mouse": ("mouse_Syne1", "NM_022027.3"),
    "rat": ("rat_Syne1", "XM_006227852.6"),
    "zebrafish": ("zebrafish_syne1a", "syne1a-alpha2-pred-plusDV23-GRCz11"),
}


def unique_nterm(view, tx):
    mrna, bounds, cds_start, intron1 = m13.build_mrna(view, tx)
    prot = translate(mrna[cds_start:]).rstrip("*")
    mo = re.search(r"[RK]VKKL", prot[:60])        # shared spectrin region begins here
    cut = mo.start() if mo else 30
    return prot[:cut], prot[cut:cut + 12]


def main():
    pep, shared = {}, {}
    for sp, (view, tx) in SPEC.items():
        pep[sp], shared[sp] = unique_nterm(view, tx)
    # FASTA
    fa = HERE / "alpha2_nterm.fasta"
    fa.write_text("".join(f">{sp}_nesprin1a2_Nterm {len(pep[sp])}aa\n{pep[sp]}\n" for sp in SPEC))
    # report
    out = ["# Nesprin-1alpha2-unique N-terminus (exon 1alpha2 peptide)\n",
           "| species | len | unique N-terminal peptide | shared region starts | net charge | Cys | Cys pos |",
           "|---|---|---|---|---|---|---|"]
    for sp in SPEC:
        s = pep[sp]
        pos = s.count("K") + s.count("R"); neg = s.count("D") + s.count("E")
        cys = [i + 1 for i, c in enumerate(s) if c == "C"]
        out.append(f"| {sp} | {len(s)} | `{s}` | `{shared[sp]}` | {pos - neg:+d} | {len(cys)} | {cys} |")
    out += [
        "",
        "## Conserved features",
        "- **Strongly acidic**: net charge -7 to -8 in every species (many Asp/Glu, almost no Lys/Arg).",
        "- **Conserved paired-cysteine (C-x-C) motif** near the C-terminal end, within a conserved "
        "`D-x-DLP-[DE]C-x-CD-[VI]` block: human DC**N**CD, mouse/rat DC**D**CD, zebrafish EC**D**CD. "
        "Two cysteines separated by one residue (CxC) in an acidic context are a candidate "
        "structural/metal-binding/redox element.",
        "- Hydrophobic Met-Val-Val/Leu start; the mammalian peptides share `MVVAEDL...RMAED` and the "
        "zebrafish is divergent upstream but conserves the acidic-CxC block.",
        "",
        "## Next (other proteins with this region)",
        "- BLASTp each peptide vs SwissProt/nr on **Galaxy** (short query -> expect mostly nesprin-1 "
        "orthologs; any non-nesprin hit is the interesting signal).",
        "- Motif scan for the acidic-CxC pattern (regex `[DE].{0,2}C.C[DE]`) across reference proteomes; "
        "annotate hits' function (candidate shared-function proteins).",
        "- Check ELM / PROSITE / InterPro for a defined motif over the peptide; disorder (the acidic "
        "N-terminal extension is likely intrinsically disordered / a short cap on the first spectrin repeat).",
    ]
    (HERE / "alpha2_nterm_analysis.md").write_text("\n".join(out) + "\n")
    print("\n".join(out))
    print(f"\nwrote {fa} and {HERE/'alpha2_nterm_analysis.md'}")


if __name__ == "__main__":
    main()
