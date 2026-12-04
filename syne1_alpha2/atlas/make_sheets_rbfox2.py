#!/usr/bin/env python3
"""Generate the two Tier-3 RBFOX2 atlas sheets (SRR -> arm) from BioSample
genotype/treatment, to test whether the nesprin-1a2 junction is under RBFOX2
(splicing-factor) control. Usage: python3 atlas/make_sheets_rbfox2.py atlas"""
import json, sys
OUT = sys.argv[1] if len(sys.argv) > 1 else "atlas"

# ---- GSE335623: RBFOX2 dosage (WT vs het) + isoform-OE rescue (Early/Late) ----
# WTC-11 iPSC-CMs. 5 arms x 4 reps. ACTN2-OE = overexpression-specificity control.
g335623 = dict(
    study="PRJNA1479005", geo="GSE335623", species="human", layout="paired",
    title="RBFOX2 dosage + isoform-OE rescue in WTC-11 iPSC-CMs (GSE335623)",
    citation="RBFOX2 haploinsufficiency and isoform-specific rescue in human iPSC-cardiomyocytes "
             "(GSE335623, PRJNA1479005).",
    note="Tests (1) dosage: WT+FLAG vs het+FLAG; (2) rescue: het + RBFOX2 Late- or Early-isoform "
         "overexpression vs het+FLAG; ACTN2-OE is an overexpression-specificity control. "
         "Question: is the alpha2 junction RBFOX2-controlled, and which RBFOX2 isoform?",
    samples=[
        dict(srr="SRR39183355", title="WT iPSC-CMs FLAG rep4", arm="WT_FLAG"),
        dict(srr="SRR39183356", title="WT iPSC-CMs FLAG rep3", arm="WT_FLAG"),
        dict(srr="SRR39183357", title="WT iPSC-CMs FLAG rep2", arm="WT_FLAG"),
        dict(srr="SRR39183358", title="WT iPSC-CMs FLAG rep1", arm="WT_FLAG"),
        dict(srr="SRR39183351", title="RBFOX2-het FLAG rep4", arm="het_FLAG"),
        dict(srr="SRR39183352", title="RBFOX2-het FLAG rep3", arm="het_FLAG"),
        dict(srr="SRR39183353", title="RBFOX2-het FLAG rep2", arm="het_FLAG"),
        dict(srr="SRR39183354", title="RBFOX2-het FLAG rep1", arm="het_FLAG"),
        dict(srr="SRR39183343", title="RBFOX2-het RBFOX2-Late OE rep4", arm="het_FOX2late"),
        dict(srr="SRR39183344", title="RBFOX2-het RBFOX2-Late OE rep3", arm="het_FOX2late"),
        dict(srr="SRR39183345", title="RBFOX2-het RBFOX2-Late OE rep2", arm="het_FOX2late"),
        dict(srr="SRR39183346", title="RBFOX2-het RBFOX2-Late OE rep1", arm="het_FOX2late"),
        dict(srr="SRR39183347", title="RBFOX2-het RBFOX2-Early OE rep4", arm="het_FOX2early"),
        dict(srr="SRR39183348", title="RBFOX2-het RBFOX2-Early OE rep3", arm="het_FOX2early"),
        dict(srr="SRR39183349", title="RBFOX2-het RBFOX2-Early OE rep2", arm="het_FOX2early"),
        dict(srr="SRR39183350", title="RBFOX2-het RBFOX2-Early OE rep1", arm="het_FOX2early"),
        dict(srr="SRR39183339", title="RBFOX2-het ACTN2 OE rep4", arm="het_ACTN2"),
        dict(srr="SRR39183340", title="RBFOX2-het ACTN2 OE rep3", arm="het_ACTN2"),
        dict(srr="SRR39183341", title="RBFOX2-het ACTN2 OE rep2", arm="het_ACTN2"),
        dict(srr="SRR39183342", title="RBFOX2-het ACTN2 OE rep1", arm="het_ACTN2"),
    ])

# ---- GSE310127: RBFOX2 dosage ladder control -> het -> null ----
g310127 = dict(
    study="PRJNA1365176", geo="GSE310127", species="human", layout="paired",
    title="RBFOX2 dosage ladder (control/het/null) in hiPSC-CMs (GSE310127)",
    citation="RBFOX2 dosage series in human iPSC-cardiomyocytes (GSE310127, PRJNA1365176).",
    note="Clean allele-dose series control(2) -> het(1) -> null(0). Question: does the alpha2 "
         "junction scale with RBFOX2 dosage? Independent differentiations.",
    samples=[
        dict(srr="SRR36061714", title="CTRL_rep1", arm="control"),
        dict(srr="SRR36061715", title="CTRL_rep2", arm="control"),
        dict(srr="SRR36061716", title="CTRL_rep3", arm="control"),
        dict(srr="SRR36061709", title="het_rep4", arm="het"),
        dict(srr="SRR36061710", title="het_rep3", arm="het"),
        dict(srr="SRR36061711", title="het_rep2", arm="het"),
        dict(srr="SRR36061712", title="het_rep5", arm="het"),
        dict(srr="SRR36061713", title="het_rep1", arm="het"),
        dict(srr="SRR36061704", title="null_rep5", arm="null"),
        dict(srr="SRR36061705", title="null_rep4", arm="null"),
        dict(srr="SRR36061706", title="null_rep3", arm="null"),
        dict(srr="SRR36061707", title="null_rep2", arm="null"),
        dict(srr="SRR36061708", title="null_rep1", arm="null"),
    ])

for d, fn in [(g335623, "rbfox2_rescue_gse335623.json"),
              (g310127, "rbfox2_dosage_gse310127.json")]:
    p = f"{OUT}/{fn}"
    open(p, "w").write(json.dumps(d, indent=2) + "\n")
    arms = {}
    for s in d["samples"]:
        arms[s["arm"]] = arms.get(s["arm"], 0) + 1
    print(f"wrote {fn}: {len(d['samples'])} samples, arms={arms}")
