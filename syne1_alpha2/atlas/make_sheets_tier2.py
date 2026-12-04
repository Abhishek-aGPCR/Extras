#!/usr/bin/env python3
"""Generate the two Tier-2 atlas sheets (SRR -> arm) from BioSample
treatment fields, to test whether physical/chemical maturation cues
(nanopatterning, electrical stimulation, pacing, calcium) raise the
nesprin-1a2 junction. Usage: python3 atlas/make_sheets_tier2.py atlas"""
import json, sys
OUT = sys.argv[1] if len(sys.argv) > 1 else "atlas"

# ---- GSE290322: physical-cue escalation MM -> MM+NP -> MM+NP+ES (day42) ----
# iPSC-CMs, all WT, 3 batches (paired): batch3=isWT7 line, batches1-2=iWTD2 line.
# Each arm carries all 3 batches, so the arm contrast is paired/balanced.
g290322 = dict(
    study="PRJNA1227485", geo="GSE290322", species="human", layout="paired",
    title="Physical-cue escalation (MM / +nanopattern / +electrostim) in iPSC-CMs, day42 (GSE290322)",
    citation="Maturation medium + nanopatterning + electrical stimulation in human iPSC-cardiomyocytes "
             "(GSE290322, PRJNA1227485).",
    note="Stepwise addition of physical maturation cues at day42, 3 paired batches/arm: "
         "MM (medium only) -> MM+NP (nanopattern topography) -> MM+NP+ES (nanopattern + electrostimulation). "
         "Question: which physical cue raises the alpha2 junction? (paper flags electrostimulation as key).",
    samples=[
        dict(srr="SRR32467635", title="isWT7 MM day42 (batch3)", arm="MM"),
        dict(srr="SRR32467638", title="iWTD2 MM day42 (batch2)", arm="MM"),
        dict(srr="SRR32467641", title="iWTD2 MM day42 (batch1)", arm="MM"),
        dict(srr="SRR32467634", title="isWT7 MM+NP day42 (batch3)", arm="MM_NP"),
        dict(srr="SRR32467637", title="iWTD2 MM+NP day42 (batch2)", arm="MM_NP"),
        dict(srr="SRR32467640", title="iWTD2 MM+NP day42 (batch1)", arm="MM_NP"),
        dict(srr="SRR32467633", title="isWT7 MM+NP+ES day42 (batch3)", arm="MM_NP_ES"),
        dict(srr="SRR32467636", title="iWTD2 MM+NP+ES day42 (batch2)", arm="MM_NP_ES"),
        dict(srr="SRR32467639", title="iWTD2 MM+NP+ES day42 (batch1)", arm="MM_NP_ES"),
    ])

# ---- GSE201437: 2x2 calcium x pacing in Engineered Heart Tissue ----
# iPSC-CMs (GM23338) in EHT, all WT. Low/High Calcium x No/Ramp Pacing.
g201437 = dict(
    study="PRJNA831794", geo="GSE201437", species="human", layout="paired",
    title="2x2 calcium x pacing in iPSC-CM Engineered Heart Tissue (GSE201437)",
    citation="Physiological calcium and ramped electrical pacing in human iPSC-CM engineered heart tissue "
             "(GSE201437, PRJNA831794).",
    note="2x2 factorial in EHT: {Low,High} extracellular calcium x {No,Ramp} pacing. "
         "Arms LCNP/LCRP/HCNP/HCRP. Question: is pacing and/or physiological calcium an alpha2 lever? "
         "Baseline = LCNP (low Ca, no pacing); fully-stimulated corner = HCRP (high Ca, ramp pacing).",
    samples=[
        dict(srr="SRR18911472", title="Low Ca / No Pacing rep5", arm="LCNP"),
        dict(srr="SRR18911473", title="Low Ca / No Pacing rep4", arm="LCNP"),
        dict(srr="SRR18911476", title="Low Ca / No Pacing rep2", arm="LCNP"),
        dict(srr="SRR18911477", title="Low Ca / No Pacing rep1", arm="LCNP"),
        dict(srr="SRR18911471", title="Low Ca / Ramp Pacing rep2", arm="LCRP"),
        dict(srr="SRR18911474", title="Low Ca / Ramp Pacing rep1", arm="LCRP"),
        dict(srr="SRR18911475", title="Low Ca / Ramp Pacing rep3", arm="LCRP"),
        dict(srr="SRR18911480", title="High Ca / No Pacing rep3", arm="HCNP"),
        dict(srr="SRR18911483", title="High Ca / No Pacing rep2", arm="HCNP"),
        dict(srr="SRR18911484", title="High Ca / No Pacing rep1", arm="HCNP"),
        dict(srr="SRR18911478", title="High Ca / Ramp Pacing rep4", arm="HCRP"),
        dict(srr="SRR18911479", title="High Ca / Ramp Pacing rep1", arm="HCRP"),
        dict(srr="SRR18911481", title="High Ca / Ramp Pacing rep2", arm="HCRP"),
        dict(srr="SRR18911482", title="High Ca / Ramp Pacing rep5", arm="HCRP"),
    ])

for d, fn in [(g290322, "tier2_cues_gse290322.json"),
              (g201437, "tier2_capacing_gse201437.json")]:
    p = f"{OUT}/{fn}"
    open(p, "w").write(json.dumps(d, indent=2) + "\n")
    arms = {}
    for s in d["samples"]:
        arms[s["arm"]] = arms.get(s["arm"], 0) + 1
    print(f"wrote {fn}: {len(d['samples'])} samples, arms={arms}")
