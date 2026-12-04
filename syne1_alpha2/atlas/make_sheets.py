#!/usr/bin/env python3
"""Generate the three Tier-1 atlas sheets (SRR -> arm) from the SRA titles."""
import json, sys
OUT = sys.argv[1]  # atlas dir

# ---- GSE151279: metabolic maturation media vs RPMI/B27 ----
g151279 = dict(
    study="PRJNA635378", geo="GSE151279", species="human", layout="paired",
    title="hiPSC-CM metabolic Maturation Media (MM) vs RPMI/B27 (Feyen/Mercola 2020)",
    citation="Feyen DAM, et al. Metabolic Maturation Media Improves Physiological Function of "
             "Human iPSC-Derived Cardiomyocytes. Cell Rep 2020 (GSE151279, PMID 32697997).",
    note="3-arm: baseline d21 CM -> 3 weeks in RPMI/B27 vs 3 weeks in metabolic MM (both d41). "
         "Direct test of whether a maturation medium raises or (like Callaghan C16) suppresses alpha2.",
    samples=[
        dict(srr="SRR11856091", title="Baseline cardiomyocyte rep 1", arm="baseline_d21"),
        dict(srr="SRR11856092", title="Baseline cardiomyocyte rep 2", arm="baseline_d21"),
        dict(srr="SRR11856093", title="Baseline cardiomyocyte rep 3", arm="baseline_d21"),
        dict(srr="SRR11856094", title="3 weeks RPMI rep 1", arm="RPMI_d41"),
        dict(srr="SRR11856095", title="3 weeks RPMI rep 2", arm="RPMI_d41"),
        dict(srr="SRR11856096", title="3 weeks RPMI rep 3", arm="RPMI_d41"),
        dict(srr="SRR11856097", title="3 weeks MM rep 1", arm="MM_d41"),
        dict(srr="SRR11856098", title="3 weeks MM rep 2a", arm="MM_d41"),
        dict(srr="SRR11856099", title="3 weeks MM rep 2b", arm="MM_d41"),
        dict(srr="SRR11856100", title="3 weeks MM rep 3", arm="MM_d41"),
    ])

# ---- GSE336395: long-term maturation timecourse d30/d60/d113 ----
g336395 = dict(
    study="PRJNA1481535", geo="GSE336395", species="human", layout="paired",
    title="hPSC-CM long-term culture maturation timecourse d30/d60/d113 (WTC11)",
    citation="Multi-omic analysis reveals maturation programs in hPSC-CMs during long-term culture "
             "(GSE336395, PMID 42826860).",
    note="Clean monotonic maturation timecourse; tests whether sustained culture keeps raising alpha2.",
    samples=[
        dict(srr="SRR39296864", title="Day30 rep4", arm="d30"),
        dict(srr="SRR39296865", title="Day30 rep3", arm="d30"),
        dict(srr="SRR39296866", title="Day30 rep2", arm="d30"),
        dict(srr="SRR39296867", title="Day30 rep1", arm="d30"),
        dict(srr="SRR39296861", title="Day60 rep3", arm="d60"),
        dict(srr="SRR39296862", title="Day60 rep2", arm="d60"),
        dict(srr="SRR39296863", title="Day60 rep1", arm="d60"),
        dict(srr="SRR39296857", title="Day113 rep4", arm="d113"),
        dict(srr="SRR39296858", title="Day113 rep3", arm="d113"),
        dict(srr="SRR39296859", title="Day113 rep2", arm="d113"),
        dict(srr="SRR39296860", title="Day113 rep1", arm="d113"),
    ])

# ---- GSE312218: MM11 adult-like medium + d35/d100 + primary LV/RV + immature/mature(+FRDA) ----
g312218 = dict(
    study="PRJNA1372691", geo="GSE312218", species="human", layout="paired",
    title="hiPSC-CM adult-like metabolism via MM11 medium + maturation + primary LV/RV (GSE312218)",
    citation="Generation of human cardiomyocytes with adult-like metabolism by a chemically-defined "
             "medium (MM11) for mitochondrial disease modeling (GSE312218, PMID 43006183).",
    note="Mixed design. Maturation contrasts: immature_ctrl vs mature_ctrl, d35 vs d100, and MM11. "
         "primary_LV/RV = adult-heart alpha2 ceiling reference. FRDA arms = disease (kept separate).",
    samples=[
        dict(srr="SRR36273512", title="MM11_Sample1", arm="MM11"),
        dict(srr="SRR36273511", title="MM11_Sample2", arm="MM11"),
        dict(srr="SRR36273510", title="MM11_Sample3", arm="MM11"),
        dict(srr="SRR36273515", title="Day35_Sample1", arm="d35"),
        dict(srr="SRR36273514", title="Day35_Sample2", arm="d35"),
        dict(srr="SRR36273513", title="Day35_Sample3", arm="d35"),
        dict(srr="SRR36273518", title="Day100_Sample1", arm="d100"),
        dict(srr="SRR36273517", title="Day100_Sample2", arm="d100"),
        dict(srr="SRR36273516", title="Day100_Sample3", arm="d100"),
        dict(srr="SRR36273520", title="RV_Sample1", arm="primary_RV"),
        dict(srr="SRR36273519", title="RV_Sample2", arm="primary_RV"),
        dict(srr="SRR36273522", title="LV_Sample1", arm="primary_LV"),
        dict(srr="SRR36273521", title="LV_Sample2", arm="primary_LV"),
        dict(srr="SRR36555375", title="Immature control_1", arm="immature_ctrl"),
        dict(srr="SRR36555373", title="Immature control_2", arm="immature_ctrl"),
        dict(srr="SRR36555370", title="Mature control_1", arm="mature_ctrl"),
        dict(srr="SRR36555365", title="Mature control_2", arm="mature_ctrl"),
        dict(srr="SRR36555367", title="Mature control_3", arm="mature_ctrl"),
        dict(srr="SRR36555374", title="Immature FRDA_1", arm="immature_FRDA"),
        dict(srr="SRR36555372", title="Immature FRDA_2", arm="immature_FRDA"),
        dict(srr="SRR36555371", title="Immature FRDA_3", arm="immature_FRDA"),
        dict(srr="SRR36555369", title="Mature FRDA_1", arm="mature_FRDA"),
        dict(srr="SRR36555366", title="Mature FRDA_2", arm="mature_FRDA"),
        dict(srr="SRR36555368", title="Mature FRDA_3", arm="mature_FRDA"),
    ])

for d, fn in [(g151279, "hipsc_mm_gse151279.json"),
              (g336395, "hipsc_maturation_gse336395.json"),
              (g312218, "hipsc_mm11_gse312218.json")]:
    p = f"{OUT}/{fn}"
    open(p, "w").write(json.dumps(d, indent=2) + "\n")
    arms = {}
    for s in d["samples"]:
        arms[s["arm"]] = arms.get(s["arm"], 0) + 1
    print(f"wrote {fn}: {len(d['samples'])} samples, arms={arms}")
