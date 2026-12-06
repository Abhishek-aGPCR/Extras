#!/usr/bin/env python3
"""Assemble the nesprin-1a2 upregulation screen for the viewer: every powered dataset we ran
through the a2-junction pipeline, with per-arm a2 LEVEL (CPM) AND AKAP6 (the NE-MTOC partner)
pulled from the same alignments, so the viewer can show whether AKAP6 tracks a2 across conditions.

AKAP6 fields come straight from each run JSON's stored `akap6` block (alpha_marker = mAKAPalpha
exon3->exon4, the alpha-only junction upstream of the beta start; total = shared downstream
junction exon7->exon8 = overall mAKAP; beta = total - alpha = the muscle/cardiac mAKAPbeta
isoform that binds nesprin-1a). uniq_mapped comes from each dataset's *_level.json per_sample.
Output: results/alpha2_upregulation_screen.json (loaded by scripts/08_build_html.py).
Usage: python3 atlas/build_screen.py
"""
import json, glob
from pathlib import Path

HERE = Path(__file__).resolve().parent
RES = HERE.parent / "results"
RUNS = HERE / "runs"

# dataset registry: level JSON + metadata + arm order + the stat-tested contrast
DATASETS = [
    dict(level="hipsc_maturation_gse336395_level.json", geo="GSE336395", tier="1",
         lever="Culture time (d30 -> d113)", cls="time",
         question="Does sustained culture time keep raising a2?",
         verdict="RAISES - the strongest lever, 11.3x (p=0.029)", kind="up",
         arm_order=["d30", "d60", "d113"], ref="d30", test="d113"),
    dict(level="hipsc_mm_gse151279_level.json", geo="GSE151279", tier="1",
         lever="Metabolic-maturation medium (Feyen MM)", cls="medium",
         question="Does a metabolic maturation medium raise or suppress a2?",
         verdict="RAISES - MM 2.2x over RPMI/B27 (p=0.057)", kind="up",
         arm_order=["baseline_d21", "RPMI_d41", "MM_d41"], ref="RPMI_d41", test="MM_d41"),
    dict(level="hipsc_mm11_gse312218_level.json", geo="GSE312218", tier="1",
         lever="MM11 adult-metabolism medium + age + primary heart", cls="medium",
         question="Adult-metabolism medium: raise or suppress? (+ adult-heart ceiling)",
         verdict="MM11 SUPPRESSES (0.19 vs matched d35 1.11); age raises (d100 2.67)", kind="mixed",
         arm_order=["MM11", "d35", "d100", "immature_ctrl", "mature_ctrl",
                    "primary_RV", "primary_LV", "immature_FRDA", "mature_FRDA"],
         ref="d35", test="MM11"),
    dict(level="rbfox2_dosage_gse310127_level.json", geo="GSE310127", tier="3",
         lever="RBFOX2 dosage (control / het / null)", cls="molecular",
         question="Does a2 scale with RBFOX2 allele dose?",
         verdict="NO - dosage-independent (null 1.33x control, p=0.39 n.s.)", kind="flat",
         arm_order=["control", "het", "null"], ref="control", test="null"),
    dict(level="rbfox2_rescue_gse335623_level.json", geo="GSE335623", tier="3",
         lever="RBFOX2 isoform overexpression (rescue)", cls="molecular",
         question="Does RBFOX2 overexpression rescue/raise a2?",
         verdict="NO rescue - Early(immature)-isoform OE suppresses a2 (0.07x het+FLAG)", kind="down",
         arm_order=["WT_FLAG", "het_FLAG", "het_FOX2late", "het_FOX2early", "het_ACTN2"],
         ref="het_FLAG", test="het_FOX2early"),
    dict(level="tier2_cues_gse290322_level.json", geo="GSE290322", tier="2",
         lever="Physical cues: nanopattern + electrical stim", cls="physical",
         question="Does topography / electrical stimulation raise a2?",
         verdict="NO significant effect (nanopattern 1.3x n.s.; e-stim adds nothing; p=0.70)", kind="flat",
         arm_order=["MM", "MM_NP", "MM_NP_ES"], ref="MM", test="MM_NP_ES"),
    dict(level="tier2_capacing_gse201437_level.json", geo="GSE201437", tier="2",
         lever="Calcium x pacing (engineered heart tissue)", cls="physical",
         question="Is pacing and/or physiological calcium an a2 lever?",
         verdict="NO - underpowered null (shallow EHT libraries, 8/14 at a2=0)", kind="flat",
         arm_order=["LCNP", "LCRP", "HCNP", "HCRP"], ref="LCNP", test="HCRP"),
    dict(level="kdm5_gse250210_level.json", geo="GSE250210", tier="3",
         lever="KDM5 inhibition (C70) - H3K4 demethylase", cls="molecular",
         question="Does inhibiting KDM5 (maturation regulator) change a2?",
         verdict=("NO - uninformative a2 floor: a2 <=0.13 CPM in every arm (immature iPSC-CMs at "
                  "~30M depth, mAKAPbeta~0). C70/DMSO 1.32x p=1.0; and KDM5 DRIVES maturation, so "
                  "inhibiting it is the wrong direction to raise a2"),
         kind="flat",
         arm_order=["Control", "DMSO", "C70"], ref="DMSO", test="C70"),
]

ARM_LABELS = {
    "d30": "day 30", "d60": "day 60", "d113": "day 113",
    "baseline_d21": "baseline d21 (immature)", "RPMI_d41": "RPMI/B27 d41", "MM_d41": "metabolic MM d41",
    "MM11": "MM11 medium (d35)", "d35": "standard d35", "d100": "long-term d100",
    "immature_ctrl": "immature ctrl", "mature_ctrl": "mature ctrl",
    "primary_RV": "primary heart RV", "primary_LV": "primary heart LV",
    "immature_FRDA": "immature FRDA", "mature_FRDA": "mature FRDA",
    "control": "control (2 alleles)", "het": "het (1 allele)", "null": "null (0 alleles)",
    "WT_FLAG": "WT + FLAG", "het_FLAG": "het + FLAG (baseline)",
    "het_FOX2late": "het + RBFOX2-Late OE", "het_FOX2early": "het + RBFOX2-Early OE",
    "het_ACTN2": "het + ACTN2 OE (ctrl)",
    "MM": "MM (medium only)", "MM_NP": "MM + nanopattern", "MM_NP_ES": "MM + NP + e-stim",
    "LCNP": "low Ca / no pace", "LCRP": "low Ca / ramp pace",
    "HCNP": "high Ca / no pace", "HCRP": "high Ca / ramp pace",
    "Control": "untreated", "DMSO": "DMSO vehicle", "C70": "C70 (KDM5i)",
}

# ---- PCNT Pcnt S "NE-MTOC trio" panel ---------------------------------------------------------
# Pcnt S (short, muscle NE-MTOC pericentrin isoform) share alongside the within-gene shares of
# nesprin-1a2 and mAKAPbeta, pooled per arm from the backfilled per-run PCNT junction counts
# (results/pcnt_existing_runs.json). Pcnt S has no isoform-specific junction and PCNT is lowly
# expressed, so per-arm Pcnt S is trustworthy only where pooled coverage is adequate.
PCNT_BF = HERE.parent / "results" / "pcnt_existing_runs.json"
PCNT_COV_FLOOR = 40  # pooled total_robust below this => low-confidence Pcnt S fraction (flagged)
PCNT_TIMECOURSES = [
    dict(geo="GSE336395", title="hPSC-CM maturation time course (WTC11)",
         sheet="hipsc_maturation_gse336395.json", immature="d30", mature="d113",
         arm_order=["d30", "d60", "d113"],
         labels={"d30": "day 30 (immature)", "d60": "day 60", "d113": "day 113 (mature)"}),
    dict(geo="GSE151279", title="Feyen metabolic-maturation medium",
         sheet="hipsc_mm_gse151279.json", immature="baseline_d21", mature="MM_d41",
         arm_order=["baseline_d21", "RPMI_d41", "MM_d41"],
         labels={"baseline_d21": "baseline d21 (immature)", "RPMI_d41": "RPMI/B27 d41",
                 "MM_d41": "metabolic MM d41"}),
]
# the deep adult cardiac-muscle endpoint both trajectories move toward
PCNT_ADULT = dict(geo="GSE312218", sheet="hipsc_mm11_gse312218.json", arm="primary_LV",
                  label="adult heart — left ventricle")


def _pcnt_pool(bf, srrs):
    """Pool PCNT/a2/giant/akap6 junction reads across srrs into within-gene shares."""
    ss = [s for s in srrs if s in bf]
    b = sum(bf[s].get("b_marker") or 0 for s in ss)
    tot = sum((bf[s].get("total_robust") if bf[s].get("total_robust") is not None
               else (bf[s].get("total") or 0)) for s in ss)
    a2 = sum(bf[s].get("a2_unique") or 0 for s in ss)
    gi = sum(bf[s].get("giant_unique") or 0 for s in ss)
    aka = sum(bf[s].get("akap6_alpha") or 0 for s in ss)
    akt = sum(bf[s].get("akap6_total") or 0 for s in ss)
    beta = max(akt - aka, 0)
    return dict(n=len(ss), pcnt_b=b, pcnt_total=round(tot, 1),
                pcnt_s_share=(max(1 - b / tot, 0.0) if tot else None),
                a2=a2, giant=gi, a2_share=(a2 / (a2 + gi) if (a2 + gi) else None),
                beta=beta, akap6_total=akt, beta_share=(beta / akt if akt else None),
                low_cov=(tot < PCNT_COV_FLOOR))


def build_pcnt_trio():
    if not PCNT_BF.exists():
        print("  skip pcnt_trio (no backfill file)")
        return None
    bf = {r["srr"]: r for r in json.loads(PCNT_BF.read_text())["rows"]}

    def arms_of(sheet):
        g = {}
        for s in json.loads((HERE / sheet).read_text())["samples"]:
            g.setdefault(str(s.get("arm")), []).append(s["srr"])
        return g

    timecourses, imm_srrs, mat_srrs = [], [], []
    for ds in PCNT_TIMECOURSES:
        g = arms_of(ds["sheet"])
        arms = []
        for a in ds["arm_order"]:
            if a not in g:
                continue
            row = _pcnt_pool(bf, g[a])
            row.update(key=a, label=ds["labels"].get(a, a),
                       is_immature=(a == ds["immature"]), is_mature=(a == ds["mature"]))
            arms.append(row)
            if a == ds["immature"]:
                imm_srrs += g[a]
            if a == ds["mature"]:
                mat_srrs += g[a]
        timecourses.append(dict(geo=ds["geo"], title=ds["title"], arms=arms))

    adult = None
    ga = arms_of(PCNT_ADULT["sheet"]).get(PCNT_ADULT["arm"])
    if ga:
        adult = _pcnt_pool(bf, ga)
        adult.update(geo=PCNT_ADULT["geo"], label=PCNT_ADULT["label"])
        mat_srrs += ga  # the adult heart is a mature endpoint too

    # adult tissue cross-check: the definitive deep skeletal-muscle vs non-muscle contrast
    tissue = None
    tsh = HERE / "pcnt_skeletal_muscle.json"
    if tsh.exists():
        samp = json.loads(tsh.read_text())["samples"]
        deep_mus = [s["srr"] for s in samp if s["arm"] == "muscle" and s["source"] == "GSE157585"]
        nonmus = [s["srr"] for s in samp if s["arm"] == "non-muscle"]
        tissue = {}
        for key, srrs, label in [("skeletal_muscle", deep_mus, "adult skeletal muscle (deep 2×150)"),
                                 ("non_muscle", nonmus, "non-muscle (adipose + fibroblast)")]:
            if srrs:
                tissue[key] = _pcnt_pool(bf, srrs)
                tissue[key]["label"] = label

    return dict(
        cov_floor=PCNT_COV_FLOOR, timecourses=timecourses, adult=adult, tissue=tissue,
        summary=dict(immature=_pcnt_pool(bf, imm_srrs), mature=_pcnt_pool(bf, mat_srrs)),
        note=("Pcnt S share = max(1 - b_marker/total_robust, 0); a2 share = a2/(a2+giant); "
              "mAKAPbeta share = (total-alpha)/total. All are within-gene isoform fractions from "
              "splice-junction reads pooled per arm (results/pcnt_existing_runs.json), so they do "
              "not depend on library size. PCNT is lowly expressed and has no Pcnt-S-specific "
              "junction, so Pcnt S is read from the subtraction and is reliable only where pooled "
              "coverage is adequate (total_robust >= cov_floor); low-coverage arms are flagged. "
              "The robust readout is the immature->mature trend, not any single arm."))


def pool_akap6(per_sample):
    """Pool AKAP6 reads per arm from each sample's stored akap6 block + level uniq_mapped."""
    by = {}
    for r in per_sample:
        srr, arm, um = r["srr"], r["arm"], r.get("uniq_mapped")
        if not um:
            continue
        rf = RUNS / f"{srr}.json"
        if not rf.exists():
            continue
        ak = json.loads(rf.read_text()).get("akap6") or {}
        d = by.setdefault(arm, {"alpha": 0, "total": 0, "um": 0, "n": 0})
        d["alpha"] += ak.get("alpha_marker", 0) or 0
        d["total"] += ak.get("total", 0) or 0
        d["um"] += um
        d["n"] += 1
    out = {}
    for arm, d in by.items():
        um = d["um"]
        beta = max(d["total"] - d["alpha"], 0)
        out[arm] = dict(
            akap6_alpha_cpm=d["alpha"] / um * 1e6, akap6_total_cpm=d["total"] / um * 1e6,
            akap6_beta_cpm=beta / um * 1e6,
            akap6_beta_share=(beta / d["total"]) if d["total"] else None,
            akap6_alpha_reads=d["alpha"], akap6_total_reads=d["total"])
    return out


def spearman(xs, ys):
    n = len(xs)
    if n < 3:
        return None
    def ranks(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0] * n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = (i + j) / 2 + 1
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((rx[i] - mx) * (ry[i] - my) for i in range(n))
    den = (sum((rx[i] - mx) ** 2 for i in range(n)) * sum((ry[i] - my) ** 2 for i in range(n))) ** 0.5
    return num / den if den else None


def main():
    out_datasets = []
    all_a2, all_ak, all_beta = [], [], []   # for the cross-condition AKAP6-vs-a2 correlation
    for ds in DATASETS:
        p = RES / ds["level"]
        if not p.exists():
            print(f"  skip (not yet): {ds['level']}")
            continue
        lvl = json.loads(p.read_text())
        arms_lvl = lvl.get("arms", {})
        if not arms_lvl:
            print(f"  skip (no arms): {ds['level']}")
            continue
        ak = pool_akap6(lvl.get("per_sample", []))
        arms = []
        order = [a for a in ds["arm_order"] if a in arms_lvl] + [a for a in arms_lvl if a not in ds["arm_order"]]
        for a in order:
            x = arms_lvl[a]
            akd = ak.get(a, {})
            row = dict(key=a, label=ARM_LABELS.get(a, a), n=x.get("n"),
                       alpha2_cpm=x.get("alpha2_cpm_pooled"), giant_cpm=x.get("giant_cpm_pooled"),
                       akap6_total_cpm=akd.get("akap6_total_cpm"),
                       akap6_beta_cpm=akd.get("akap6_beta_cpm"),
                       akap6_alpha_cpm=akd.get("akap6_alpha_cpm"),
                       is_ref=(a == ds["ref"]), is_test=(a == ds["test"]))
            arms.append(row)
            if row["alpha2_cpm"] is not None and row["akap6_total_cpm"] is not None:
                all_a2.append(row["alpha2_cpm"]); all_ak.append(row["akap6_total_cpm"])
                all_beta.append(row["akap6_beta_cpm"])
        cmp = lvl.get("comparison", {})
        # AKAP6 fold on the same contrast, to compare with the a2 fold. The muscle isoform beta
        # (mAKAPbeta, the nesprin-1a partner) is the biologically pointed quantity; total = alpha+beta.
        akr, akt = ak.get(ds["ref"], {}), ak.get(ds["test"], {})
        ak_fold = (akt.get("akap6_total_cpm") / akr["akap6_total_cpm"]
                   if akr.get("akap6_total_cpm") else None)
        ak_beta_fold = (akt.get("akap6_beta_cpm") / akr["akap6_beta_cpm"]
                        if akr.get("akap6_beta_cpm") else None)
        out_datasets.append(dict(
            geo=ds["geo"], tier=ds["tier"], lever=ds["lever"], cls=ds["cls"],
            question=ds["question"], verdict=ds["verdict"], kind=ds["kind"],
            arms=arms, ref=ds["ref"], test=ds["test"],
            alpha2_fold=cmp.get("fold_pooled"), giant_fold=cmp.get("giant_fold_pooled"),
            akap6_fold=ak_fold, akap6_beta_fold=ak_beta_fold, p_two=cmp.get("mwu_p_two_sided")))
        print(f"  {ds['geo']:10s} arms={len(arms)} a2_fold={cmp.get('fold_pooled')} ak_fold={ak_fold}")

    rho = spearman(all_a2, all_ak)
    rho_beta = spearman(all_a2, all_beta)
    pcnt_trio = build_pcnt_trio()
    out = dict(
        built=__import__("datetime").date.today().isoformat(),
        metric=("a2 LEVEL = a2-unique junction reads per million uniquely-mapped (STAR). "
                "AKAP6 total = shared downstream junction (exon7->exon8) CPM = overall mAKAP (alpha+beta); "
                "AKAP6-beta (muscle/cardiac mAKAPbeta, the nesprin-1a partner) = total - alpha-marker "
                "(exon3->exon4, the alpha-only junction upstream of the beta start). The two junctions "
                "differ in mappability, so the absolute alpha-vs-beta split within a sample is approximate; "
                "the robust readout is each junction's fold across arms (same junctions, matched depth)."),
        n_datasets=len(out_datasets), datasets=out_datasets,
        akap6_vs_alpha2=dict(
            spearman_rho=rho, spearman_beta_rho=rho_beta, n_arms=len(all_a2),
            note=("Cross-condition correlation of AKAP6 CPM vs a2 CPM across every arm of every dataset: "
                  "tests whether the two NE-MTOC partners move together when a2 is perturbed. The "
                  "muscle-isoform beta correlation (spearman_beta_rho) is the biologically pointed one, and "
                  "it is LOWER than total -- isolating the muscle isoform strips out the neuronal "
                  "alpha-marker that merely tracks library depth between datasets.")),
        pcnt_trio=pcnt_trio)
    (RES / "alpha2_upregulation_screen.json").write_text(json.dumps(out, indent=2) + "\n")
    print(f"\nAKAP6(total)-vs-a2 Spearman rho = {rho} over {len(all_a2)} arms")
    print(f"AKAP6-beta(muscle)-vs-a2 Spearman rho = {rho_beta}")
    print(f"wrote results/alpha2_upregulation_screen.json ({len(out_datasets)} datasets)")


if __name__ == "__main__":
    main()
