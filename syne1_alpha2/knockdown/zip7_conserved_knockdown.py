#!/usr/bin/env python3
"""Design pan-species (human / mouse / rat) shRNA / miRNA knockdowns of ZIP7 (SLC39A7).

Strategy: a single construct that works in all three species must target a site whose
19-21 nt is IDENTICAL in the human, mouse and rat SLC39A7 mRNAs. We scan the three RefSeq
CDS for exactly-conserved, transcript-unique 21-mers, score them against standard siRNA
rules (Ui-Tei asymmetry/AU, Reynolds GC, no poly-runs, no UGUGU immunostim motif), pick a
non-overlapping panel, and emit siRNA duplexes, pol-III shRNA hairpins + pLKO.1 cloning
oligos, and full miR-E (optimized miR-30) 97-mer shRNAmir cassettes, plus scramble +
published luciferase miR-E controls.

Inputs (knockdown/cds/, NCBI RefSeq, fetched via E-utilities — see fetch_cds.sh):
  human  SLC39A7  NM_006979.3    (isoform 1, 469 aa)      human iso2 NM_001288777.2 (344 aa)
  mouse  Slc39a7  NM_008202.2    (476 aa)
  rat    Slc39a7  NM_001008885.2 (468 aa)

Run (sequences are third-party reference data; run isolated, pass the dir as an argument):
  python3 -I knockdown/zip7_conserved_knockdown.py knockdown/cds > knockdown/zip7_knockdown_constructs.json

NOTE: on-target pan-species identity is guaranteed by construction; genome-wide specificity
is NOT — BLAST each guide (and check SLC39A paralogs) before ordering.
"""
import sys, re, json, random, glob, os

LOOP = "CTCGAG"                 # pLKO.1 / pSUPER-compatible 6-nt loop
# miR-E (optimized miR-30) backbone constants (DNA, 5'->3'), verbatim from the published
# 97-mer template (Fellmann et al. 2013 Cell Rep 10.1016/j.celrep.2013.11.020; Nat Protoc
# shRNA-transgenic-mouse pipeline). Cross-checked against >=3 independent PMC full-text
# miR-E/miR-30 constructs (shLuc, shNFAT5, miGPIbA): 18 + 22 + 19 + 22 + 16 = 97 nt.
MIRE_ARM5 = "TGCTGTTGACAGTGAGCG"   # 5' basal stem / miR-30 context (18 nt)
MIRE_LOOP = "TAGTGAAGCCACAGATGTA"  # miR-E loop (19 nt)
MIRE_ARM3 = "TGCCTACTGCCTCGGA"     # 3' basal-stem element — the miR-E optimization (16 nt)
# chosen panel: two sites in the conserved aa~321-325 patch (hit both human isoforms + m + r),
# plus one independent site at aa~39 that also retains human isoform-2 coverage.
CHOSEN = [961, 973, 115]        # 0-based start in the HUMAN NM_006979.3 CDS
NAMES = {961: "ZIP7-sh1", 973: "ZIP7-sh2", 115: "ZIP7-sh3"}

comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
rna = lambda s: s.replace("T", "U")
gc = lambda s: 100.0 * (s.count("G") + s.count("C")) / len(s)
maxrun = lambda s: max((len(m.group(0)) for m in re.finditer(r"(.)\1*", s)), default=0)
immuno = lambda s: any(m in s for m in ("TGTGT", "GTCCTTCAA", "TATAAA"))


def mir_e_97mer(guide22):
    """Authentic miR-E (optimized miR-30) 97-mer shRNAmir cassette (DNA, 5'->3').

    Layout: 5'arm + passenger(22) + loop + guide(22) + 3'arm, NO XhoI/EcoRI PCR/cloning arms.
    The passenger is revcomp(guide) with its 5'-most base swapped to create ONE mismatch at
    the base of the stem (the endogenous-miR-30 mimic required for correct Drosha/Dicer
    processing). Swap rule (Nat Protoc pipeline, verified against published miR-E constructs):
    guide 3' base A/T -> passenger[0]=C ; guide 3' base C/G -> passenger[0]=A."""
    g = guide22.upper().replace("U", "T")
    assert len(g) == 22, "miR-E guide must be 22 nt"
    passenger = ("C" if g[-1] in "AT" else "A") + rc(g)[1:]   # base-of-stem mismatch at pos 1
    cassette = MIRE_ARM5 + passenger + MIRE_LOOP + g + MIRE_ARM3
    return dict(passenger22_5to3=passenger, guide22_5to3=g,
                arm5=MIRE_ARM5, loop=MIRE_LOOP, arm3=MIRE_ARM3,
                mir_e_97mer_DNA_5to3=cassette, length_nt=len(cassette))


def read_one(path):
    seq = []
    for l in open(path):
        if not l.startswith(">"):
            seq.append(l.strip())
    return "".join(seq).upper().replace("U", "T")


def load(cdsdir):
    f = {os.path.basename(p): p for p in glob.glob(f"{cdsdir}/*.fa")}
    get = lambda key: read_one(next(p for n, p in f.items() if key in n))
    return (get("human_SLC39A7_NM"), get("mouse_Slc39a7"), get("rat_Slc39a7"),
            get("isoform2"))


def scan(H, M, R, H2, L=21):
    mset = {M[i:i + L] for i in range(len(M) - L + 1)}
    rset = {R[i:i + L] for i in range(len(R) - L + 1)}
    rows = []
    for i in range(len(H) - L + 1):
        t = H[i:i + L]
        if t not in mset or t not in rset:
            continue
        if H.count(t) != 1 or M.count(t) != 1 or R.count(t) != 1:
            continue
        s19, g19 = t[:19], rc(t[:19])
        g = gc(s19)
        uI = s19[18] in "AT"; uII = s19[0] in "GC"
        uIII = sum(c in "AT" for c in s19[12:19]) >= 4
        uIV = re.search(r"[GC]{10,}", s19) is None
        gimm = immuno(g19)
        if not (30 <= g <= 58 and maxrun(t) < 4 and "TTTT" not in t and "AAAA" not in t
                and i >= 60 and uIV):
            continue
        sc = (2 * uI + uII + 2 * uIII + (2 if 40 <= g <= 50 else 1 if 34 <= g <= 55 else 0)
              + (1 if (s19 in H2 or t in H2) else 0) + (1 if 0.12 <= i / len(H) <= 0.9 else 0)
              - (2 if gimm else 0) - (1 if immuno(s19) else 0))
        rows.append(dict(i=i, hpos_cds=i + 1, aa=(i // 3) + 1, target21=t, sense19=s19,
                         guide19=g19, gc19=round(g, 1), uitei_4of4=(uI and uII and uIII and uIV),
                         guide_UGUGU=gimm, in_human_iso2=(s19 in H2 or t in H2), score=sc))
    rows.sort(key=lambda c: (-c["score"], abs(c["gc19"] - 45)))
    return rows


def construct(H, M, R, H2, i):
    t21, t22 = H[i:i + 21], H[i:i + 22]
    s19, as21 = t21[:19], rc(t21)
    g19 = rc(s19)
    cons = dict(human=t21 in H, mouse=t21 in M, rat=t21 in R, human_iso2=(t21 in H2 or s19 in H2))
    # pLKO.1 AgeI/EcoRI annealing oligos (verified: 5'-CCGG.. overhang = AgeI, 5'-AATT.. = EcoRI)
    fwd = f"CCGG{t21}{LOOP}{as21}TTTTTG"
    rev = f"AATTCAAAAA{t21}{LOOP}{as21}"
    return dict(
        name=NAMES.get(i, f"ZIP7-sh@{i+1}"), human_cds_pos=i + 1, aa_approx=(i // 3) + 1,
        conserved=cons,
        target_mRNA_19_5to3=rna(s19), gc_pct=round(gc(s19), 1),
        siRNA_duplex=dict(sense_passenger_5to3=rna(s19) + "dTdT",
                          antisense_guide_5to3=rna(g19) + "dTdT",
                          guide_5prime=g19[0], seed_g2_8=rna(g19[1:8])),
        shRNA_hairpin=dict(sense21=t21, loop=LOOP, antisense21=as21, terminator="TTTTT",
                           expressed_hairpin_DNA=f"{t21}{LOOP}{as21}TTTTT",
                           pLKO1_oligo_fwd_5to3=fwd, pLKO1_oligo_rev_5to3=rev),
        miR_E_shRNAmir={**dict(target22=t22, guide22_5to3=rna(rc(t22))),
                        **mir_e_97mer(rc(t22)),
                        "note": ("97-mer = 5'arm + passenger22(base-of-stem mismatch) + loop + "
                                 "guide22 + 3'arm; the functional miR-E hairpin only, NO XhoI/"
                                 "EcoRI PCR arms. Express from an RNA-pol-II / miR-E vector "
                                 "(e.g. LT3GEPIR, SGEP).")},
    )


def scramble(guide19, pool_seq, seed=7):
    random.seed(seed)
    p = list(guide19)
    for _ in range(8000):
        random.shuffle(p)
        cand = "".join(p)
        if cand == guide19:
            continue
        tt = rc(cand)
        if any(tt[k:k + 15] in pool_seq for k in range(len(tt) - 14)):
            continue
        return cand
    return None


def main():
    cdsdir = sys.argv[1]
    H, M, R, H2 = load(cdsdir)
    rows = scan(H, M, R, H2)
    panel = [construct(H, M, R, H2, i) for i in CHOSEN]
    scr = scramble(rc(H[961:980]), H + M + R + H2)          # 19-nt siRNA/shRNA scramble
    scr22 = scramble(rc(H[961:983]), H + M + R + H2)        # 22-nt scramble for the miR-E control
    control = None
    if scr:
        control = dict(name="shSCR (control, GC-matched to ZIP7-sh1)",
                       antisense_guide_5to3=rna(scr) + "dTdT",
                       sense_passenger_5to3=rna(rc(scr)) + "dTdT",
                       shRNA_sense21=rc(scr) + "GG",
                       note="Shuffled sh1 guide; no 15-mer match to h/m/r/iso2 ZIP7 CDS. BLAST before use.")
        if scr22:
            control["miR_E_shRNAmir"] = {
                **mir_e_97mer(scr22),
                "note": "22-nt shuffle of the sh1 guide; no 15-mer match to h/m/r/iso2 ZIP7 CDS. BLAST before use."}
        control["published_reference_control_miR_E"] = dict(
            name="luciferase-directed non-targeting miR-E (field-standard, recommended)",
            guide22_5to3="TTAATCAGAGACTTCAGGCGGT",
            mir_e_97mer_DNA_5to3=("TGCTGTTGACAGTGAGCG" "CCCGCCTGAAGTCTCTGATTAA"
                                  "TAGTGAAGCCACAGATGTA" "TTAATCAGAGACTTCAGGCGGT"
                                  "TGCCTACTGCCTCGGA"),
            note="Luciferase has no mammalian target; sequence taken verbatim from a published "
                 "miR-E construct. Use as a neutral control alongside shSCR.")
    out = dict(
        gene="SLC39A7 / Slc39a7 (ZIP7)",
        cds_refs=dict(human="NM_006979.3", mouse="NM_008202.2", rat="NM_001008885.2",
                      human_isoform2="NM_001288777.2"),
        strategy="single construct per site; 19-21 nt identical in human+mouse+rat (and human iso2)",
        n_conserved_unique_filtered=len(rows),
        ranked_candidates=[{k: r[k] for k in ("name", "hpos_cds", "aa", "target21", "sense19",
                                              "guide19", "gc19", "uitei_4of4", "guide_UGUGU",
                                              "in_human_iso2", "score")}
                           if False else r for r in rows[:10]],
        panel=panel, control=control,
        caveats=["On-target pan-species identity guaranteed; genome-wide off-target is NOT — "
                 "BLAST each 19-mer guide against human/mouse/rat RefSeq and check SLC39A paralogs.",
                 "ZIP7-sh2 guide contains a UGUGU motif (minor TLR concern for synthetic siRNA; "
                 "negligible for expressed shRNA). Prefer ZIP7-sh1 as lead.",
                 "Validate knockdown by RT-qPCR and ZIP7 Western; functional readouts: "
                 "cytosolic Zn2+ (FluoZin-3), phospho-ZIP7(S275/276)."])
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
