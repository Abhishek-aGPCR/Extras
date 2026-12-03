#!/usr/bin/env python3
"""alpha2 per cardiomyocyte = alpha2_unique junction reads / TNNT2 junction reads.

Both alpha2 (nesprin-1alpha2, chr6:152,164,326 non-canonical GC-AG junction) and TNNT2
(pan-cardiomyocyte marker) are read ONLY from cardiomyocytes, so alpha2/TNNT2 is a
within-CM measure of alpha2 abundance per cardiomyocyte -- it cancels the CM fraction
and so removes the non-CM dilution that biases the alpha2-share in multicellular tissue.

TNNT2 denominator = sum of unique reads over the 16 EXACT canonical TNNT2 splice
junctions (MANE ENST00000656932, GRCh38). The exact junctions (NOT a whole-locus window)
are required: the neighbour gene LAD1 abuts TNNT2, so a locus-sum window leaks LAD1 reads
and makes fibroblast/endothelial arms show spurious "TNNT2" (90-240 reads). With the exact
16 junctions the EC/CF arms fall to background (hundreds total vs 1e5-1e6 in CM arms).

CAVEAT (read before interpreting): TNNT2 per CM itself RISES with sarcomere maturation,
so TNNT2 is CM-content x maturation, not a pure cell count. alpha2/TNNT2 therefore measures
alpha2 relative to the general sarcomere-maturation programme -- it partly divides OUT bulk
maturation. It is the honest CM-marker normalization but is a conservative per-cell estimate.

Parallel SJ.out.tab downloads (thread-local GX). Writes results/hipsc_alpha2_per_cm_tnnt2.json.

Run from the repo (needs Galaxy creds in env for BioBlend, same as pipeline.py):
    python3 atlas/alpha2_per_cm.py
"""
import importlib.util, json, statistics as stx, threading, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from itertools import combinations
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(spec); spec.loader.exec_module(pl)
RUNS = HERE / "runs"

J = pl.JUNCTIONS["human"]
A2 = tuple(J["alpha2_intron"]); GI = tuple(J["giant_intron"]); SCHR = str(J["chrom"]).lstrip("chr")

# TNNT2 MANE ENST00000656932 exons (GRCh38, ascending) -> 16 canonical introns
EX = [(201359014, 201359255), (201359623, 201359663), (201361279, 201361369), (201361913, 201362022),
      (201362386, 201362394), (201363296, 201363406), (201364298, 201364375), (201365191, 201365307),
      (201365610, 201365670), (201366838, 201366871), (201367771, 201367806), (201368162, 201368227),
      (201369816, 201369845), (201372027, 201372041), (201372145, 201372155), (201373214, 201373268),
      (201377623, 201377680)]
TN_INTRONS = {(EX[i][1] + 1, EX[i + 1][0] - 1) for i in range(len(EX) - 1)}
TCHR = "1"

_tl = threading.local()
def gi():
    if not hasattr(_tl, "gx"):
        _tl.gx = pl.GX()
    return _tl.gx.gi

def counts(sj_text):
    if isinstance(sj_text, bytes):
        sj_text = sj_text.decode("utf-8", "replace")
    a2 = g = tn = 0
    for line in sj_text.splitlines():
        c = line.split("\t")
        if len(c) < 9:
            continue
        ch = c[0].lstrip("chr")
        try:
            s, e, u = int(c[1]), int(c[2]), int(c[6])
        except ValueError:
            continue
        if ch == SCHR:
            if (s, e) == A2:
                a2 = u
            elif (s, e) == GI:
                g = u
        elif ch == TCHR and (s, e) in TN_INTRONS:
            tn += u
    return a2, g, tn

def work(item):
    srr, ds, arm = item
    sj = json.load(open(RUNS / f"{srr}.json"))["steps"]["star"]["sj_id"]
    for i in range(5):
        try:
            a2, g, tn = counts(gi().datasets.download_dataset(sj)); break
        except Exception:
            if i == 4:
                raise
            time.sleep(6 * (i + 1))
    return dict(srr=srr, dataset=ds, arm=arm, alpha2=a2, giant=g, tnnt2=tn,
                alpha2_per_tnnt2=(a2 / tn) if tn else None)

def mwu_exact_two_sided(a, b):
    """Exact Mann-Whitney two-sided p by enumerating the rank-sum null (scipy-free)."""
    allv = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    rk = {(v, grp): i for i, (v, grp) in enumerate(allv, 1)}
    R = sum(rk[(v, 0)] for v in a)
    N = len(a) + len(b)
    le = ge = tot = 0
    for c in combinations(range(1, N + 1), len(a)):
        tot += 1
        s = sum(c)
        if s <= R:
            le += 1
        if s >= R:
            ge += 1
    return round(min(1.0, 2 * min(le, ge) / tot), 4)

def gather_rows():
    g = json.load(open(HERE / "hipsc_2d3d_gse116464.json"))
    c = json.load(open(HERE / "hipsc_cm_conditions.json"))
    items = [(s["srr"], "GSE116464", s.get("arm")) for s in g["samples"]]
    items += [(s["srr"], "Callaghan_RPMIB27", ("2D_mono" if s["platform"] == "monolayer" else "3D_biowire"))
              for s in c["samples"] if s.get("media") == "RPMI+B27"]
    rows = []
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(work, it): it for it in items}
        for f in as_completed(futs):
            try:
                r = f.result(); rows.append(r)
                print(f"{r['srr']} {r['dataset']:<18}{str(r['arm']):<11} "
                      f"a2={r['alpha2']:<3} TNNT2={r['tnnt2']:<6}", flush=True)
            except Exception as e:
                print(f"ERR {futs[f][0]}: {e}", flush=True)
    return rows

def main(rows_cache=None):
    # --rows <path> reuses already-counted per-sample rows (α2/giant/tnnt2 from the same
    # SJ.out.tab files) instead of re-downloading from Galaxy -- identical numbers, no network.
    if rows_cache:
        rows = json.load(open(rows_cache))
        print(f"loaded {len(rows)} cached rows from {rows_cache}")
    else:
        rows = gather_rows()
    rows.sort(key=lambda r: (r["dataset"], str(r["arm"]), r["srr"]))

    # per-arm uniq-mapped sums (for TNNT2 CPM) from the committed level results
    gl = json.load(open(ROOT / "results/hipsc_2d3d_gse116464_alpha2.json"))["alpha2_level_depthnorm"]["arms"]
    cl = json.load(open(ROOT / "results/hipsc_cm_conditions_level.json"))["per_sample"]
    um = {("GSE116464", a): gl.get(a, {}).get("uniq_mapped_sum") for a in gl}
    cum = defaultdict(float)
    for s in cl:
        if s.get("media") == "RPMI+B27":
            cum[("Callaghan_RPMIB27", "2D_mono" if s["platform"] == "monolayer" else "3D_biowire")] += s["uniq_mapped"]
    um.update(cum)

    A = defaultdict(list)
    for r in rows:
        A[(r["dataset"], r["arm"])].append(r)

    def arm(ds, a):
        rs = A[(ds, a)]
        A2s = sum(r["alpha2"] for r in rs); TN = sum(r["tnnt2"] for r in rs)
        ratios = [r["alpha2"] / r["tnnt2"] for r in rs if r["tnnt2"]]
        umsum = um.get((ds, a))
        return dict(n=len(rs), alpha2_sum=A2s, tnnt2_sum=TN,
                    alpha2_per_tnnt2_pooled=(A2s / TN) if TN else None,
                    alpha2_per_tnnt2_median=stx.median(ratios) if ratios else None,
                    tnnt2_cpm_pooled=(TN / umsum * 1e6) if umsum else None,
                    _ratios=ratios)

    res = {k: arm(*k) for k in
           [("GSE116464", "2D_CM"), ("GSE116464", "3D_MT"),
            ("GSE116464", "2D_EC"), ("GSE116464", "2D_CF"),
            ("Callaghan_RPMIB27", "2D_mono"), ("Callaghan_RPMIB27", "3D_biowire")]}

    g2, g3 = res[("GSE116464", "2D_CM")], res[("GSE116464", "3D_MT")]
    c2, c3 = res[("Callaghan_RPMIB27", "2D_mono")], res[("Callaghan_RPMIB27", "3D_biowire")]
    folds = dict(
        GSE116464_3D_over_2D=dict(
            per_cm_fold=g3["alpha2_per_tnnt2_pooled"] / g2["alpha2_per_tnnt2_pooled"],
            mwu_two_sided_p=mwu_exact_two_sided(g2["_ratios"], g3["_ratios"]),
            tnnt2_cpm_3D_over_2D=g3["tnnt2_cpm_pooled"] / g2["tnnt2_cpm_pooled"]),
        Callaghan_2D_over_3D=dict(
            per_cm_fold=c2["alpha2_per_tnnt2_pooled"] / c3["alpha2_per_tnnt2_pooled"],
            mwu_two_sided_p=mwu_exact_two_sided(c3["_ratios"], c2["_ratios"]),
            tnnt2_cpm_biowire_over_mono=c3["tnnt2_cpm_pooled"] / c2["tnnt2_cpm_pooled"]))

    out = dict(
        metric="alpha2 per cardiomyocyte = alpha2_unique / TNNT2(16 exact MANE ENST00000656932 junctions); both CM-only",
        generated=time.strftime("%Y-%m-%d"),
        specificity_check="EC/CF arms: TNNT2 = hundreds of reads total vs 1e5-1e6 in CM arms -> exact-junction TNNT2 is CM-specific",
        caveat=("TNNT2 per CM itself RISES with sarcomere maturation, so the more-mature arm has HIGHER TNNT2 CPM "
                "(not lower). alpha2/TNNT2 therefore measures alpha2 relative to the sarcomere-maturation programme: "
                "it partly divides OUT bulk maturation. Honest CM-marker normalization, but a conservative per-cell estimate."),
        correction=("Supersedes the earlier '5.1x is a lower bound on the per-CM increase' for GSE116464. That assumed "
                    "the 3D microtissue had FEWER CMs (EC/CF dilution). TNNT2 shows the opposite -- the more-mature 3D "
                    "arm has ~2.4x MORE TNNT2 per unit RNA -- so per-CM the 3D advantage is ~2.2x, LESS than the 5.1x "
                    "level, and not significant (p=0.29). Not a floor."),
        interpretation=("alpha2 (NE/NE-MTOC maturation) and TNNT2 (sarcomere maturation) are SEPARABLE maturation axes. "
                        "Callaghan: the 2D monolayer makes ~15x more alpha2 per unit sarcomere than the Biowire (which "
                        "has high TNNT2 from mechanical/electrical conditioning but low alpha2) -- NE-MTOC maturation is "
                        "decoupled from contractile maturation and the Biowire does not deliver it (p=0.024). GSE116464: "
                        "per-CM alpha2 is only ~2.2x and n.s., i.e. alpha2 rises roughly proportionally with sarcomere in "
                        "3D stromal co-culture. Net: alpha2 is separately regulated from bulk contractile maturation."),
        arms={f"{d}/{a}": {k: v for k, v in res[(d, a)].items() if k != "_ratios"} for d, a in res},
        folds=folds,
        per_sample=rows)
    outp = ROOT / "results/hipsc_alpha2_per_cm_tnnt2.json"
    json.dump(out, open(outp, "w"), indent=2)
    print(f"\nGSE116464 per-CM 3D/2D = {folds['GSE116464_3D_over_2D']['per_cm_fold']:.2f}x "
          f"(p={folds['GSE116464_3D_over_2D']['mwu_two_sided_p']})")
    print(f"Callaghan per-CM 2D/3D = {folds['Callaghan_2D_over_3D']['per_cm_fold']:.2f}x "
          f"(p={folds['Callaghan_2D_over_3D']['mwu_two_sided_p']})")
    print(f"wrote {outp}")

if __name__ == "__main__":
    import sys
    rc = None
    if "--rows" in sys.argv:
        rc = sys.argv[sys.argv.index("--rows") + 1]
    main(rows_cache=rc)
