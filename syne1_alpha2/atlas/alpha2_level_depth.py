#!/usr/bin/env python3
"""Depth-normalized nesprin-1α2 LEVEL (reads per million uniquely-mapped) per arm.

Companion to α2-SHARE. In a multicellular design (e.g. GSE116464 3D microtissues =
CM + EC ± CF) the giant denominator is inflated by non-CM cells, so α2-SHARE penalizes
the mixed arm. α2 is cardiomyocyte-specific, so comparing α2 LEVEL (abundance, depth-
normalized) is the denominator-free test of "do the CMs make more α2?".

Reads each sample's STAR Log.final.out from Galaxy (Uniquely mapped reads number) and
normalizes the stored alpha2_unique. Pools by arm and writes <results>/<stem>_level.json.

  python3 atlas/alpha2_level_depth.py --sheet atlas/hipsc_2d3d_gse116464.json \
      --arm-field arm --out results/hipsc_2d3d_gse116464_level.json
"""
from __future__ import annotations
import argparse, importlib.util, json, re, statistics as stx, time
from collections import defaultdict
from itertools import combinations
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pl)
RUNS = HERE / "runs"


def log_lib_size(gx, star, tries=5):
    """Download STAR Log.final.out for a run and return (uniq_mapped, input_reads)."""
    outs, sj = star.get("outputs", []), star.get("sj_id")
    log_id = None
    for hid in outs:
        if hid == sj:
            continue
        try:
            nm = (gx.gi.datasets.show_dataset(hid).get("name") or "").lower()
        except Exception:
            continue
        if "log" in nm:
            log_id = hid; break
    if log_id is None:
        return None, None
    for i in range(tries):
        try:
            txt = gx.gi.datasets.download_dataset(log_id)
            break
        except Exception:
            if i == tries - 1:
                return None, None
            time.sleep(8 * (i + 1))
    if isinstance(txt, bytes):
        txt = txt.decode("utf-8", "replace")
    grab = lambda lab: (lambda m: float(m.group(1)) if m else None)(
        re.search(re.escape(lab) + r"\s*\|\s*([0-9.]+)", txt))
    return grab("Uniquely mapped reads number"), grab("Number of input reads")


def exact_mwu_two_sided(a, b):
    """Exact Mann-Whitney two-sided p for small samples (a = smaller group preferred)."""
    allv = sorted([(v, 0) for v in a] + [(v, 1) for v in b])
    rank = {(v, g): i for i, (v, g) in enumerate(allv, 1)}
    R = sum(rank[(v, 0)] for v in a)
    N, le, tot = len(a) + len(b), 0, 0
    for c in combinations(range(1, N + 1), len(a)):
        tot += 1
        if sum(c) <= R:
            le += 1
    p1 = le / tot
    return min(1.0, 2 * p1), p1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--arm-field", default="arm")
    ap.add_argument("--out", default=None)
    ap.add_argument("--cm-arm", default="2D_CM", help="reference arm for fold/stat")
    ap.add_argument("--test-arm", default="3D_MT", help="test arm for fold/stat")
    a = ap.parse_args()

    sheet = json.loads(Path(a.sheet).read_text())
    samples = sheet["samples"] if isinstance(sheet, dict) else sheet
    gx = pl.GX()
    by_arm = defaultdict(list)
    rows = []
    for s in samples:
        srr = s["srr"]; arm = s.get(a.arm_field) or s.get("condition")
        st = json.loads((RUNS / f"{srr}.json").read_text())
        res = st.get("result") or {}
        um, ir = log_lib_size(gx, st.get("steps", {}).get("star", {}))
        a2, g = res.get("alpha2_unique", 0), res.get("giant_unique", 0)
        cpm = (a2 / um * 1e6) if um else None
        rec = dict(srr=srr, arm=arm, alpha2_unique=a2, giant_unique=g, uniq_mapped=um,
                   input_reads=ir, alpha2_cpm=cpm, giant_cpm=(g / um * 1e6) if um else None)
        rows.append(rec)
        if cpm is not None:
            by_arm[arm].append(rec)
        print(f"{srr} {arm} α2={a2} uniqMapped={int(um) if um else '?'} α2/M={cpm}", flush=True)

    arms = {}
    for arm, rs in by_arm.items():
        a2 = sum(r["alpha2_unique"] for r in rs); g = sum(r["giant_unique"] for r in rs)
        um = sum(r["uniq_mapped"] for r in rs); cpms = [r["alpha2_cpm"] for r in rs]
        arms[arm] = dict(n=len(rs), alpha2_sum=a2, giant_sum=g, uniq_mapped_mean=um / len(rs),
                         alpha2_cpm_pooled=a2 / um * 1e6, giant_cpm_pooled=g / um * 1e6,
                         alpha2_cpm_mean=stx.mean(cpms), alpha2_cpm_sd=stx.pstdev(cpms),
                         alpha2_cpm_persample=cpms)
    out = dict(sheet=a.sheet, metric="alpha2 reads per million uniquely-mapped (STAR Log.final.out)",
               arms=arms, per_sample=rows)
    if a.cm_arm in arms and a.test_arm in arms:
        cm, mt = arms[a.cm_arm]["alpha2_cpm_persample"], arms[a.test_arm]["alpha2_cpm_persample"]
        p2, p1 = exact_mwu_two_sided(cm, mt)
        out["comparison"] = dict(
            ref=a.cm_arm, test=a.test_arm,
            fold_pooled=arms[a.test_arm]["alpha2_cpm_pooled"] / arms[a.cm_arm]["alpha2_cpm_pooled"],
            giant_fold_pooled=arms[a.test_arm]["giant_cpm_pooled"] / arms[a.cm_arm]["giant_cpm_pooled"],
            mwu_p_two_sided=round(p2, 4), mwu_p_one_sided=round(p1, 4))
    outp = Path(a.out) if a.out else (HERE.parent / "results" / (Path(a.sheet).stem + "_level.json"))
    outp.write_text(json.dumps(out, indent=2))
    print(f"\nwrote {outp}")
    if "comparison" in out:
        c = out["comparison"]
        print(f"{c['test']} / {c['ref']} α2-level fold = {c['fold_pooled']:.2f}x "
              f"(giant {c['giant_fold_pooled']:.2f}x) two-sided p={c['mwu_p_two_sided']}")


if __name__ == "__main__":
    main()
