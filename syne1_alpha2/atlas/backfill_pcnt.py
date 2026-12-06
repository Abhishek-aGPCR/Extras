#!/usr/bin/env python3
"""Backfill PCNT Pcnt B / Pcnt S from every already-aligned human atlas run — zero new STAR compute.

Each completed run stored its STAR SJ.out.tab Galaxy dataset id (steps.star.sj_id). We re-download
that SJ.out.tab and run extract_pcnt (atlas/pipeline.py) on it, alongside the nesprin-a2/giant and
mAKAPbeta counts already stored in the run JSON. Output is one file, results/pcnt_existing_runs.json,
keyed by SRR — the run JSONs are left untouched (no 184-file churn). The readout is the within-locus
Pcnt S share (= 1 - b_marker/total); b_marker_qc (exon15->16) is an independent B-only coverage check.

  python3 atlas/backfill_pcnt.py              # all human completed runs
  python3 atlas/backfill_pcnt.py --workers 8
"""
from __future__ import annotations
import argparse, glob, importlib.util, json, sys, threading, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from galaxy_client import GX  # noqa: E402
_spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pl)

RUNS = HERE / "runs"
OUT = HERE.parent / "results" / "pcnt_existing_runs.json"
_tl = threading.local()


def gx():
    if not getattr(_tl, "gx", None):
        _tl.gx = GX()
    return _tl.gx


def human_runs():
    out = []
    for f in sorted(glob.glob(str(RUNS / "*.json"))):
        try:
            d = json.loads(Path(f).read_text())
        except Exception:
            continue
        if d.get("species") != "human":
            continue
        sj = d.get("steps", {}).get("star", {}).get("sj_id")
        if d.get("completed") and sj:
            out.append(d)
    return out


def one(d):
    srr = d["srr"]
    sj_id = d["steps"]["star"]["sj_id"]
    row = {"srr": srr, "history_id": d.get("history_id")}
    # nesprin + akap6 already in the run JSON (no download)
    res = d.get("result") or {}
    ak = d.get("akap6") or {}
    row.update(a2_unique=res.get("alpha2_unique"), giant_unique=res.get("giant_unique"),
               a2_share=res.get("alpha2_share_unique"),
               akap6_alpha=ak.get("alpha_marker"), akap6_total=ak.get("total"),
               akap6_beta=ak.get("beta"), akap6_beta_share=ak.get("beta_share"))
    try:
        raw = gx().gi.datasets.download_dataset(sj_id)
        sj = raw.decode("utf-8", "replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
        pc = pl.extract_pcnt(sj, "human")
        row.update(pc); row["ok"] = True
    except Exception as e:
        row["ok"] = False; row["error"] = f"{type(e).__name__}: {e}"
    return row


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args()
    runs = human_runs()
    print(f"{len(runs)} human completed runs with sj_id", flush=True)
    rows = []
    t0 = time.time()
    with ThreadPoolExecutor(max_workers=a.workers) as ex:
        futs = {ex.submit(one, d): d["srr"] for d in runs}
        for i, fut in enumerate(as_completed(futs), 1):
            r = fut.result(); rows.append(r)
            if i % 20 == 0 or not r.get("ok"):
                print(f"  [{i}/{len(runs)}] {r['srr']} ok={r.get('ok')} "
                      f"pcnt_s_share={r.get('pcnt_s_share')}", flush=True)
    rows.sort(key=lambda r: (r.get("pcnt_s_share") is None, -(r.get("pcnt_s_share") or 0)))
    ok = sum(1 for r in rows if r.get("ok"))
    meta = {"n": len(rows), "ok": ok, "failed": len(rows) - ok,
            "seconds": round(time.time() - t0, 1),
            "method": "PCNT Pcnt S = total(exon17->18, shared) - b_marker(exon16->17, B-only) from the "
                      "same STAR SJ.out.tab used for nesprin-a2; unique-mapping reads; GRCh38 chr21. "
                      "b_marker_qc = exon15->16 (independent B-only coverage control). "
                      "Pcnt S is muscle-specific (Steinfeldt, Vergarajauregui et al., JCDD 2021).",
            "generated": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    OUT.write_text(json.dumps({"meta": meta, "rows": rows}, indent=2) + "\n")
    print(f"wrote {OUT}  (ok={ok}/{len(rows)}, {meta['seconds']}s)", flush=True)
    # quick top/bottom view
    good = [r for r in rows if r.get("ok") and r.get("total")]
    print(f"\ntop Pcnt S share (of {len(good)} with coverage):")
    for r in good[:12]:
        print(f"  {r['srr']}  S%={r['pcnt_s_share']:.3f}  total={r['total']:>4}  b={r['b_marker']:>4}  "
              f"bqc={r['b_marker_qc']}  a2={r.get('a2_unique')}  beta={r.get('akap6_beta')}")


if __name__ == "__main__":
    main()
