#!/usr/bin/env python3
"""Drive a whole hiPSC-CM / atlas sheet through the Galaxy pipeline until every run settles.

Loops pipeline.advance() over each not-yet-settled sample (idempotent, one Galaxy step per
call), prints a periodic tally, and exits when all requested samples have a result or errored.
Resumable: re-running picks up from each sample's on-disk state. An optional --filter selects a
subset (e.g. the biowire RPMI+B27 arm) so waves can be launched independently.

  python3 atlas/run_sheet.py --sheet atlas/hipsc_cm_conditions.json --filter media=RPMI+B27 platform=biowire-tissue
  python3 atlas/run_sheet.py --sheet atlas/hipsc_cm_conditions.json          # whole sheet
"""
from __future__ import annotations
import argparse, importlib.util, json, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("pl", HERE / "pipeline.py")
pl = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(pl)
RUNS = HERE / "runs"


def settled(srr):
    f = RUNS / f"{srr}.json"
    if not f.exists():
        return None
    st = json.loads(f.read_text())
    if st.get("result"):
        return "done"
    if st.get("error"):
        return "err"
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sheet", required=True)
    ap.add_argument("--filter", nargs="*", default=[], help="field=value selectors (AND)")
    ap.add_argument("--species", default=None)
    ap.add_argument("--layout", default="paired")
    ap.add_argument("--sleep", type=int, default=120)
    ap.add_argument("--max-rounds", type=int, default=240)
    a = ap.parse_args()

    sheet = json.loads(Path(a.sheet).read_text())
    species = a.species or sheet.get("species", "human")
    sel = dict(kv.split("=", 1) for kv in a.filter)
    samples = [s for s in sheet["samples"] if all(str(s.get(k)) == v for k, v in sel.items())]
    srrs = [s["srr"] for s in samples]
    print(f"{len(srrs)} samples selected ({sel or 'all'}); species={species} layout={a.layout}", flush=True)

    for rnd in range(a.max_rounds):
        done = err = 0
        for srr in srrs:
            s = settled(srr)
            if s == "done":
                done += 1; continue
            if s == "err":
                err += 1; continue
            try:
                st = pl.advance(srr, species, a.layout, known=True)
                res = st.get("result")
                if res:
                    print(f"{time.strftime('%H:%M:%S')} DONE {srr} "
                          f"α2={res['alpha2_unique']} giant={res['giant_unique']} "
                          f"share={res.get('alpha2_share_unique')}", flush=True)
            except Exception as e:
                print(f"{time.strftime('%H:%M:%S')} ERR {srr}: {e}", flush=True)
        print(f"{time.strftime('%H:%M:%S')} {Path(a.sheet).stem}: done={done} err={err} "
              f"pending={len(srrs)-done-err}", flush=True)
        if done + err >= len(srrs):
            print(f"ALL {len(srrs)} SETTLED: done={done} err={err}", flush=True)
            return
        time.sleep(a.sleep)


if __name__ == "__main__":
    main()
