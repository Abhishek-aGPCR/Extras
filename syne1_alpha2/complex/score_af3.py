#!/usr/bin/env python3
"""Score an AlphaFold3 (Server or local) prediction of the nesprin-1α2 / AKAP6 complex.

Point it at the unzipped AF3 output folder (the ZIP alphafoldserver.com gives you, extracted).
It reads the *_summary_confidences_*.json files (and PAE from *_full_data_*.json if present) and
reports, per model, the metrics that say whether the two proteins actually dock:

  pTM          - global fold confidence (whole assembly)
  ipTM         - INTERFACE confidence; the key number. >0.8 confident, 0.6-0.8 possible, <0.6 weak
  ranking_score- AF3's own model ranking
  chain-pair ipTM / min-PAE - per chain-pair interface confidence (nesprin vs AKAP6)
  has_clash    - steric clash flag

  python3 complex/score_af3.py <af3_output_dir>
"""
from __future__ import annotations
import json, sys, glob, os


def chain_pairs(mat, labels):
    out = []
    n = len(mat)
    for i in range(n):
        for j in range(i + 1, n):
            out.append((labels[i], labels[j], mat[i][j]))
    return out


def grade(iptm):
    if iptm is None:
        return "?"
    return "CONFIDENT" if iptm > 0.8 else ("possible" if iptm >= 0.6 else "weak")


def main():
    if len(sys.argv) < 2:
        print(__doc__); sys.exit(1)
    d = sys.argv[1]
    summ = sorted(glob.glob(os.path.join(d, "**", "*summary_confidences*.json"), recursive=True))
    if not summ:
        print(f"no *summary_confidences*.json under {d}"); sys.exit(1)
    rows = []
    for f in summ:
        c = json.loads(open(f).read())
        labels = c.get("chain_ids") or c.get("token_chain_ids") or \
                 [chr(65 + i) for i in range(len(c.get("chain_pair_iptm", []) or []))]
        cp = c.get("chain_pair_iptm")
        pae = c.get("chain_pair_pae_min")
        iface_iptm = min((v for _, _, v in chain_pairs(cp, labels)), default=None) if cp else None
        rows.append({
            "model": os.path.basename(f).replace("_summary_confidences", "").replace(".json", ""),
            "ptm": c.get("ptm"), "iptm": c.get("iptm"),
            "ranking_score": c.get("ranking_score"),
            "has_clash": c.get("has_clash"), "frac_disordered": c.get("fraction_disordered"),
            "chain_pairs_iptm": chain_pairs(cp, labels) if cp else [],
            "chain_pairs_paemin": chain_pairs(pae, labels) if pae else [],
            "iface_iptm": iface_iptm,
        })
    rows.sort(key=lambda r: (r["ranking_score"] is None, -(r["ranking_score"] or 0)))
    print(f"{'model':<34}{'pTM':>6}{'ipTM':>7}{'rank':>7}  {'iface':>9}  clash")
    for r in rows:
        print(f"{r['model']:<34}{_f(r['ptm']):>6}{_f(r['iptm']):>7}{_f(r['ranking_score']):>7}  "
              f"{grade(r['iface_iptm']):>9}  {r['has_clash']}")
    best = rows[0]
    print(f"\nBest model: {best['model']}")
    print(f"  pTM={_f(best['ptm'])}  ipTM={_f(best['iptm'])}  → interface {grade(best['iface_iptm'])}")
    for a, b, v in best["chain_pairs_iptm"]:
        print(f"  chain {a}–{b}: ipTM={_f(v)}", end="")
        pm = [p for x, y, p in best["chain_pairs_paemin"] if {x, y} == {a, b}]
        print(f"  min-PAE={_f(pm[0])} Å" if pm else "")
    print("\nInterpretation: ipTM>0.8 = the two proteins are predicted to dock confidently; "
          "0.6-0.8 = plausible interface worth MD; <0.6 = no confident interface from this fragment pair.")


def _f(x):
    return f"{x:.3f}" if isinstance(x, (int, float)) else str(x)


if __name__ == "__main__":
    main()
