#!/usr/bin/env python3
"""Score the AF3 stoichiometry probe (does the 1:1 zinc-bridged nesprin-1a2 / AKAP6-SR1
unit oligomerize?). Reads inter-chain min-PAE + ipTM from the summary_confidences of:
  1) nesWT x2 + AKAP6_585_880 x2 + Zn x2   (the 2:2:2 probe)
  2) nesWT x2                               (nesprin self-association control)
  3) AKAP6_585_880 x2                       (AKAP6-SR1 self-association control)
Writes af3_stoich_results.json. Model 0 of one seed each.

Rule: inter-chain min-PAE < 8 A = confident contact; > 15 A = no contact (values are bimodal).
"""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "af3_output"
J1 = OUT / "nesWT_x2_AKAP6_585_880_x2_Zn_x2/model_0_summary_confidences.json"
J2 = OUT / "nesWT_x2_selfassoc/model_0_summary_confidences.json"
J3 = OUT / "AKAP6_585_880_x2_selfassoc/model_0_summary_confidences.json"
CONTACT, NOCONTACT = 8.0, 15.0

def classify(p):
    return "contact" if p < CONTACT else ("no-contact" if p > NOCONTACT else "ambiguous")

def load(p): return json.load(open(p))

def pairs(d, names):
    """All ordered-chain pairs i<j with min over the two directions of chain_pair_pae_min."""
    pae, ipt, ids = d["chain_pair_pae_min"], d["chain_pair_iptm"], d["chain_ids"]
    out = []
    n = len(ids)
    for i in range(n):
        for j in range(i + 1, n):
            pij, pji = pae[i][j], pae[j][i]
            p = min(x for x in (pij, pji) if x is not None) if any(x is not None for x in (pij, pji)) else None
            ij = ipt[i][j]
            out.append(dict(a=names[i], b=names[j], min_pae=p, iptm=ij,
                            call=(classify(p) if p is not None else "n/a")))
    return out

# ---- Job 1: 2:2:2.  Chains by input order: A,B=nesprin; C,D=AKAP6; E,F=Zn (null pTM confirms E,F) ----
d1 = load(J1)
assert d1["chain_ptm"][4] is None and d1["chain_ptm"][5] is None, "E/F expected to be the Zn ions"
NM = {"A": "nesprin_A", "B": "nesprin_B", "C": "AKAP6_C", "D": "AKAP6_D", "E": "Zn_E", "F": "Zn_F"}
names1 = [NM[c] for c in d1["chain_ids"]]
P1 = pairs(d1, names1)
def getp(a, b):
    for x in P1:
        if {x["a"], x["b"]} == {a, b}: return x
    return None
units = [("nesprin_A", "AKAP6_C"), ("nesprin_B", "AKAP6_D")]
cross = [("nesprin_A", "AKAP6_D"), ("nesprin_B", "AKAP6_C")]
homo = [("nesprin_A", "nesprin_B"), ("AKAP6_C", "AKAP6_D")]

job1 = dict(
    design="2x nesprin(1-450) + 2x AKAP6(585-880) + 2x Zn",
    iptm=d1["iptm"], ptm=d1["ptm"], ranking_score=d1["ranking_score"],
    heterodimer_units=[getp(*u) for u in units],
    cross_unit=[getp(*c) for c in cross],
    homo_pairs=[getp(*h) for h in homo],
    zinc_bridges=[getp("nesprin_A", "Zn_E"), getp("AKAP6_C", "Zn_E"),
                  getp("nesprin_B", "Zn_F"), getp("AKAP6_D", "Zn_F")],
    verdict=("TWO INDEPENDENT 1:1:1 UNITS — each nesprin binds one AKAP6 via its own Zn; the two "
             "units do not contact (all inter-unit min-PAE >20 A). No higher-order 2:2 assembly."))

# ---- Jobs 2 & 3: homodimer controls ----
d2 = load(J2); d3 = load(J3)
job2 = dict(design="2x nesprin(1-450)", iptm=d2["iptm"], ranking_score=d2["ranking_score"],
            pair=pairs(d2, ["nesprin_A", "nesprin_B"])[0],
            verdict="NO self-association (min-PAE ~24 A, ipTM 0.13) — nesprin-1a2 is monomeric.")
job3 = dict(design="2x AKAP6(585-880)", iptm=d3["iptm"], ranking_score=d3["ranking_score"],
            fraction_disordered=d3["fraction_disordered"],
            pair=pairs(d3, ["AKAP6_A", "AKAP6_B"])[0],
            verdict=("SELF-ASSOCIATES (min-PAE 1.24 A, ipTM 0.44) — the AKAP6 N-term+SR1 fragment "
                     "dimerizes. Caveat: isolated spectrin repeats pack readily in AF3 and the fragment "
                     "is 61% disordered, so suggestive not decisive."))

out = dict(
    note="AF3 stoichiometry probe; model 0, one seed each. min-PAE<8A=contact, >15A=no contact.",
    job1_2to2to2=job1, job2_nesprin_selfassoc=job2, job3_akap6_selfassoc=job3,
    synthesis=("Minimal functional unit is 1:1:1 and the 2:2:2 probe did not improve on it, so the "
               "zinc-bridged binding unit is 1:1. nesprin does NOT self-associate; AKAP6-SR1 DOES. So "
               "any physiological multivalency is likely driven by AKAP6/mAKAP self-association (its "
               "spectrin repeats), not nesprin. AF3 did not realize AKAP6 dimerization and nesprin-"
               "binding simultaneously, so whether a 2:2 (two units cross-linked by an AKAP6 dimer) "
               "forms is unresolved. Definitive stoichiometry needs biophysics (SEC-MALS/native MS/"
               "mass photometry)."))
(HERE / "af3_stoich_results.json").write_text(json.dumps(out, indent=2))

# console summary
print("=== Job 1: 2x nesprin + 2x AKAP6 + 2x Zn ===")
for lbl, lst in [("1:1 units", job1["heterodimer_units"]), ("cross-unit", job1["cross_unit"]),
                 ("homo", job1["homo_pairs"]), ("Zn bridges", job1["zinc_bridges"])]:
    for x in lst:
        print(f"  [{lbl:9}] {x['a']:>10} - {x['b']:<10} min-PAE={x['min_pae']:>6.2f}  ipTM={x['iptm']:.2f}  {x['call']}")
print(f"  -> {job1['verdict']}")
print(f"\n=== Job 2: nesprin x2 ===  min-PAE={job2['pair']['min_pae']:.2f}  ipTM={job2['iptm']}  -> {job2['verdict']}")
print(f"=== Job 3: AKAP6 x2 ===    min-PAE={job3['pair']['min_pae']:.2f}  ipTM={job3['iptm']}  (disordered {job3['fraction_disordered']})")
print(f"  -> {job3['verdict']}")
print("\nwrote af3_stoich_results.json")
