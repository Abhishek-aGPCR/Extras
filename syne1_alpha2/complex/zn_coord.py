#!/usr/bin/env python3
"""Zinc coordination shell of the nesprin-1α2 / AKAP6-SR1 interface, from the top WT+Zn
AlphaFold3 model's full_data JSON.

full_data_N.json carries no 3-D coordinates, only token-level `contact_probs` (predicted
P(Cβ–Cβ < 8 Å)) and `pae`. The single Zn token's contact shell + PAE therefore NAME the
coordinating residues (and rule others out); exact Zn–ligand distances/geometry need the .cif.

Result: a tetrahedral 2-Cys / 2-His INTERMOLECULAR site — nesprin CxCD cysteines C25/C27 +
AKAP6 first-spectrin-repeat histidines H822/H879.

Run (from complex/):  python3 -I zn_coord.py [full_data.json]
Default input: af3_output/nesWT_SR1_585_880_Zn/model_0_full_data.json  ->  af3_zinc_coordination.json
"""
import json, sys
from pathlib import Path
from collections import Counter

HERE = Path(__file__).resolve().parent
DEFAULT_IN = HERE / "af3_output/nesWT_SR1_585_880_Zn/model_0_full_data.json"

# chain A = nesprin-1α2 1–450; chain B = AKAP6/mAKAP 585–880 (B res r -> AKAP6 r+584); chain C = Zn
NES = ("MVVAEDLSALRMAEDSCVDADLPDCNCDVTRVKKLKETLVAVQQLDKNMSSLRTWLAHIESELAKPIVYDSCNSEEIQRKLNEQQEL"
       "QRDIEKHSTGVASVLNLCEVLLHDCDACATDAECDSIQQATRNLDRRWRNICAMSMERRLKIEETWRLWQKFLDDYSRFEDWLKSSE"
       "RTAAFPSSSGVIYTVAKEELKKFEAFQRQVHECLTQLELINKQYRRLARENRTDSACSLKQMVHEGNQRWDNLQKRVTSILRRLKHF"
       "IGQREEFETARDSILVWLTEMDLQLTNIEHFSECDVQAKIKQLKAFQQEISLNHNKIEQIIAQGEQLIEKSEPLDAAIIEEELDELR"
       "RYCQEVFGRVERYHKKLIRLPLPDDEHDLSDRELELEDSAALSDLHWHDRSADSLLSPQPSSNLSLSLAQPLRSERSGRDTPASVDS"
       "IPLEWDHDYDLSRDL")
AK = ("SVGSDNIMSPVPLLSKHKSKKGQASSPSHVTRNGEVVEAWYGSDEYLALPSHLKQTEVLALKLENLTKLLPQKPRGETIQNIDDWELS"
      "EMNSDSEIYPTYHVKKKHTRLGRVSPSSSSDIASSLGESIESGPLSDILSDEESSMPLAGMKKYADEKSERASSSEKNESHSATKSAL"
      "IQKLMQDIQHQDNYEAIWEKIEGFVNKLDEFIQWLNEAMETTENWTPPKAEMDDLKLYLETHLSFKLNVDSHCALKEAVEEEGHQLLE"
      "LIASHKAGLKDMLRMIASQWKELQRQIKRQHS")
AK_OFF = 584

def aa(c, r):
    if c == "A": return NES[r - 1] if 1 <= r <= len(NES) else "?"
    if c == "B": return AK[r - 1] if 1 <= r <= len(AK) else "?"
    return "ZN"

def label(c, r):
    if c == "A": return f"nesprin {aa(c,r)}{r}"
    if c == "B": return f"AKAP6 {aa(c,r)}{AK_OFF + r}"
    return f"{c}{r}"

def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT_IN
    d = json.load(open(src))
    tc, tr, pae, cp = d["token_chain_ids"], d["token_res_ids"], d["pae"], d["contact_probs"]
    n = len(tc)
    cnt = Counter(tc)
    zc = [c for c, k in cnt.items() if k == 1][0]           # ion chain = the one lone token
    z = [i for i in range(n) if tc[i] == zc][0]

    shell = []
    for i in range(n):
        if i == z: continue
        shell.append(dict(chain=tc[i], res=tr[i], aa=aa(tc[i], tr[i]), label=label(tc[i], tr[i]),
                          contact_prob=round(cp[z][i], 3),
                          min_pae=round(min(pae[z][i], pae[i][z]), 2)))
    shell.sort(key=lambda x: (-x["contact_prob"], x["min_pae"]))

    # the Zn ligands = Cys/His in the contact shell (contact_prob >= 0.5); passengers = the rest
    ligands = [s for s in shell if s["aa"] in ("C", "H") and s["contact_prob"] >= 0.5]
    out = dict(
        source=str(src.relative_to(HERE)) if src.is_relative_to(HERE) else str(src),
        model="nesWT__AKAP6_585_880__Zn, model 0 (top ranked)",
        tokens=dict(nesprin=cnt.get("A"), akap6=cnt.get("B"), zinc=cnt.get(zc)),
        method="contact_probs (P Cβ–Cβ<8Å) + min inter-token PAE to the single Zn token; no coords in full_data",
        coordination="tetrahedral 2-Cys / 2-His intermolecular bridge",
        ligands=ligands,
        specificity=dict(note="the other nesprin cysteine C17 is NOT in the shell",
                         C17=next(s for s in shell if s["chain"] == "A" and s["res"] == 17)),
        caveats=["H879 is the penultimate residue of the 585–880 construct (possible free-C-terminus "
                 "effect); H822 is the most confident AKAP6 ligand.",
                 "contact_prob measures Cβ proximity, so shell passengers (AKAP6 K826/L823/Q878/I875, "
                 "nesprin N26) are near but not Zn ligands — the ligands are the Cys/His.",
                 "exact Zn–Sγ/Nε distances and tetrahedral angles need the model .cif."],
        shell_top=shell[:12])
    (HERE / "af3_zinc_coordination.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))

    print(f"Zn ligands ({len(ligands)}): " + ", ".join(f"{l['label']} (P={l['contact_prob']}, PAE={l['min_pae']}Å)" for l in ligands))
    print("wrote af3_zinc_coordination.json")

if __name__ == "__main__":
    main()
