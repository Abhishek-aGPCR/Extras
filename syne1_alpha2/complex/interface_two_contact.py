#!/usr/bin/env python3
"""Localize the nesprin-1alpha2 <-> AKAP6 interface in the long-AKAP6 AlphaFold3 model
(AKAP6 585-1187 + Zn), to test the TWO-CONTACT model:

  Contact 2 (zinc clasp)  = nesprin alpha2-unique N-terminus (CxCD C25/C27) -> AKAP6 SR1
                            (His822 in Spectrin-1 762-848, His879 in the SR1 linker). Already
                            established in the SR1-only (585-880) model.
  Contact 1 (Pare 2005)   = a SECOND, zinc-INDEPENDENT contact of nesprin's spectrin region to
                            a downstream AKAP6 spectrin repeat. Only modellable once AKAP6 is
                            extended past SR1 -- which this 585-1187 construct does (it adds
                            Spectrin-2, 1036-1150).

Reads the .cif (coordinates) for the real interface and the full_data.json (token contact_probs
+ PAE) for confidence. Classifies every nesprin<->AKAP6 residue contact by AKAP6 region, so the
zinc patch (SR1) and any downstream patch (SR2) separate out.

UNTRUSTED model files are passed as arguments; run isolated:
  python3 -I complex/interface_two_contact.py <model_0.cif> <full_data_0.json>
"""
import sys, json, math
from pathlib import Path

HERE = Path(__file__).resolve().parent
AK_OFF = 584  # chain B label_seq_id r -> AKAP6 residue r + 584

# AKAP6 (UniProt Q13023) annotated spectrin repeats + the zinc-clasp histidines
SR1 = (762, 848)      # Spectrin 1
SR2 = (1036, 1150)    # Spectrin 2
def ak_region(resnum):
    if resnum < SR1[0]:               return "N-term (pre-SR1)"
    if SR1[0] <= resnum <= SR1[1]:    return "SR1 (Spectrin-1)"
    if SR1[1] < resnum < SR2[0]:      return "SR1-SR2 linker"
    if SR2[0] <= resnum <= SR2[1]:    return "SR2 (Spectrin-2)"
    return "post-SR2"

CONTACT_CUT = 4.5   # heavy-atom contact distance (A)

def parse_atoms(path):
    cols, atoms, in_loop = [], [], False
    for line in open(path):
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".", 1)[1]); in_loop = True; continue
        if in_loop and (line.startswith("ATOM") or line.startswith("HETATM")):
            f = line.split(); r = dict(zip(cols, f))
            if r["type_symbol"] == "H":
                continue
            atoms.append((r["label_asym_id"], int(r["label_seq_id"]) if r["label_seq_id"] not in (".", "?") else 0,
                          r["label_comp_id"], r["type_symbol"],
                          float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])))
        elif in_loop and line.startswith("#"):
            break
    return atoms

def main():
    cif, fd = sys.argv[1], sys.argv[2]
    atoms = parse_atoms(cif)
    A = [a for a in atoms if a[0] == "A"]          # nesprin
    B = [a for a in atoms if a[0] == "B"]          # AKAP6
    C = [a for a in atoms if a[0] == "C"]          # Zn
    import numpy as np
    Axyz = np.array([[a[4], a[5], a[6]] for a in A]); Ares = np.array([a[1] for a in A]); Acomp = {a[1]: a[2] for a in A}
    Bxyz = np.array([[a[4], a[5], a[6]] for a in B]); Bres = np.array([a[1] for a in B]); Bcomp = {a[1]: a[2] for a in B}

    # all heavy-atom inter-chain contacts < CONTACT_CUT, reduced to residue pairs (min dist)
    pair_min = {}
    blk = 400
    for i in range(0, len(Bxyz), blk):
        d = np.sqrt(((Axyz[:, None, :] - Bxyz[None, i:i+blk, :]) ** 2).sum(-1))   # |A| x blk
        hit = np.argwhere(d < CONTACT_CUT)
        for ia, jb in hit:
            ar = int(Ares[ia]); br = int(Bres[i + jb]); dd = float(d[ia, jb])
            k = (ar, br)
            if k not in pair_min or dd < pair_min[k]:
                pair_min[k] = dd

    # zinc coordination (atoms within 3.0 A of the Zn)
    zn = C[0]; znxyz = (zn[4], zn[5], zn[6])
    zn_shell = []
    for a in atoms:
        if a[0] == "C":
            continue
        dd = math.dist(znxyz, (a[4], a[5], a[6]))
        if dd <= 3.0:
            resnum = a[1] + AK_OFF if a[0] == "B" else a[1]
            who = f"AKAP6 {a[2]}{resnum}" if a[0] == "B" else f"nesprin {a[2]}{a[1]}"
            zn_shell.append((round(dd, 2), who, a[3]))
    zn_shell.sort()

    # classify residue-pair contacts by AKAP6 region
    patches = {}
    for (ar, br), dd in pair_min.items():
        reg = ak_region(br + AK_OFF)
        patches.setdefault(reg, {"pairs": 0, "nes_res": set(), "ak_res": set(), "min_d": 9})
        p = patches[reg]; p["pairs"] += 1; p["nes_res"].add(ar); p["ak_res"].add(br + AK_OFF)
        p["min_d"] = min(p["min_d"], dd)

    # token-level PAE/contact_probs for confidence per patch
    d = json.load(open(fd)); tc = d["token_chain_ids"]; tr = d["token_res_ids"]; pae = d["pae"]; cp = d["contact_probs"]
    tok = {}
    for idx, (c, r) in enumerate(zip(tc, tr)):
        tok[(c, int(r))] = idx
    def patch_pae(nes_res, ak_local_res):
        vals = []
        for ar in nes_res:
            ia = tok.get(("A", ar))
            if ia is None: continue
            for br in ak_local_res:
                jb = tok.get(("B", br))
                if jb is None: continue
                vals.append(min(pae[ia][jb], pae[jb][ia]))
        vals.sort()
        return vals
    # convert ak_res (AKAP6 numbering) back to local for token lookup
    for reg, p in patches.items():
        ak_local = {r - AK_OFF for r in p["ak_res"]}
        pv = patch_pae(p["nes_res"], ak_local)
        p["median_min_pae"] = round(pv[len(pv)//2], 2) if pv else None
        p["best_min_pae"] = round(pv[0], 2) if pv else None

    order = ["N-term (pre-SR1)", "SR1 (Spectrin-1)", "SR1-SR2 linker", "SR2 (Spectrin-2)", "post-SR2"]
    print(f"AKAP6 construct span: {min(Bres)+AK_OFF}-{max(Bres)+AK_OFF}  (SR1 {SR1[0]}-{SR1[1]}, SR2 {SR2[0]}-{SR2[1]})")
    print(f"Zn coordination shell (<=3.0 A): " + "; ".join(f"{w} {atn} {dd}A" for dd, w, atn in zn_shell))
    print(f"\n{'AKAP6 region':20} {'pairs':>5} {'minD':>5} {'medPAE':>6} {'bestPAE':>7}  nesprin residues")
    out_patches = {}
    for reg in order:
        if reg not in patches: continue
        p = patches[reg]
        nes = sorted(p["nes_res"]); ak = sorted(p["ak_res"])
        print(f"{reg:20} {p['pairs']:>5} {p['min_d']:>5.2f} {str(p['median_min_pae']):>6} {str(p['best_min_pae']):>7}  "
              f"nes[{min(nes)}-{max(nes)}] n={len(nes)}  AKAP6[{min(ak)}-{max(ak)}] n={len(ak)}")
        out_patches[reg] = dict(pairs=p["pairs"], min_dist=round(p["min_d"], 2),
                                median_min_pae=p["median_min_pae"], best_min_pae=p["best_min_pae"],
                                nesprin_residues=nes, akap6_residues=ak)
    out = dict(
        model="nesWT + AKAP6 585-1187 + Zn (long-AKAP6), model 0",
        source=Path(cif).name,
        construct=dict(akap6_span=[int(min(Bres)+AK_OFF), int(max(Bres)+AK_OFF)], SR1=list(SR1), SR2=list(SR2)),
        contact_cutoff_A=CONTACT_CUT,
        zn_shell=[dict(dist=dd, residue=w, atom=atn) for dd, w, atn in zn_shell],
        patches=out_patches)
    (HERE / "af3_interface_two_contact.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print("\nwrote complex/af3_interface_two_contact.json")

if __name__ == "__main__":
    main()
