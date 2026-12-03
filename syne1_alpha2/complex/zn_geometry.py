#!/usr/bin/env python3
"""Measure the Zn²⁺ coordination geometry in the top WT+Zn AlphaFold3 model (.cif).

Parses the _atom_site loop, finds the Zn atom, lists every atom within a cutoff (the
coordination sphere), and reports Zn–ligand distances + ligand–Zn–ligand angles for the
predicted 2-Cys/2-His site (nesprin C25/C27 Sγ + AKAP6 H822/H879 imidazole N).

Run (from complex/):  python3 -I zn_geometry.py [model.cif]
Default: af3_output/nesWT_SR1_585_880_Zn/model_0.cif  ->  af3_zinc_geometry.json
"""
import json, math, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEFAULT = HERE / "af3_output/nesWT_SR1_585_880_Zn/model_0.cif"
AK_OFF = 584  # chain B label_seq_id r -> AKAP6 residue r+584

def parse_atoms(path):
    cols, atoms, in_loop = [], [], False
    for line in open(path):
        if line.startswith("_atom_site."):
            cols.append(line.strip().split(".", 1)[1]); in_loop = True; continue
        if in_loop and (line.startswith("ATOM") or line.startswith("HETATM")):
            f = line.split()
            r = dict(zip(cols, f))
            atoms.append(dict(
                atom=r["label_atom_id"], comp=r["label_comp_id"], chain=r["label_asym_id"],
                seq=r["label_seq_id"], elem=r["type_symbol"],
                x=float(r["Cartn_x"]), y=float(r["Cartn_y"]), z=float(r["Cartn_z"]),
                b=float(r["B_iso_or_equiv"])))
        elif in_loop and line.startswith("#"):
            break
    return atoms

def dist(a, b): return math.sqrt((a["x"]-b["x"])**2 + (a["y"]-b["y"])**2 + (a["z"]-b["z"])**2)
def angle(a, zn, b):
    v1 = (a["x"]-zn["x"], a["y"]-zn["y"], a["z"]-zn["z"])
    v2 = (b["x"]-zn["x"], b["y"]-zn["y"], b["z"]-zn["z"])
    dot = sum(p*q for p, q in zip(v1, v2))
    n1 = math.sqrt(sum(p*p for p in v1)); n2 = math.sqrt(sum(p*p for p in v2))
    return math.degrees(math.acos(max(-1, min(1, dot/(n1*n2)))))

def rname(at):
    if at["chain"] == "A": return f"nesprin {at['comp']}{at['seq']}"
    if at["chain"] == "B": return f"AKAP6 {at['comp']}{int(at['seq'])+AK_OFF}"
    return f"{at['comp']} {at['chain']}"

def main():
    src = Path(sys.argv[1]) if len(sys.argv) > 1 else DEFAULT
    atoms = parse_atoms(src)
    zn = next(a for a in atoms if a["elem"] == "ZN")
    print(f"parsed {len(atoms)} atoms; Zn at ({zn['x']}, {zn['y']}, {zn['z']}) B={zn['b']}")

    # coordination sphere: all non-Zn atoms within 3.0 Å
    sphere = sorted(((dist(a, zn), a) for a in atoms if a is not zn and dist(a, zn) <= 3.0),
                    key=lambda t: t[0])
    print("\n=== atoms within 3.0 Å of Zn ===")
    for d, a in sphere:
        print(f"  {d:4.2f} Å   {rname(a):<16} {a['atom']:<4} ({a['elem']})  B={a['b']:.1f}")

    # predicted ligands: Cys SG (nes 25/27) + His imidazole N (AKAP6 822=B238, 879=B295)
    def best(chain, seq, names):
        cands = [a for a in atoms if a["chain"] == chain and a["seq"] == str(seq) and a["atom"] in names]
        return min(cands, key=lambda a: dist(a, zn)) if cands else None
    ligdefs = [("nesprin Cys25", best("A", 25, {"SG"})),
               ("nesprin Cys27", best("A", 27, {"SG"})),
               ("AKAP6 His822",  best("B", 238, {"ND1", "NE2"})),
               ("AKAP6 His879",  best("B", 295, {"ND1", "NE2"}))]
    print("\n=== predicted 2-Cys/2-His ligand distances ===")
    ligs = []
    for nm, a in ligdefs:
        if a:
            d = dist(a, zn)
            print(f"  {nm:<16} {a['atom']:<4} Zn–{a['elem']} = {d:.2f} Å   B={a['b']:.1f}")
            ligs.append((nm, a, round(d, 2)))
        else:
            print(f"  {nm:<16} (atom not found)")

    print("\n=== ligand–Zn–ligand angles (tetrahedral ideal 109.5°) ===")
    angles = []
    for i in range(len(ligs)):
        for j in range(i+1, len(ligs)):
            ang = angle(ligs[i][1], zn, ligs[j][1])
            print(f"  {ligs[i][0]} – Zn – {ligs[j][0]}: {ang:.1f}°")
            angles.append(dict(pair=[ligs[i][0], ligs[j][0]], angle_deg=round(ang, 1)))
    mean_dev = sum(abs(a["angle_deg"]-109.5) for a in angles)/len(angles) if angles else None

    out = dict(
        model="nesWT__AKAP6_585_880__Zn, model 0 (top ranked)",
        source=str(src.relative_to(HERE)) if src.is_relative_to(HERE) else str(src),
        zinc=dict(x=zn["x"], y=zn["y"], z=zn["z"], bfactor=zn["b"]),
        coordination_sphere_3A=[dict(dist=round(d, 2), residue=rname(a), atom=a["atom"], elem=a["elem"], b=round(a["b"], 1))
                                for d, a in sphere],
        ligands=[dict(residue=nm, atom=a["atom"], elem=a["elem"], zn_dist=d, bfactor=round(a["b"], 1)) for nm, a, d in ligs],
        angles=angles,
        mean_abs_dev_from_tetrahedral=round(mean_dev, 1) if mean_dev is not None else None,
        geometry_note="Zn–S(Cys) ~2.3 Å and Zn–N(His) ~2.0–2.1 Å are canonical structural-zinc distances.")
    (HERE / "af3_zinc_geometry.json").write_text(json.dumps(out, indent=2, ensure_ascii=False))
    print(f"\nmean |angle − 109.5°| = {mean_dev:.1f}°  (lower = more tetrahedral)")
    print("wrote af3_zinc_geometry.json")

if __name__ == "__main__":
    main()
