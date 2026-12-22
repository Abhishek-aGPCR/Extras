#!/usr/bin/env python3
"""Compare AF3 WT vs nes C25A/C27A mutant: Zn coordination + nesprin-AKAP6 interface.
Reads UNTRUSTED uploaded AF3 outputs by absolute path (passed as args). No imports from data dir.
Usage: python3 -I analyze_cys_mutant.py <mutant_dir> <wt_dir> <out_json>
"""
import sys, json, os, re, glob, math

try:
    import numpy as np
    HAVE_NP = True
except Exception:
    HAVE_NP = False

def load_summaries(d):
    out = []
    for p in glob.glob(os.path.join(d, "*summary_confidences*.json")):
        try:
            with open(p) as f:
                s = json.load(f)
        except Exception:
            continue
        m = re.search(r'summary_confidences_(\d+)\.json$', p) or re.search(r'model_(\d+)_summary', p)
        idx = int(m.group(1)) if m else -1
        out.append({"idx": idx, "path": p, "s": s})
    out.sort(key=lambda t: t["s"].get("ranking_score", -1), reverse=True)
    return out

def find_cif(d, idx):
    for cand in (os.path.join(d, f"*model_{idx}.cif"),):
        g = glob.glob(cand)
        if g:
            return g[0]
    # WT style
    g = glob.glob(os.path.join(d, f"model_{idx}.cif"))
    return g[0] if g else None

def parse_cif_atoms(path):
    with open(path) as f:
        lines = f.readlines()
    n = len(lines); i = 0
    while i < n:
        if lines[i].strip() == 'loop_':
            j = i + 1; hdr = []
            while j < n and lines[j].strip().startswith('_'):
                hdr.append(lines[j].strip()); j += 1
            if hdr and hdr[0].startswith('_atom_site.'):
                cols = [h.split('.', 1)[1] for h in hdr]
                ci = {name: k for k, name in enumerate(cols)}
                atoms = []
                k = j
                while k < n:
                    s = lines[k].strip()
                    if s == '' or s == '#' or s.startswith('loop_') or s.startswith('_'):
                        break
                    toks = s.split()
                    if len(toks) == len(cols):
                        atoms.append(toks)
                    k += 1
                return ci, atoms
            else:
                i = j; continue
        i += 1
    raise RuntimeError("no _atom_site loop in " + path)

def rec(ci, t):
    g = lambda name: t[ci[name]] if name in ci else None
    try:
        x = float(g('Cartn_x')); y = float(g('Cartn_y')); z = float(g('Cartn_z'))
    except Exception:
        return None
    try:
        b = float(g('B_iso_or_equiv'))
    except Exception:
        b = None
    return {
        "group": g('group_PDB'),
        "elem": (g('type_symbol') or '').upper(),
        "atom": (g('label_atom_id') or '').strip('"'),
        "comp": g('label_comp_id'),
        "chain": g('auth_asym_id') or g('label_asym_id'),
        "resi": g('auth_seq_id') or g('label_seq_id'),
        "xyz": (x, y, z), "plddt": b,
    }

def dist(a, b):
    return math.sqrt((a[0]-b[0])**2 + (a[1]-b[1])**2 + (a[2]-b[2])**2)

def analyze(cif_path):
    ci, raw = parse_cif_atoms(cif_path)
    atoms = [r for r in (rec(ci, t) for t in raw) if r]
    heavy = [a for a in atoms if a["elem"] != 'H' and a["elem"] != 'D']
    zn = [a for a in atoms if a["comp"] == 'ZN']
    zn_xyz = zn[0]["xyz"] if zn else None
    prot = [a for a in heavy if a["group"] == 'ATOM']
    chains = sorted(set(a["chain"] for a in prot))

    # --- Zn coordination ---
    zn_coord = []
    if zn_xyz:
        for a in prot:
            d = dist(a["xyz"], zn_xyz)
            if d <= 4.0:
                zn_coord.append({"chain": a["chain"], "resi": a["resi"], "comp": a["comp"],
                                 "atom": a["atom"], "elem": a["elem"], "dist": round(d, 2)})
        zn_coord.sort(key=lambda r: r["dist"])

    # --- interface A<->B heavy-atom contacts <=4.0 (grid) ---
    A = [a for a in prot if a["chain"] == chains[0]] if chains else []
    B = [a for a in prot if a["chain"] == chains[1]] if len(chains) > 1 else []
    cell = 4.0
    grid = {}
    for a in B:
        key = (int(math.floor(a["xyz"][0]/cell)), int(math.floor(a["xyz"][1]/cell)), int(math.floor(a["xyz"][2]/cell)))
        grid.setdefault(key, []).append(a)
    contacts = []
    resA = set(); resB = set()
    for a in A:
        cx, cy, cz = (int(math.floor(a["xyz"][0]/cell)), int(math.floor(a["xyz"][1]/cell)), int(math.floor(a["xyz"][2]/cell)))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for b in grid.get((cx+dx, cy+dy, cz+dz), ()):
                        d = dist(a["xyz"], b["xyz"])
                        if d <= 4.0:
                            contacts.append((a, b, d))
                            resA.add(int(a["resi"])); resB.add(int(b["resi"]))
    # closest contact per A-res
    tight = sorted(contacts, key=lambda c: c[2])[:12]

    # --- per-residue pLDDT helper ---
    def res_atoms(chain, resi):
        return [a for a in atoms if a["chain"] == chain and a["resi"] == str(resi)]
    def res_plddt(chain, resi):
        ra = [a["plddt"] for a in res_atoms(chain, resi) if a["plddt"] is not None]
        return round(sum(ra)/len(ra), 1) if ra else None
    def key_atom_to_zn(chain, resi, prefer=('SG', 'CB', 'CA')):
        if not zn_xyz: return None, None
        ra = res_atoms(chain, resi)
        for an in prefer:
            for a in ra:
                if a["atom"] == an:
                    return an, round(dist(a["xyz"], zn_xyz), 2)
        if ra:
            best = min(ra, key=lambda a: dist(a["xyz"], zn_xyz))
            return best["atom"], round(dist(best["xyz"], zn_xyz), 2)
        return None, None

    nes = chains[0]
    site = {}
    for resi in (17, 24, 25, 26, 27, 28):
        ra = res_atoms(nes, resi)
        comp = ra[0]["comp"] if ra else None
        ka, kd = key_atom_to_zn(nes, resi)
        site[resi] = {"comp": comp, "plddt": res_plddt(nes, resi), "key_atom": ka, "dist_to_Zn": kd}

    # all Cys SG in nesprin chain -> Zn
    cys_sg = []
    for a in prot:
        if a["chain"] == nes and a["comp"] == 'CYS' and a["atom"] == 'SG' and zn_xyz:
            cys_sg.append({"resi": a["resi"], "dist": round(dist(a["xyz"], zn_xyz), 2)})
    cys_sg.sort(key=lambda r: r["dist"])

    return {
        "cif": os.path.basename(cif_path),
        "chains": chains,
        "n_prot_heavy": len(prot),
        "has_Zn": bool(zn_xyz),
        "zn_coordinating_atoms_<=4.0A": zn_coord,
        "zn_coord_chains": sorted(set(r["chain"] for r in zn_coord)),
        "interface_AB_atom_contacts_<=4.0A": len(contacts),
        "interface_res_nesprin(A)": sorted(resA),
        "interface_res_AKAP6(B,model#)": sorted(resB),
        "interface_res_AKAP6(B,native=+584)": sorted(r+584 for r in resB),
        "tightest_AB_contacts": [
            {"A": f'{a["comp"]}{a["resi"]}:{a["atom"]}', "B": f'{b["comp"]}{b["resi"]}:{b["atom"]}',
             "B_native": int(b["resi"])+584, "d": round(d, 2)} for (a, b, d) in tight],
        "nesprin_site_17_28": site,
        "nesprin_CysSG_to_Zn": cys_sg,
        "_atoms": atoms if False else None,
    }, atoms, chains, zn_xyz

def kabsch_rmsd_transfer(wt_atoms, wt_chains, mut_atoms, mut_chains, zn_wt, zn_mut):
    if not HAVE_NP:
        return {"note": "numpy unavailable; skipped superposition"}
    def ca_map(atoms, chain):
        m = {}
        for a in atoms:
            if a["chain"] == chain and a["atom"] == 'CA':
                m[a["resi"]] = a["xyz"]
        return m
    # superpose on AKAP6 = chain B (index 1)
    wtB = ca_map(wt_atoms, wt_chains[1]); mutB = ca_map(mut_atoms, mut_chains[1])
    common = sorted(set(wtB) & set(mutB), key=lambda r: int(r))
    if len(common) < 10:
        return {"note": "too few common AKAP6 CA", "n": len(common)}
    P = np.array([mutB[r] for r in common])   # mobile (mutant)
    Q = np.array([wtB[r] for r in common])    # ref (WT)
    Pc = P.mean(0); Qc = Q.mean(0)
    Pp = P - Pc; Qp = Q - Qc
    H = Pp.T @ Qp
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1, 1, d])
    R = Vt.T @ D @ U.T
    def rmsd_on(mob_map, ref_map):
        com = sorted(set(mob_map) & set(ref_map), key=lambda r: int(r))
        if not com: return None, 0
        Pm = np.array([mob_map[r] for r in com]); Qm = np.array([ref_map[r] for r in com])
        Pm2 = (R @ (Pm - Pc).T).T + Qc
        return float(np.sqrt(((Pm2 - Qm)**2).sum(1).mean())), len(com)
    akap_rmsd, nA = rmsd_on(mutB, wtB)
    nesWT = ca_map(wt_atoms, wt_chains[0]); nesMUT = ca_map(mut_atoms, mut_chains[0])
    nes_rmsd, nN = rmsd_on(nesMUT, nesWT)
    zn_shift = None
    if zn_wt and zn_mut:
        zm = (R @ (np.array(zn_mut) - Pc)) + Qc
        zn_shift = float(np.sqrt(((zm - np.array(zn_wt))**2).sum()))
    return {"superposed_on": "AKAP6 chain B CA", "n_akap6_CA": nA,
            "AKAP6_CA_rmsd_after_fit": round(akap_rmsd, 2) if akap_rmsd else None,
            "nesprin_CA_rmsd_(AKAP6-framed)": round(nes_rmsd, 2) if nes_rmsd else None,
            "n_nesprin_CA": nN,
            "Zn_displacement_A": round(zn_shift, 2) if zn_shift else None}

def main():
    mdir, wdir, outp = sys.argv[1], sys.argv[2], sys.argv[3]
    msum = load_summaries(mdir); wsum = load_summaries(wdir)
    best_mut = msum[0]
    mcif = find_cif(mdir, best_mut["idx"])
    wcif = find_cif(wdir, wsum[0]["idx"]) if wsum else os.path.join(wdir, "model_0.cif")

    def summ_row(e):
        s = e["s"]
        cp_iptm = s.get("chain_pair_iptm"); cp_pae = s.get("chain_pair_pae_min")
        return {"model": e["idx"], "ranking_score": s.get("ranking_score"),
                "iptm": s.get("iptm"), "ptm": s.get("ptm"),
                "fraction_disordered": s.get("fraction_disordered"), "has_clash": s.get("has_clash"),
                "iptm_nes_AKAP6": cp_iptm[0][1] if cp_iptm else None,
                "iptm_nes_Zn": cp_iptm[0][2] if cp_iptm else None,
                "iptm_AKAP6_Zn": cp_iptm[1][2] if cp_iptm else None,
                "paemin_nes_AKAP6": cp_pae[0][1] if cp_pae else None,
                "paemin_nes_Zn": cp_pae[0][2] if cp_pae else None,
                "paemin_AKAP6_Zn": cp_pae[1][2] if cp_pae else None}

    mut_res, mut_atoms, mut_chains, zn_mut = analyze(mcif)
    wt_res, wt_atoms, wt_chains, zn_wt = analyze(wcif)
    sup = kabsch_rmsd_transfer(wt_atoms, wt_chains, mut_atoms, mut_chains, zn_wt, zn_mut)

    report = {
        "mutant_summaries_all5": [summ_row(e) for e in msum],
        "wt_summary": [summ_row(e) for e in wsum],
        "best_mutant_model": best_mut["idx"],
        "MUTANT": mut_res,
        "WT": wt_res,
        "superposition_WTvsMUT": sup,
        "numpy": HAVE_NP,
    }
    with open(outp, "w") as f:
        json.dump(report, f, indent=1, default=str)

    # ---- readable print ----
    def pr(*a): print(*a)
    pr("="*78)
    pr("AF3 WT vs nesprin-1a2 C25A/C27A  |  nesprin(A) + AKAP6 585-1180(B) + Zn(C)")
    pr("="*78)
    pr("\n[1] Ranking / interface confidence (best model each):")
    hm = report["mutant_summaries_all5"][0]; hw = report["wt_summary"][0] if report["wt_summary"] else {}
    for tag, h in (("MUT", hm), ("WT ", hw)):
        if not h: continue
        pr(f"  {tag} m{h.get('model')}: rank={h.get('ranking_score')} iptm={h.get('iptm')} ptm={h.get('ptm')} "
           f"disord={h.get('fraction_disordered')} | iptm(nes-AKAP6)={h.get('iptm_nes_AKAP6')} "
           f"paemin(nes-AKAP6)={h.get('paemin_nes_AKAP6')}  paemin(nes-Zn)={h.get('paemin_nes_Zn')} "
           f"paemin(AKAP6-Zn)={h.get('paemin_AKAP6_Zn')}")
    pr("\n[2] Zn coordination shell (<=4.0 A), protein atoms:")
    for tag, r in (("WT ", wt_res), ("MUT", mut_res)):
        pr(f"  {tag}: coordinated by chains {r['zn_coord_chains']}")
        for c in r["zn_coordinating_atoms_<=4.0A"][:10]:
            nat = f"(AKAP6 {int(c['resi'])+584})" if c["chain"] == r["chains"][1] else "(nesprin)"
            pr(f"      {c['comp']}{c['resi']}:{c['atom']} {nat:16s} {c['dist']} A  chain {c['chain']}")
        if not r["zn_coordinating_atoms_<=4.0A"]:
            pr("      <none within 4.0 A>")
    pr("\n[3] nesprin site residues 17/24-28 (identity, pLDDT, atom->Zn dist):")
    for tag, r in (("WT ", wt_res), ("MUT", mut_res)):
        pr(f"  {tag}:")
        for k in (17, 24, 25, 26, 27, 28):
            s = r["nesprin_site_17_28"][k]
            pr(f"      res{k:>3} {str(s['comp']):4s} pLDDT={s['plddt']} {s['key_atom']}->Zn {s['dist_to_Zn']} A")
    pr("\n    nesprin Cys-SG -> Zn (all cysteines):")
    for tag, r in (("WT ", wt_res), ("MUT", mut_res)):
        pr(f"      {tag}: " + ", ".join(f"C{c['resi']}:{c['dist']}A" for c in r["nesprin_CysSG_to_Zn"][:8]))
    pr("\n[4] nesprin(A)-AKAP6(B) interface (<=4.0 A heavy-atom):")
    for tag, r in (("WT ", wt_res), ("MUT", mut_res)):
        pr(f"  {tag}: {r['interface_AB_atom_contacts_<=4.0A']} atom-contacts | "
           f"{len(r['interface_res_nesprin(A)'])} nesprin res, {len(r['interface_res_AKAP6(B,model#)'])} AKAP6 res")
        pr(f"       nesprin res: {r['interface_res_nesprin(A)']}")
        pr(f"       AKAP6 native: {r['interface_res_AKAP6(B,native=+584)']}")
    pr("\n[5] WT vs MUT superposition (fit on AKAP6):")
    for k, v in sup.items():
        pr(f"      {k}: {v}")
    pr("\nJSON ->", outp)

if __name__ == "__main__":
    main()
