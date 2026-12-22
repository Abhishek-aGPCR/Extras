#!/usr/bin/env python3
"""Scan Zn coordination (<=2.8 A true shell) across all 5 mutant models + WT.
Usage: python3 -I zn_scan.py <mutant_dir> <wt_cif>"""
import sys, glob, os, math, re

def parse(path):
    lines = open(path).read().splitlines()
    n = len(lines); i = 0
    while i < n:
        if lines[i].strip() == 'loop_':
            j = i+1; hdr = []
            while j < n and lines[j].strip().startswith('_'):
                hdr.append(lines[j].strip()); j += 1
            if hdr and hdr[0].startswith('_atom_site.'):
                cols = [h.split('.',1)[1] for h in hdr]; ci = {c:k for k,c in enumerate(cols)}
                out = []
                k = j
                while k < n:
                    s = lines[k].strip()
                    if s in ('', '#') or s.startswith(('loop_','_')): break
                    t = s.split()
                    if len(t) == len(cols): out.append(t)
                    k += 1
                return ci, out
            i = j; continue
        i += 1
    raise RuntimeError("no atom_site")

def scan(path):
    ci, raw = parse(path)
    g = lambda t,name: t[ci[name]] if name in ci else None
    xyz = lambda t: (float(g(t,'Cartn_x')), float(g(t,'Cartn_y')), float(g(t,'Cartn_z')))
    zn = None
    for t in raw:
        if g(t,'label_comp_id') == 'ZN': zn = xyz(t); break
    rows = []
    if zn:
        for t in raw:
            if g(t,'group_PDB') != 'ATOM': continue
            el = (g(t,'type_symbol') or '').upper()
            if el == 'H': continue
            d = math.dist(xyz(t), zn)
            if d <= 2.8:
                rows.append((round(d,2), g(t,'auth_asym_id'), g(t,'label_comp_id'),
                             g(t,'auth_seq_id'), g(t,'label_atom_id')))
    rows.sort()
    return zn is not None, rows

mdir, wcif = sys.argv[1], sys.argv[2]
print("True Zn coordination shell (<=2.8 A, heavy atoms):\n")
print("WT model_0:")
ok, rows = scan(wcif)
for d,ch,comp,resi,atom in rows:
    nat = f" (AKAP6 {int(resi)+584})" if ch=='B' else " (nesprin)"
    print(f"   {d} A  {ch} {comp}{resi}:{atom}{nat}")
print()
for p in sorted(glob.glob(os.path.join(mdir, "*_model_*.cif"))):
    idx = re.search(r'model_(\d+)\.cif', p).group(1)
    ok, rows = scan(p)
    chains = sorted(set(r[1] for r in rows))
    print(f"MUT model_{idx}: coordinating chains={chains or 'none'}")
    for d,ch,comp,resi,atom in rows:
        nat = f" (AKAP6 {int(resi)+584})" if ch=='B' else " (nesprin)"
        print(f"   {d} A  {ch} {comp}{resi}:{atom}{nat}")
    if not rows: print("   <no protein heavy atom within 2.8 A of Zn>")
