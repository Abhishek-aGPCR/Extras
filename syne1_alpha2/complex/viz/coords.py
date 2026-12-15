import sys, json, math
cif = sys.argv[1]
atoms = []
for ln in open(cif):
    f = ln.split()
    if len(f) < 18 or f[0] not in ('ATOM', 'HETATM'): continue
    atoms.append(dict(ch=f[16], resi=int(f[15]) if f[15].lstrip('-').isdigit() else None,
                      atom=f[3], comp=f[5], x=float(f[10]), y=float(f[11]), z=float(f[12]),
                      plddt=float(f[14])))
def ca(ch, lo, hi):
    return [(a['x'],a['y'],a['z']) for a in atoms if a['ch']==ch and a['atom']=='CA' and a['resi'] and lo<=a['resi']<=hi]
def cen(pts):
    n=len(pts); return [sum(p[i] for p in pts)/n for i in range(3)] if n else None
d=lambda a,b: math.dist(a,b)
zn=[a for a in atoms if a['ch']=='C'][0]; znxyz=[zn['x'],zn['y'],zn['z']]
# Contact 1 = nesprin 277-449 <-> AKAP6 UniProt 1075-1143 (cif B:491-559)
c1_nes=ca('A',277,449); c1_ak=ca('B',491,559)
c1=cen(c1_nes+c1_ak)
# Contact 2 = zinc clasp (anchor at Zn)
c2=znxyz
# clasp ligands
lig={}
for a in atoms:
    if a['ch']=='A' and a['resi'] in (25,27) and a['atom']=='SG': lig[f'nesprin Cys{a["resi"]}']=([a['x'],a['y'],a['z']], d(znxyz,(a['x'],a['y'],a['z'])))
    if a['ch']=='B' and a['resi']==238 and a['atom']=='NE2': lig['AKAP6 His822']=([a['x'],a['y'],a['z']], d(znxyz,(a['x'],a['y'],a['z'])))
    if a['ch']=='B' and a['resi']==295 and a['atom']=='ND1': lig['AKAP6 His879']=([a['x'],a['y'],a['z']], d(znxyz,(a['x'],a['y'],a['z'])))
out=dict(zn=znxyz, contact1_centroid=c1, contact2_centroid=c2,
         contact_separation_A=round(d(c1,c2),1),
         ligands={k:dict(xyz=[round(c,2) for c in v[0]], zn_dist_A=round(v[1],2)) for k,v in lig.items()},
         n_atoms=len(atoms))
print(json.dumps(out, indent=2))
