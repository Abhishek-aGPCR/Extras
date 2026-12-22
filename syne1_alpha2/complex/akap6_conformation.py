#!/usr/bin/env python3
"""Is the AKAP6 conformational difference mutation-caused or run-to-run noise?
Compare AKAP6 (chain B) across WT model_0 + 5 mutant models.
Usage: python3 -I akap6_conformation.py <wt_cif> <mut_dir>"""
import sys, os, glob, re, math
import numpy as np

def parse(path):
    lines = open(path).read().splitlines()
    n=len(lines); i=0
    while i<n:
        if lines[i].strip()=='loop_':
            j=i+1; hdr=[]
            while j<n and lines[j].strip().startswith('_'): hdr.append(lines[j].strip()); j+=1
            if hdr and hdr[0].startswith('_atom_site.'):
                ci={h.split('.',1)[1]:k for k,h in enumerate(hdr)}
                rows=[]; k=j
                while k<n:
                    s=lines[k].strip()
                    if s in('','#') or s.startswith(('loop_','_')): break
                    t=s.split()
                    if len(t)==len(hdr): rows.append(t)
                    k+=1
                return ci,rows
            i=j; continue
        i+=1
    raise RuntimeError("no atom_site")

def ca(path, chain='B'):
    ci,rows=parse(path); g=lambda t,c: t[ci[c]]
    d={}; p={}
    for t in rows:
        if g(t,'group_PDB')!='ATOM': continue
        if (g(t,'auth_asym_id') if 'auth_asym_id' in ci else g(t,'label_asym_id'))!=chain: continue
        if g(t,'label_atom_id')!='CA': continue
        ri=int(g(t,'auth_seq_id'))
        d[ri]=np.array([float(g(t,'Cartn_x')),float(g(t,'Cartn_y')),float(g(t,'Cartn_z'))])
        try: p[ri]=float(g(t,'B_iso_or_equiv'))
        except: pass
    return d,p

def kabsch_rmsd(P,Q):
    Pc=P.mean(0); Qc=Q.mean(0); Pp=P-Pc; Qp=Q-Qc
    H=Pp.T@Qp; U,S,Vt=np.linalg.svd(H)
    d=np.sign(np.linalg.det(Vt.T@U.T)); D=np.diag([1,1,d]); R=Vt.T@D@U.T
    P2=(R@Pp.T).T
    return float(np.sqrt(((P2-Qp)**2).sum(1).mean()))

def rmsd_on(dA,dB,resset):
    com=sorted(r for r in resset if r in dA and r in dB)
    if len(com)<5: return None,0
    return kabsch_rmsd(np.array([dA[r] for r in com]), np.array([dB[r] for r in com])), len(com)

def rg(d,resset):
    X=np.array([d[r] for r in sorted(resset) if r in d]); c=X.mean(0)
    return float(np.sqrt(((X-c)**2).sum(1).mean()))

wt_cif, mdir = sys.argv[1], sys.argv[2]
structs={}
wd,wp=ca(wt_cif); structs['WT']=(wd,wp)
for p in sorted(glob.glob(os.path.join(mdir,"*_model_*.cif"))):
    idx=re.search(r'model_(\d+)\.cif',p).group(1)
    structs[f'MUT{idx}']=ca(p)
names=list(structs); allres=set.intersection(*[set(structs[n][0]) for n in names])
allres=set(allres)
# windows (model numbering = native-584): SR1/His face ~178-300 (His822=238,His879=295); SR2/Pare ~452-566
W={'SR1_His(178-300)':set(range(178,301)), 'SR2_Pare(452-566)':set(range(452,567)),
   'Cterm(567-603)':set(range(567,604)), 'ALL':allres}

print(f"AKAP6 chain B: {len(allres)} common CA across {len(names)} structures\n")
print("[A] Global AKAP6 CA RMSD matrix (Kabsch, all CA):")
print("        "+" ".join(f"{n:>7}" for n in names))
M=np.zeros((len(names),len(names)))
for a,na in enumerate(names):
    row=[]
    for b,nb in enumerate(names):
        r,_=rmsd_on(structs[na][0],structs[nb][0],allres); M[a,b]=r; row.append(f"{r:7.1f}")
    print(f"  {na:>5} "+" ".join(row))

mut=[n for n in names if n.startswith('MUT')]
mi=[names.index(n) for n in mut]
mm=[M[a,b] for a in mi for b in mi if a<b]
wm=[M[names.index('WT'),b] for b in mi]
print(f"\n  within-MUT pairwise RMSD: mean {np.mean(mm):.1f}  range {min(mm):.1f}-{max(mm):.1f} A")
print(f"  WT-vs-each-MUT RMSD:      mean {np.mean(wm):.1f}  range {min(wm):.1f}-{max(wm):.1f} A")

print("\n[B] Radius of gyration of AKAP6 (global shape):")
for n in names: print(f"   {n:>5}: Rg = {rg(structs[n][0],allres):6.1f} A")

print("\n[C] Per-repeat RMSD (superpose on each repeat separately) — WT vs each MUT:")
for wn,wset in W.items():
    vals=[rmsd_on(structs['WT'][0],structs[m][0],wset)[0] for m in mut]
    vals=[v for v in vals if v is not None]
    # within-mut spread on same window
    wv=[rmsd_on(structs[mut[a]][0],structs[mut[b]][0],wset)[0] for a in range(len(mut)) for b in range(len(mut)) if a<b]
    print(f"   {wn:20s}: WT-vs-MUT mean {np.mean(vals):5.1f} ({min(vals):.1f}-{max(vals):.1f}) | within-MUT mean {np.mean(wv):5.1f}")

print("\n[D] AKAP6 confidence (per model): mean pLDDT, %CA<70, %CA<50")
for n in names:
    d,p=structs[n]; vals=np.array([p[r] for r in allres if r in p])
    print(f"   {n:>5}: mean {vals.mean():5.1f}  <70:{100*np.mean(vals<70):4.0f}%  <50:{100*np.mean(vals<50):4.0f}%")
# His-face confidence specifically
print("\n[E] His-face region (model 178-300) mean pLDDT per model:")
for n in names:
    d,p=structs[n]; vals=np.array([p[r] for r in W['SR1_His(178-300)'] if r in p])
    print(f"   {n:>5}: {vals.mean():5.1f}")
