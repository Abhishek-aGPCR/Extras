import sys,glob,os,re
import numpy as np
# interface decomposition: nesprin N-term (Contact 2) vs nesprin body (Contact 1) contacts to AKAP6
def load(p):
    A=[];B=[]
    for ln in open(p):
        if not ln.startswith(('ATOM','HETATM')): continue
        t=ln.split()
        # mmCIF _atom_site: group,id,type,atom,alt,comp,asym,entity,seq,...,x,y,z,occ,B...
        try:
            ch=t[6]; resi=int(t[8]); x,y,z=float(t[10]),float(t[11]),float(t[12])
        except: continue
        if ch=='A': A.append((resi,x,y,z))
        elif ch=='B': B.append((resi,x,y,z))
    return np.array([a[1:] for a in A]),np.array([a[0] for a in A]),np.array([b[1:] for b in B]),np.array([b[0] for b in B])
def contacts(p):
    Axyz,Ares,Bxyz,Bres=load(p)
    # nesprin residues within 4.0 A of any AKAP6 atom
    hits=set()
    for i in range(len(Axyz)):
        d=np.sqrt(((Bxyz-Axyz[i])**2).sum(1))
        if (d<=4.0).any(): hits.add(int(Ares[i]))
    nterm=sorted(r for r in hits if 5<=r<=53)   # Contact 2 region
    body =sorted(r for r in hits if r>53)        # Contact 1 (spectrin body)
    return nterm,body
def mods(d):
    out={}
    for p in glob.glob(os.path.join(d,"*model_*.cif")):
        m=re.search(r'model_(\d+)\.cif',p)
        if m: out[int(m.group(1))]=p
    return out
for tag,d in (("WT",sys.argv[1]),("H822A/H879A",sys.argv[2])):
    M=mods(d)
    print(f"\n{tag}:  nesprin residues contacting AKAP6 (<=4.0 A)")
    nt_all=[]; bd_all=[]
    for i in sorted(M):
        nt,bd=contacts(M[i])
        nt_all.append(len(nt)); bd_all.append(len(bd))
        print(f"  m{i}: N-term(5-53)={len(nt):2d}  body(54-450)={len(bd):2d}   body set:{bd}")
    print(f"  mean N-term(Contact2)={np.mean(nt_all):.1f}   mean body(Contact1)={np.mean(bd_all):.1f}")
