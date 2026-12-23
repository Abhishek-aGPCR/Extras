#!/usr/bin/env python3
"""Full-length AKAP6 (native 1-2319) + nesprin-1a2(1-450) + Zn exploratory run.
Does the clasp reconstitute? Does the nesprin footprint extend beyond 585-1187?
Reads UNTRUSTED AF3 cif by absolute path. Chain A=nesprin, B=AKAP6 (native numbering).
Usage: python3 -I fulllength_analyze.py <full_run_dir>"""
import sys,glob,os,re
import numpy as np
def parse(p):
    A=[];B=[];ZN=None
    for ln in open(p):
        if not ln.startswith(('ATOM','HETATM')): continue
        t=ln.split()
        elem=t[2];atom=t[3];comp=t[5];ch=t[6]
        try: resi=int(t[8])
        except: resi=-1
        try: b=float(t[14])
        except: b=0.0
        xyz=(float(t[10]),float(t[11]),float(t[12]))
        if comp=='ZN': ZN=np.array(xyz); continue
        rec=(resi,comp,atom,elem,b)+xyz
        (A if ch=='A' else B if ch=='B' else []).append(rec)
    return A,B,ZN
def mods(d):
    out={}
    for p in glob.glob(os.path.join(d,"*model_*.cif")):
        m=re.search(r'model_(\d+)\.cif',p)
        if m: out[int(m.group(1))]=p
    return out
M=mods(sys.argv[1])
print("[1] Zn coordination (<=2.8 A) + clasp test (nesCys25/27:SG + akHis822/879:NE2/ND1)")
for i in sorted(M):
    A,B,ZN=parse(M[i])
    if ZN is None: print(f"  m{i}: Zn free"); continue
    sh=[]
    for ch,lst in (('A',A),('B',B)):
        for (resi,comp,atom,elem,b,x,y,z) in lst:
            d=np.sqrt(((np.array([x,y,z])-ZN)**2).sum())
            if d<=2.8: sh.append((round(float(d),2),ch,comp,resi,atom))
    sh.sort()
    nesCys=[s for s in sh if s[1]=='A' and s[3] in (25,27) and s[4]=='SG']
    akHis=[s for s in sh if s[1]=='B' and s[3] in (822,879) and s[4] in ('NE2','ND1')]
    tag=" ".join(f"{s[2]}{s[3]}{s[1]}:{s[4]}({s[0]})" for s in sh[:5]) or "empty"
    print(f"  m{i}: bridged={bool(nesCys) and bool(akHis)} | {tag}")
print("\n[2] nesprin->AKAP6 interface footprint (<=4.0 A); buckets by AKAP6 region")
def buck(r): return "585-1187" if 585<=r<=1187 else ("<585" if r<585 else ">1187")
from collections import Counter
cc=Counter()
for i in sorted(M):
    A,B,ZN=parse(M[i])
    Ax=np.array([a[5:] for a in A]); Bx=np.array([b[5:] for b in B]); Br=np.array([b[0] for b in B])
    ak=set()
    for k in range(len(Ax)):
        d=np.sqrt(((Bx-Ax[k])**2).sum(1))
        for r in Br[d<=4.0]: ak.add(int(r))
    for r in ak: cc[r]+=1
    b={"585-1187":0,"<585":0,">1187":0}
    for r in ak: b[buck(r)]+=1
    print(f"  m{i}: total={len(ak)} | 585-1187={b['585-1187']} <585={b['<585']} >1187={b['>1187']}")
cons=sorted(r for r,n in cc.items() if n>=3)
print(f"  consensus(>=3/5): {len(cons)} res, {sum(1 for r in cons if 585<=r<=1187)} in 585-1187; span {min(cons)}-{max(cons)}")
print("\n[3] AKAP6 per-region mean CA pLDDT (over 5 models)")
regs={"SR1 His(762-848)":(762,848),"SR2 Pare(1036-1150)":(1036,1150),"frag(585-1187)":(585,1187),
      "N-term(<585)":(1,584),"C-term(>1187)":(1188,2319)}
acc={k:[] for k in regs}
for i in sorted(M):
    _,B,_=parse(M[i]); ca={r:b for (r,comp,atom,elem,b,x,y,z) in B if atom=='CA'}
    for k,(lo,hi) in regs.items():
        v=[ca[r] for r in ca if lo<=r<=hi]; acc[k].append(np.mean(v) if v else np.nan)
for k in regs: print(f"  {k:22s}: {np.nanmean(acc[k]):.1f}")
