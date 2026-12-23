#!/usr/bin/env python3
"""WT(5) vs C25A/C27A(5) ensemble: clasp reproducibility, His-face ordering,
AKAP6 conformation (within- vs between-group). Reads UNTRUSTED cif by abs path.
Usage: python3 -I akap6_ensemble.py <wt_dir> <mut_dir> <out_json>"""
import sys, os, glob, re, json, math
import numpy as np

def parse(path):
    lines=open(path).read().splitlines(); n=len(lines); i=0
    while i<n:
        if lines[i].strip()=='loop_':
            j=i+1; hdr=[]
            while j<n and lines[j].strip().startswith('_'): hdr.append(lines[j].strip()); j+=1
            if hdr and hdr[0].startswith('_atom_site.'):
                ci={h.split('.',1)[1]:k for k,h in enumerate(hdr)}; rows=[]; k=j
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

def load(path):
    ci,rows=parse(path); g=lambda t,c: t[ci[c]]
    heavy=[]; caB={}; pB={}; caA={}; pA={}; zn=None
    for t in rows:
        el=(g(t,'type_symbol') or '').upper()
        comp=g(t,'label_comp_id'); atom=g(t,'label_atom_id')
        ch=g(t,'auth_asym_id') if 'auth_asym_id' in ci else g(t,'label_asym_id')
        x,y,z=float(g(t,'Cartn_x')),float(g(t,'Cartn_y')),float(g(t,'Cartn_z'))
        try: b=float(g(t,'B_iso_or_equiv'))
        except: b=None
        v=np.array([x,y,z])
        if comp=='ZN': zn=v; continue
        if el=='H': continue
        rec=(ch,int(g(t,'auth_seq_id')),comp,atom,v)
        heavy.append(rec)
        if atom=='CA':
            if ch=='A': caA[int(g(t,'auth_seq_id'))]=v; pA[int(g(t,'auth_seq_id'))]=b
            elif ch=='B': caB[int(g(t,'auth_seq_id'))]=v; pB[int(g(t,'auth_seq_id'))]=b
    return dict(heavy=heavy, caB=caB, pB=pB, caA=caA, pA=pA, zn=zn)

def kabsch_rmsd(P,Q):
    Pc=P.mean(0);Qc=Q.mean(0);Pp=P-Pc;Qp=Q-Qc;H=Pp.T@Qp
    U,S,Vt=np.linalg.svd(H);d=np.sign(np.linalg.det(Vt.T@U.T));R=Vt.T@np.diag([1,1,d])@U.T
    return float(np.sqrt(((((R@Pp.T).T)-Qp)**2).sum(1).mean()))
def rmsd_on(a,b,rs):
    com=sorted(r for r in rs if r in a and r in b)
    if len(com)<5: return None
    return kabsch_rmsd(np.array([a[r] for r in com]),np.array([b[r] for r in com]))
def rg(d,rs):
    X=np.array([d[r] for r in sorted(rs) if r in d]);c=X.mean(0)
    return float(np.sqrt(((X-c)**2).sum(1).mean()))

def summ(path):
    s=json.load(open(path)); cp=s.get("chain_pair_pae_min")
    return dict(rank=s.get("ranking_score"),iptm=s.get("iptm"),
               pae_nesAK=cp[0][1],pae_nesZn=cp[0][2],pae_AKZn=cp[1][2])

def zn_clasp(m):
    if m['zn'] is None: return dict(bridged=False,ligs=[])
    best={}
    for ch,ri,comp,atom,v in m['heavy']:
        d=float(np.linalg.norm(v-m['zn']))
        if d<=2.8:
            k=(ch,ri);
            if k not in best or d<best[k][0]: best[k]=(d,comp,atom)
    ligs=[dict(chain=ch,resi=ri,comp=c,atom=a,d=round(dd,2)) for (ch,ri),(dd,c,a) in best.items()]
    ligs.sort(key=lambda x:x['d'])
    chains=set(l['chain'] for l in ligs)
    nesCys=any(l['chain']=='A' and l['comp']=='CYS' for l in ligs)
    akHis=any(l['chain']=='B' and l['comp']=='HIS' for l in ligs)
    return dict(bridged=(nesCys and akHis), chains=sorted(chains), nesCys=nesCys, akHis=akHis, ligs=ligs)

def nterm_iface(m, win=range(5,54)):
    # count nesprin N-term (res 5-53) residues with any heavy atom <=4.0 of any AKAP6 heavy atom
    B=[v for ch,ri,c,a,v in m['heavy'] if ch=='B']; cell=4.0; grid={}
    for v in B:
        key=(int(v[0]//cell),int(v[1]//cell),int(v[2]//cell)); grid.setdefault(key,[]).append(v)
    hit=set()
    for ch,ri,c,a,v in m['heavy']:
        if ch!='A' or ri not in win: continue
        cx,cy,cz=int(v[0]//cell),int(v[1]//cell),int(v[2]//cell)
        for dx in(-1,0,1):
            for dy in(-1,0,1):
                for dz in(-1,0,1):
                    for w in grid.get((cx+dx,cy+dy,cz+dz),()):
                        if np.linalg.norm(v-w)<=4.0: hit.add(ri); break
    return len(hit)

def mean_plddt(p,rs):
    v=[p[r] for r in rs if r in p and p[r] is not None]; return round(float(np.mean(v)),1) if v else None

wtdir,mutdir,outp=sys.argv[1],sys.argv[2],sys.argv[3]
def models(d):
    out={}
    for p in glob.glob(os.path.join(d,"*model_*.cif")):
        m=re.search(r'model_(\d+)\.cif',p)
        if m: out[int(m.group(1))]=p
    return out
def sums(d):
    out={}
    for p in glob.glob(os.path.join(d,"*summary_confidences*.json")):
        m=re.search(r'summary_confidences_(\d+)',p) or re.search(r'model_(\d+)_summary',p)
        if m: out[int(m.group(1))]=p
    return out
WTm,MUm=models(wtdir),models(mutdir); WTs,MUs=sums(wtdir),sums(mutdir)
WT={i:load(p) for i,p in sorted(WTm.items())}; MU={i:load(p) for i,p in sorted(MUm.items())}
WTS={i:summ(p) for i,p in WTs.items()}; MUS={i:summ(p) for i,p in MUs.items()}

SR1=set(range(178,301)); SR2=set(range(452,567)); NTERM=set(range(5,54))
allB=set.intersection(*[set(WT[i]['caB']) for i in WT]+[set(MU[i]['caB']) for i in MU])

print("="*74)
print("WT (5) vs C25A/C27A (5) ENSEMBLE  — single-seed jobs, 5 samples each")
print("="*74)

print("\n[A] Zinc clasp reproducibility (coordinate level, <=2.8 A):")
print("     model | bridged? | chains | ligands (closest per residue)")
rep={'WT':[], 'MUT':[]}
for tag,ENS in (('WT',WT),('MUT',MU)):
    for i in sorted(ENS):
        c=zn_clasp(ENS[i]); rep[tag].append(c)
        lg=",".join(f"{l['comp']}{l['resi']}{l['chain']}:{l['d']}" for l in c['ligs'][:5])
        print(f"   {tag} m{i} | {'YES' if c['bridged'] else 'no ':3s}     | {c.get('chains')} | {lg}")
print(f"   -> WT bridged: {sum(x['bridged'] for x in rep['WT'])}/5   MUT bridged: {sum(x['bridged'] for x in rep['MUT'])}/5")

print("\n[B] Zn<->AKAP6 PAE_min (per model):")
wtp=[WTS[i]['pae_AKZn'] for i in sorted(WTS)]; mup=[MUS[i]['pae_AKZn'] for i in sorted(MUS)]
print(f"   WT : {wtp}  mean {np.mean(wtp):.1f}")
print(f"   MUT: {mup}  mean {np.mean(mup):.1f}")

print("\n[C] His-face loop pLDDT (model 178-300) and nesprin N-term pLDDT (5-43):")
wH=[mean_plddt(WT[i]['pB'],SR1) for i in sorted(WT)]; mH=[mean_plddt(MU[i]['pB'],SR1) for i in sorted(MU)]
wN=[mean_plddt(WT[i]['pA'],NTERM) for i in sorted(WT)]; mN=[mean_plddt(MU[i]['pA'],NTERM) for i in sorted(MU)]
print(f"   His-face  WT: {wH}  mean {np.mean(wH):.1f}")
print(f"   His-face  MUT:{mH}  mean {np.mean(mH):.1f}   (sep: min WT {min(wH)} vs max MUT {max(mH)})")
print(f"   N-term    WT: {wN}  mean {np.mean(wN):.1f}")
print(f"   N-term    MUT:{mN}  mean {np.mean(mN):.1f}   (sep: min WT {min(wN)} vs max MUT {max(mN)})")

print("\n[D] AKAP6 global CA RMSD — within vs between group:")
allm=[('WT',i) for i in sorted(WT)]+[('MUT',i) for i in sorted(MU)]
def getcaB(tag,i): return (WT if tag=='WT' else MU)[i]['caB']
wW=[rmsd_on(getcaB('WT',a),getcaB('WT',b),allB) for a in sorted(WT) for b in sorted(WT) if a<b]
mM=[rmsd_on(getcaB('MUT',a),getcaB('MUT',b),allB) for a in sorted(MU) for b in sorted(MU) if a<b]
bW=[rmsd_on(getcaB('WT',a),getcaB('MUT',b),allB) for a in sorted(WT) for b in sorted(MU)]
print(f"   within-WT : mean {np.mean(wW):.1f} ({min(wW):.1f}-{max(wW):.1f})")
print(f"   within-MUT: mean {np.mean(mM):.1f} ({min(mM):.1f}-{max(mM):.1f})")
print(f"   between   : mean {np.mean(bW):.1f} ({min(bW):.1f}-{max(bW):.1f})")

print("\n[E] Per-repeat CA RMSD (superpose each repeat) — within vs between:")
for nm,rs in (('SR1_His(178-300)',SR1),('SR2_Pare(452-566)',SR2)):
    wW=[rmsd_on(getcaB('WT',a),getcaB('WT',b),rs) for a in sorted(WT) for b in sorted(WT) if a<b]
    mM=[rmsd_on(getcaB('MUT',a),getcaB('MUT',b),rs) for a in sorted(MU) for b in sorted(MU) if a<b]
    bW=[rmsd_on(getcaB('WT',a),getcaB('MUT',b),rs) for a in sorted(WT) for b in sorted(MU)]
    print(f"   {nm:18s}: within-WT {np.mean(wW):.1f}  within-MUT {np.mean(mM):.1f}  between {np.mean(bW):.1f}")

print("\n[F] AKAP6 radius of gyration:")
wR=[round(rg(WT[i]['caB'],allB),1) for i in sorted(WT)]; mR=[round(rg(MU[i]['caB'],allB),1) for i in sorted(MU)]
print(f"   WT : {wR}  mean {np.mean(wR):.1f}")
print(f"   MUT: {mR}  mean {np.mean(mR):.1f}")

print("\n[G] nesprin N-term (res 5-53) residues contacting AKAP6 (<=4.0 A) = clasp contact:")
wI=[nterm_iface(WT[i]) for i in sorted(WT)]; mI=[nterm_iface(MU[i]) for i in sorted(MU)]
print(f"   WT : {wI}  mean {np.mean(wI):.1f}")
print(f"   MUT: {mI}  mean {np.mean(mI):.1f}")

out=dict(
  clasp_bridged=dict(WT=[x['bridged'] for x in rep['WT']],MUT=[x['bridged'] for x in rep['MUT']]),
  clasp_ligands=dict(WT=[x['ligs'] for x in rep['WT']],MUT=[x['ligs'] for x in rep['MUT']]),
  pae_AKZn=dict(WT=wtp,MUT=mup),
  his_face_plddt=dict(WT=wH,MUT=mH), nterm_plddt=dict(WT=wN,MUT=mN),
  akap6_global_rmsd=dict(within_WT=wW,within_MUT=mM,between=bW),
  rg=dict(WT=wR,MUT=mR), nterm_iface=dict(WT=wI,MUT=mI))
json.dump(out,open(outp,'w'),indent=1,default=float)
print("\nJSON ->",outp)
