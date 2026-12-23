import sys,glob,os,re,numpy as np
def ca_models(d):
    out={}
    for p in glob.glob(os.path.join(d,"*model_*.cif")):
        m=re.search(r'model_(\d+)\.cif',p)
        if not m: continue
        d2={}
        for ln in open(p):
            if not ln.startswith('ATOM'): continue
            t=ln.split()
            if t[3]!='CA' or t[6]!='B': continue
            try: d2[int(t[8])]=np.array([float(t[10]),float(t[11]),float(t[12])])
            except: pass
        out[int(m.group(1))]=d2
    return out
def rg(coords):
    X=np.array(coords); c=X.mean(0); return np.sqrt(((X-c)**2).sum(1).mean())
runs={"WT":sys.argv[1],"Cys-mut (C25A/C27A)":sys.argv[2],"His-mut (H822A/H879A)":sys.argv[3]}
reps={"SR1 His-face(178-300)":range(178,301),"SR2 Pare(452-566)":range(452,567)}
print("Per-repeat Cα radius of gyration (mean±sd over 5 models) — a folded spectrin repeat is compact (~15-19 Å):")
print(f"{'run':24s} | "+" | ".join(f"{k}" for k in reps))
for rn,d in runs.items():
    M=ca_models(d); row=[]
    for k,rr in reps.items():
        vals=[]
        for i in M:
            pts=[M[i][r] for r in rr if r in M[i]]
            if len(pts)>5: vals.append(rg(pts))
        row.append(f"{np.mean(vals):.1f}±{np.std(vals):.1f}")
    print(f"{rn:24s} |  {row[0]:14s} |  {row[1]:14s}")
