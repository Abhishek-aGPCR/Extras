import sys,numpy as np
def ca(p):
    out={}
    for ln in open(p):
        if not ln.startswith('ATOM'): continue
        t=ln.split()
        if t[3]!='CA' or t[6]!='B': continue   # AKAP6 chain B CA
        try: out[int(t[8])]=np.array([float(t[10]),float(t[11]),float(t[12])])
        except: pass
    return out
def kabsch_rmsd(P,Q):
    Pc=P-P.mean(0); Qc=Q-Q.mean(0)
    V,S,Wt=np.linalg.svd(Pc.T@Qc)
    d=np.sign(np.linalg.det(V@Wt)); D=np.diag([1,1,d])
    U=V@D@Wt
    return np.sqrt(((Pc@U-Qc)**2).sum(1).mean())
WT=ca(sys.argv[1]); CYS=ca(sys.argv[2]); HIS=ca(sys.argv[3])
def rmsd_on(a,b,resset):
    common=sorted(r for r in resset if r in a and r in b)
    P=np.array([a[r] for r in common]); Q=np.array([b[r] for r in common])
    return kabsch_rmsd(P,Q),len(common)
regions={
 "SR1 His-face (178-300)":set(range(178,301)),
 "  His-face loop (235-300)":set(range(235,301)),  # the mutated His822/879 subregion
 "SR2 Pare (452-566)":set(range(452,567)),
 "SR1+SR2 (both repeats)":set(range(178,301))|set(range(452,567)),
}
print("AKAP6 chain-B CA fold RMSD after superposing EACH repeat (model_0 of each run):")
print(f"{'region':28s} | WT vs Cys-mut | WT vs His-mut | (His mut mutates SR1)")
for nm,rs in regions.items():
    r1,n1=rmsd_on(WT,CYS,rs); r2,n2=rmsd_on(WT,HIS,rs)
    print(f"{nm:28s} |   {r1:4.2f} Å ({n1})  |   {r2:4.2f} Å ({n2})")
