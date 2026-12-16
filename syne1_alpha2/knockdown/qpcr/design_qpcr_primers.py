#!/usr/bin/env python3
"""Pan-species (human/mouse/rat) RT-qPCR primers for ZIP7/SLC39A7 — v2, 3'-anchor model.

SLC39A7 is GC-rich and synonymously divergent, so exact 3-species identity over a full primer is
sparse and clusters away from introns. Standard cross-species fix: require the primer's 3'-terminal
10 nt (what the polymerase extends from) to be EXACTLY conserved + unique in all three CDS, and
allow <=2 mismatches in the 5' half for mouse/rat (a 5' mismatch still anneals). The ordered primer
is the human sequence; per-species mismatches are reported so the user can make a base degenerate.

Amplicon spans an orthologous intron where possible (genomic-DNA-safe); else within-exon (needs -RT).

Run isolated: python3 -I design_qpcr_v2.py <cds_dir> <introns_refseq.json> > out.json
"""
import sys, json, glob, os, math
comp=str.maketrans("ACGT","TGCA"); rc=lambda s:s.translate(comp)[::-1]
gc=lambda s:100.0*(s.count("G")+s.count("C"))/len(s)
NN={"AA":(-7.9,-22.2),"TT":(-7.9,-22.2),"AT":(-7.2,-20.4),"TA":(-7.2,-21.3),"CA":(-8.5,-22.7),
 "TG":(-8.5,-22.7),"GT":(-8.4,-22.4),"AC":(-8.4,-22.4),"CT":(-7.8,-21.0),"AG":(-7.8,-21.0),
 "GA":(-8.2,-22.2),"TC":(-8.2,-22.2),"CG":(-10.6,-27.2),"GC":(-9.8,-24.4),"GG":(-8.0,-19.9),"CC":(-8.0,-19.9)}
def tm(s,Na=0.05,Ct=250e-9,Rr=1.987):
    dH=dS=0.0
    for x in (s[0],s[-1]): h,sd=((2.3,4.1) if x in "AT" else (0.1,-2.8)); dH+=h; dS+=sd
    for i in range(len(s)-1): h,sd=NN[s[i:i+2]]; dH+=h; dS+=sd
    dS+=0.368*(len(s)-1)*math.log(Na)
    return (dH*1000)/(dS+Rr*math.log(Ct/4))-273.15
def maxrun(s):
    m=c=1
    for i in range(1,len(s)): c=c+1 if s[i]==s[i-1] else 1; m=max(m,c)
    return m
def cb(x): return {"A":"T","T":"A","G":"C","C":"G"}.get(x,"N")
def dimer3(a,b):
    best=0
    for off in range(-len(a)+1,len(b)):
        run=0
        for k in range(len(a)):
            jb=len(a)-1-k+off
            if 0<=jb<len(b) and a[len(a)-1-k]==cb(b[jb]): run+=1
            else: break
        best=max(best,run)
    return best
def hairpin(s):
    n=len(s); best=0
    for i in range(n//2):
        run=0
        for k in range(min(i+1,n-1-i)):
            if s[i-k]==cb(s[i+1+k]): run+=1
            else: break
        best=max(best,run)
    return best
def ham(a,b): return sum(1 for x,y in zip(a,b) if x!=y)
def readfa(p): return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper().replace("U","T")
def load(cdsdir):
    f={os.path.basename(p):p for p in glob.glob(f"{cdsdir}/*.fa")}
    g=lambda k: readfa(next(p for n,p in f.items() if k in n))
    return g("human_SLC39A7_NM"),g("mouse_Slc39a7"),g("rat_Slc39a7")

ANCHOR=10; MAXMM=2
def xspecies(primer_sense_on_H, Hi, M, R):
    """primer_sense_on_H = the H-CDS substring H[i:i+L]; its 3' anchor (last 10) must be exact-unique
    in M,R. Returns (mm_mouse, mm_rat, ok) where ok means anchor unique+found and 5' mm<=MAXMM each."""
    L=len(primer_sense_on_H); anc=primer_sense_on_H[-ANCHOR:]
    res={}
    for sp,S in (("m",M),("r",R)):
        if S.count(anc)!=1: return None
        a=S.find(anc); s=a-(L-ANCHOR)
        if s<0 or s+L>len(S): return None
        ortho=S[s:s+L]
        mm=ham(primer_sense_on_H[:L-ANCHOR], ortho[:L-ANCHOR])   # 5' mismatches only
        if mm>MAXMM: return None
        res[sp]=(mm, ortho, s)
    return res

def qc(p):
    t=tm(p); g=gc(p); f=[]
    if not(58<=t<=62): f.append("Tm")
    if not(40<=g<=62): f.append("GC")
    if maxrun(p)>=4: f.append("run4")
    if p[-1] not in "GC": f.append("clamp")
    if p[-5:].count("G")+p[-5:].count("C")>3: f.append("strongclamp")
    if hairpin(p)>=4: f.append("hairpin")
    if dimer3(p,p)>=4: f.append("selfdimer")
    return t,g,f

def main():
    H,M,R=load(sys.argv[1]); introns=json.load(open(sys.argv[2]))
    hI=introns["human"]; mI=introns["mouse"]; rI=introns["rat"][-6:]; names="ABCDEF"
    # Enumerate forward and reverse primer candidates INDEPENDENTLY. A forward primer = the human
    # window p; its conserved 3' anchor is the last 10 nt. A reverse primer = rc(p); its conserved
    # 3' anchor corresponds to the FIRST 10 nt of the site p. The two must not be gated on each other.
    FW=[]; RV=[]
    for L in range(19,24):
        for i in range(len(H)-L+1):
            p=H[i:i+L]
            if H.count(p)!=1: continue
            # forward candidate
            t,g,f=qc(p)
            if not f:
                xs=xspecies(p,i,M,R)       # last-10 anchor conserved + <=2 mismatches in the 5' part
                if xs is not None:
                    FW.append(dict(i=i,L=L,seq=p,tm=t,gc=g,mm_m=xs["m"][0],mm_r=xs["r"][0],end3=i+L))
            # reverse candidate (independent): anchor = first 10 of the site, mismatches in site 3' part
            anc=p[:ANCHOR]
            if M.count(anc)==1 and R.count(anc)==1:
                okR=True; mmm={}
                for sp,S in (("m",M),("r",R)):
                    b=S.find(anc); ortho=S[b:b+L]
                    if len(ortho)<L: okR=False; break
                    mmm[sp]=ham(p[ANCHOR:],ortho[ANCHOR:])
                    if mmm[sp]>MAXMM: okR=False; break
                if okR:
                    rp=rc(p); t2,g2,f2=qc(rp)
                    if not f2:
                        RV.append(dict(i=i,L=L,site=p,seq=rp,tm=t2,gc=g2,mm_m=mmm["m"],mm_r=mmm["r"],
                                       start5=i))
    pairs=[]
    for F in FW:
        for Rp in RV:
            amp=Rp["i"]+Rp["L"]-F["i"]
            if not(70<=amp<=150): continue
            if Rp["i"]<=F["i"]+F["L"]: continue
            spanned=[k for k,J in enumerate(hI) if F["i"]+F["L"]<=J<=Rp["i"]]
            if abs(F["tm"]-Rp["tm"])>1.5: continue
            if dimer3(F["seq"],Rp["seq"])>=4: continue
            # per-species amplicon sizes via 3' anchors
            sizes={}
            for sp,S in (("human",H),("mouse",M),("rat",R)):
                fa=S.find(F["seq"][-ANCHOR:]); ra=S.find(Rp["site"][:ANCHOR])
                if fa<0 or ra<0: sizes=None; break
                fstart=fa-(F["L"]-ANCHOR); rend=ra+Rp["L"]
                sizes[sp]=rend-fstart
            if not sizes: continue
            totmm=F["mm_m"]+F["mm_r"]+Rp["mm_m"]+Rp["mm_r"]
            score=-(abs(F["tm"]-60)+abs(Rp["tm"]-60)+abs(F["tm"]-Rp["tm"])) - 1.5*totmm \
                  + (2 if spanned else 0) + (1 if 90<=amp<=130 else 0)
            pairs.append(dict(F=F["seq"],R=Rp["seq"],amp_human=amp,
                tm_f=round(F["tm"],1),tm_r=round(Rp["tm"],1),gc_f=round(F["gc"],1),gc_r=round(Rp["gc"],1),
                fwd_cds=f'{F["i"]+1}-{F["i"]+F["L"]}', rev_cds=f'{Rp["i"]+1}-{Rp["i"]+Rp["L"]}',
                introns_spanned=[names[k] for k in spanned],
                intron_human_cds=[hI[k] for k in spanned],
                mm_fwd_mouse=F["mm_m"],mm_fwd_rat=F["mm_r"],mm_rev_mouse=Rp["mm_m"],mm_rev_rat=Rp["mm_r"],
                total_xspecies_mm=totmm, amp_sizes=sizes, score=round(score,2)))
    pairs.sort(key=lambda c:-c["score"])
    seen=[]; keep=[]
    for c in pairs:
        k=(c["fwd_cds"],c["rev_cds"])
        if any(abs(int(c["fwd_cds"].split("-")[0])-int(s[0]))<6 and abs(int(c["rev_cds"].split("-")[0])-int(s[1]))<6 for s in seen): continue
        seen.append((c["fwd_cds"].split("-")[0],c["rev_cds"].split("-")[0])); keep.append(c)
    print(json.dumps(dict(n=len(pairs),intron_spanning=[c for c in keep if c["introns_spanned"]][:8],
                          within_exon=[c for c in keep if not c["introns_spanned"]][:6]),indent=2))
if __name__=="__main__": main()
