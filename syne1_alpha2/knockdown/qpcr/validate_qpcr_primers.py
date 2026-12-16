#!/usr/bin/env python3
"""Finalize + validate the pan-species ZIP7 RT-qPCR primer pairs.

Verifies, for each assay: per-species binding (via conserved 3' anchors), amplicon size,
intron-spanning (species intron strictly between primer footprints), NN Tm/GC, per-species
mismatch positions + IUPAC-degenerate fix, and in-silico-PCR specificity (3'-15nt exact match,
product <=1000 bp) against human/mouse/rat RefSeq mRNA.

Run isolated: python3 -I finalize_qpcr.py <cds_dir> <introns_refseq.json> <h.gz> <m.gz> <r.gz> > out.json
"""
import sys, json, glob, os, math, gzip
comp=str.maketrans("ACGT","TGCA"); rc=lambda s:s.translate(comp)[::-1]
gc=lambda s:100.0*(s.count("G")+s.count("C"))/len(s)
NN={"AA":(-7.9,-22.2),"TT":(-7.9,-22.2),"AT":(-7.2,-20.4),"TA":(-7.2,-21.3),"CA":(-8.5,-22.7),
 "TG":(-8.5,-22.7),"GT":(-8.4,-22.4),"AC":(-8.4,-22.4),"CT":(-7.8,-21.0),"AG":(-7.8,-21.0),
 "GA":(-8.2,-22.2),"TC":(-8.2,-22.2),"CG":(-10.6,-27.2),"GC":(-9.8,-24.4),"GG":(-8.0,-19.9),"CC":(-8.0,-19.9)}
def tmnn(s,Na=0.05,Ct=250e-9,Rr=1.987):
    dH=dS=0.0
    for x in (s[0],s[-1]): h,sd=((2.3,4.1) if x in "AT" else (0.1,-2.8)); dH+=h; dS+=sd
    for i in range(len(s)-1): h,sd=NN[s[i:i+2]]; dH+=h; dS+=sd
    dS+=0.368*(len(s)-1)*math.log(Na)
    return (dH*1000)/(dS+Rr*math.log(Ct/4))-273.15
IUPAC={frozenset("AG"):"R",frozenset("CT"):"Y",frozenset("GC"):"S",frozenset("AT"):"W",
       frozenset("GT"):"K",frozenset("AC"):"M",frozenset("A"):"A",frozenset("C"):"C",
       frozenset("G"):"G",frozenset("T"):"T"}
def readfa(p): return "".join(l.strip() for l in open(p) if not l.startswith(">")).upper().replace("U","T")
def load(cdsdir):
    f={os.path.basename(p):p for p in glob.glob(f"{cdsdir}/*.fa")}
    g=lambda k: readfa(next(p for n,p in f.items() if k in n))
    return {"human":g("human_SLC39A7_NM"),"mouse":g("mouse_Slc39a7"),"rat":g("rat_Slc39a7")}
def iter_fa(path):
    acc,seq=None,[]
    with gzip.open(path,"rt") as fh:
        for l in fh:
            if l[0]==">":
                if acc: yield acc,"".join(seq)
                acc=l[1:].split()[0]; seq=[]
            else: seq.append(l.strip().upper())
        if acc: yield acc,"".join(seq)

ANCHOR=10
def locate(primer, site_on_sense, S):
    """return (start,end) footprint of primer on sense strand S using conserved 3' anchor."""
    anc = site_on_sense[:ANCHOR] if primer!=site_on_sense else site_on_sense[-ANCHOR:]
    # for fwd: primer==site; anchor=last10. for rev: site=revcomp(primer); anchor=first10 of site.
    if primer==site_on_sense:   # forward
        a=S.find(primer[-ANCHOR:]);  return (a-(len(primer)-ANCHOR), a+ANCHOR) if a>=0 else None
    else:                       # reverse: site on sense = revcomp(primer)
        a=S.find(site_on_sense[:ANCHOR]); return (a, a+len(site_on_sense)) if a>=0 else None

def mmpos(a,b): return [i+1 for i in range(min(len(a),len(b))) if a[i]!=b[i]]

ZIP7_ACC={"NM_006979","NM_001077516","NM_001288777","NM_008202","NM_001077709",
          "NM_001008885","NM_001164744"}
def insilico(fwd,rev,dbs):
    """3'-anchored (last 15 nt of each primer) exact in-silico PCR.

    Forward 3' core on sense = fwd[-15:]; it occupies [a, a+len(fwd)).
    Reverse primer's revcomp appears on sense (rcomp=revcomp(rev)); the reverse primer's 3' END
    corresponds to the 5' end of rcomp, so its priming-critical 15 nt on sense = rcomp[:15],
    found at b; reverse footprint [b, b+len(rev)). Amplicon = (b+len(rev)) - a.
    """
    fc=fwd[-15:]; rcomp=rc(rev); rcore=rcomp[:15]
    Lf=len(fwd); Lr=len(rev)
    prod=[]
    for sp,path in dbs.items():
        for acc,seq in iter_fa(path):
            fpos=[]; p=seq.find(fc)
            while p>=0: fpos.append(p-(Lf-15)); p=seq.find(fc,p+1)   # p-(Lf-15)=forward 5' start a
            if not fpos: continue
            rpos=[]; p=seq.find(rcore)
            while p>=0: rpos.append(p); p=seq.find(rcore,p+1)        # b = reverse footprint start
            for a in fpos:
                for b in rpos:
                    size=(b+Lr)-a
                    if 40<=size<=1000 and b>=a and a+Lf<=b+Lr:
                        prod.append((sp,acc,size,acc in ZIP7_ACC))
    return prod

def degenerate(human_site, mo, ro):
    out=[]
    for i,hh in enumerate(human_site):
        bases=set(hh)|set(mo[i])|set(ro[i])
        out.append(IUPAC.get(frozenset(bases),"N"))
    return "".join(out)

def analyze(name, fwd, rev, cds, introns, intron_letter, dbs):
    H=cds["human"]; hI=introns["human"]
    fi=H.find(fwd); rsite=rc(rev); ri=H.find(rsite)
    res=dict(name=name, fwd_5to3=fwd, rev_5to3=rev, fwd_len=len(fwd), rev_len=len(rev),
             tm_fwd=round(tmnn(fwd),1), tm_rev=round(tmnn(rev),1),
             gc_fwd=round(gc(fwd),1), gc_rev=round(gc(rev),1),
             human_cds_fwd=f"{fi+1}-{fi+len(fwd)}", human_cds_rev=f"{ri+1}-{ri+len(rev)}")
    sizes={}; spans={}; fwd_mm={}; rev_mm={}
    for sp,S in cds.items():
        fploc=locate(fwd,fwd,S); rploc=locate(rev,rsite,S)
        if not fploc or not rploc: sizes[sp]=None; continue
        sizes[sp]=rploc[1]-fploc[0]
        # mismatches vs human primer
        fo=S[fploc[0]:fploc[1]]; ro=S[rploc[0]:rploc[1]]
        fwd_mm[sp]=mmpos(fwd,fo); rev_mm[sp]=mmpos(rsite,ro)  # rev in site coords
        if intron_letter:
            k="ABCDEF".index(intron_letter)
            J = introns[sp][k] if sp!="rat" else introns["rat"][-6:][k]
            spans[sp] = (fploc[1] <= J <= rploc[0])
    res["amplicon_bp"]=sizes
    res["intron_spanned"]=intron_letter
    res["intron_between_primers_per_species"]=spans if intron_letter else "within-exon (no intron; use -RT control)"
    res["fwd_mismatch_pos_vs_human"]={k:v for k,v in fwd_mm.items() if k!="human"}
    res["rev_mismatch_pos_vs_human(site_coords)"]={k:v for k,v in rev_mm.items() if k!="human"}
    # degenerate options
    fh=H[fi:fi+len(fwd)]; res["fwd_degenerate"]=degenerate(fh, cds["mouse"][locate(fwd,fwd,cds['mouse'])[0]:locate(fwd,fwd,cds['mouse'])[1]], cds["rat"][locate(fwd,fwd,cds['rat'])[0]:locate(fwd,fwd,cds['rat'])[1]])
    rsite_h=H[ri:ri+len(rsite)]
    rdeg=degenerate(rsite_h, cds["mouse"][locate(rev,rsite,cds['mouse'])[0]:locate(rev,rsite,cds['mouse'])[1]], cds["rat"][locate(rev,rsite,cds['rat'])[0]:locate(rev,rsite,cds['rat'])[1]])
    res["rev_degenerate_5to3"]=rc(rdeg)
    # specificity
    prod=insilico(fwd,rev,dbs)
    res["insilico_products"]=[dict(species=s,acc=a,size=sz,zip7=z) for s,a,sz,z in prod]
    res["offtarget_products"]=[p for p in res["insilico_products"] if not p["zip7"]]
    return res

def main():
    cds=load(sys.argv[1]); introns=json.load(open(sys.argv[2]))
    dbs={"human":sys.argv[3],"mouse":sys.argv[4],"rat":sys.argv[5]}
    assays=[
      ("ZIP7-qPCR-A (lead, intron-F / exon6-7 spanning)","TTGGTCCAGTCTGGCTGCAG","CTCCTTCAGTGAGAAGGGCACAG","F"),
      ("ZIP7-qPCR-B (within-exon 6; -RT control)","GAATCTGGCTGCTGACTTGGC","ACAGTCATTGTGGTCAGGATCCC",None),
    ]
    out=[analyze(n,f,r,cds,introns,il,dbs) for n,f,r,il in assays]
    print(json.dumps(out,indent=2))
if __name__=="__main__": main()
