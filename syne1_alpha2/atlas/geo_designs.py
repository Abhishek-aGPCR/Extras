#!/usr/bin/env python3
"""Pull GEO design (abstract + sample titles) for the powered candidates, to confirm
each actually contrasts an alpha2-raising condition and count arms."""
import json, ssl, time, urllib.parse, urllib.request
CA="/root/.ccr/ca-bundle.crt"; ctx=ssl.create_default_context(cafile=CA)
BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"; TOOL="syne1-atlas-screen"
GSES=["GSE335623","GSE350719","GSE310127","GSE151279","GSE312218","GSE290322","GSE201437","GSE250210","GSE336395","GSE329393"]
def get(u):
    req=urllib.request.Request(u,headers={"User-Agent":TOOL})
    for i in range(4):
        try:
            with urllib.request.urlopen(req,context=ctx,timeout=60) as r: return r.read().decode("utf-8","replace")
        except Exception as e:
            if i==3: return "__ERR__ "+str(e)
            time.sleep(3*(i+1))
for gse in GSES:
    q=urllib.parse.urlencode(dict(db="gds",term=gse+"[ACCN]",retmode="json",tool=TOOL))
    uids=json.loads(get(BASE+"/esearch.fcgi?"+q)).get("esearchresult",{}).get("idlist",[]); time.sleep(0.35)
    q2=urllib.parse.urlencode(dict(db="gds",id=",".join(uids),retmode="json",tool=TOOL))
    res=json.loads(get(BASE+"/esummary.fcgi?"+q2)).get("result",{}); time.sleep(0.35)
    for u in res.get("uids",[]):
        r=res.get(u,{})
        if r.get("accession")!=gse: continue
        print("\n######",gse,"| n=",r.get("n_samples"),"| PMID:",r.get("pubmedids"),"######")
        print("TITLE:",r.get("title"))
        print("ABSTRACT:",(r.get("summary","") or "")[:650])
        sams=r.get("samples",[])
        titles=[s.get("title","") for s in sams] if isinstance(sams,list) else []
        print(f"SAMPLES ({len(titles)}):", " | ".join(titles[:28]))
        break
