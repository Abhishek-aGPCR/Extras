#!/usr/bin/env python3
"""Fetch SRR <-> sample title for each BioProject so we can build arm sheets."""
import json, ssl, time, re, urllib.parse, urllib.request
from xml.etree import ElementTree as ET
CA="/root/.ccr/ca-bundle.crt"; ctx=ssl.create_default_context(cafile=CA)
BASE="https://eutils.ncbi.nlm.nih.gov/entrez/eutils"; TOOL="syne1-atlas-screen"
PROJECTS={"GSE151279":"PRJNA635378","GSE336395":"PRJNA1481535","GSE312218":"PRJNA1372691"}
def get(u):
    req=urllib.request.Request(u,headers={"User-Agent":TOOL})
    for i in range(4):
        try:
            with urllib.request.urlopen(req,context=ctx,timeout=90) as r: return r.read().decode("utf-8","replace")
        except Exception as e:
            if i==3: return "__ERR__ "+str(e)
            time.sleep(3*(i+1))
for gse,prj in PROJECTS.items():
    q=urllib.parse.urlencode(dict(db="sra",term=prj+"[BioProject]",retmax=300,retmode="json",tool=TOOL))
    ids=json.loads(get(BASE+"/esearch.fcgi?"+q)).get("esearchresult",{}).get("idlist",[]); time.sleep(0.35)
    rows=[]
    for i in range(0,len(ids),80):
        q2=urllib.parse.urlencode(dict(db="sra",id=",".join(ids[i:i+80]),rettype="full",retmode="xml",tool=TOOL))
        xml=get(BASE+"/efetch.fcgi?"+q2); time.sleep(0.4)
        if xml.startswith("__ERR__"): print(gse,"efetch err",xml); continue
        try: root=ET.fromstring(xml)
        except Exception as e: print(gse,"parse err",e); continue
        for ep in root.findall(".//EXPERIMENT_PACKAGE"):
            exp=ep.find(".//EXPERIMENT"); samp=ep.find(".//SAMPLE")
            exptitle=(exp.findtext("TITLE") if exp is not None else "") or ""
            samptitle=(samp.findtext("TITLE") if samp is not None else "") or ""
            # fall back to library name
            libname=ep.findtext(".//LIBRARY_NAME") or ""
            for run in ep.findall(".//RUN"):
                srr=run.get("accession"); spots=run.get("total_spots")
                rows.append((srr,spots,samptitle or exptitle or libname))
    print(f"\n######## {gse}  {prj}  ({len(rows)} runs) ########")
    for srr,spots,title in sorted(rows):
        print(f"{srr}\t{spots}\t{title}")
