#!/usr/bin/env python3
"""Pull per-run SAMPLE_ATTRIBUTES (BioSample characteristics) for one or more
BioProjects so we can read genotype / treatment / timepoint that the bare SRA
titles often omit. Usage: python3 atlas/sra_attrs.py [PRJNA... ...]
Default project is GSE312218/PRJNA1372691 (the MM11 dataset)."""
import json, ssl, sys, time, urllib.parse, urllib.request
from xml.etree import ElementTree as ET
CA = "/root/.ccr/ca-bundle.crt"
ctx = ssl.create_default_context(cafile=CA)
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "syne1-atlas-screen"
PROJECTS = sys.argv[1:] or ["PRJNA1372691"]

def get(u):
    req = urllib.request.Request(u, headers={"User-Agent": TOOL})
    for i in range(4):
        try:
            with urllib.request.urlopen(req, context=ctx, timeout=90) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == 3:
                return "__ERR__ " + str(e)
            time.sleep(3 * (i + 1))

for PRJ in PROJECTS:
    q = urllib.parse.urlencode(dict(db="sra", term=PRJ + "[BioProject]", retmax=300,
                                    retmode="json", tool=TOOL))
    ids = json.loads(get(BASE + "/esearch.fcgi?" + q)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    print(f"\n######## {PRJ}: {len(ids)} SRA experiment UIDs ########")

    rows = []
    for i in range(0, len(ids), 60):
        q2 = urllib.parse.urlencode(dict(db="sra", id=",".join(ids[i:i + 60]),
                                         rettype="full", retmode="xml", tool=TOOL))
        xml = get(BASE + "/efetch.fcgi?" + q2)
        time.sleep(0.4)
        if xml.startswith("__ERR__"):
            print("efetch err", xml); continue
        root = ET.fromstring(xml)
        for ep in root.findall(".//EXPERIMENT_PACKAGE"):
            samp = ep.find(".//SAMPLE")
            samptitle = (samp.findtext("TITLE") if samp is not None else "") or ""
            biosample = ""
            for eid in ep.findall(".//EXTERNAL_ID"):
                if (eid.get("namespace") or "").lower() == "biosample":
                    biosample = eid.text or ""
            attrs = {}
            for a in ep.findall(".//SAMPLE_ATTRIBUTE"):
                tag = (a.findtext("TAG") or "").strip()
                val = (a.findtext("VALUE") or "").strip()
                if tag:
                    attrs[tag] = val
            runs = [r.get("accession") for r in ep.findall(".//RUN")]
            for srr in runs:
                rows.append((srr, samptitle, biosample, attrs))

    alltags = set()
    for _, _, _, a in rows:
        alltags.update(a.keys())
    print("# attribute tags present:", sorted(alltags))
    for srr, title, bs, attrs in sorted(rows):
        print(f"{srr}\t{bs}\t{title}")
        for k in sorted(attrs):
            print(f"      - {k}: {attrs[k]}")
