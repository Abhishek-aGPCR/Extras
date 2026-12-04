#!/usr/bin/env python3
"""Discover candidate GEO Series for 'what raises nesprin-1a2' levers.
Queries NCBI GEO DataSets (db=gds), prints accession / nSamples / taxon / title.
Verifiable: every hit is a real GEO UID with its accession."""
import json, ssl, time, sys, urllib.parse, urllib.request

CA = "/root/.ccr/ca-bundle.crt"
ctx = ssl.create_default_context(cafile=CA)
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "syne1-atlas-screen"  # generic client id; no user email sent

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": TOOL})
    for i in range(4):
        try:
            with urllib.request.urlopen(req, context=ctx, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == 3:
                return f"__ERR__ {e}"
            time.sleep(3 * (i + 1))

def esearch(term, retmax=18):
    q = urllib.parse.urlencode(dict(db="gds", term=term, retmax=retmax,
                                    retmode="json", tool=TOOL))
    txt = get(f"{BASE}/esearch.fcgi?{q}")
    if txt.startswith("__ERR__"):
        print("  search error:", txt); return []
    try:
        return json.loads(txt)["esearchresult"]["idlist"]
    except Exception:
        return []

def esummary(ids):
    if not ids:
        return {}
    q = urllib.parse.urlencode(dict(db="gds", id=",".join(ids),
                                    retmode="json", tool=TOOL))
    txt = get(f"{BASE}/esummary.fcgi?{q}")
    if txt.startswith("__ERR__"):
        print("  summary error:", txt); return {}
    try:
        return json.loads(txt)["result"]
    except Exception:
        return {}

QUERIES = {
 "A hormonal/metabolic maturation (T3/dex/IGF/FA)":
   '(cardiomyocyte[Title] OR cardiac[Title]) AND (maturation OR mature) AND '
   '(triiodothyronine OR thyroid OR dexamethasone OR "fatty acid" OR metabolic OR IGF) AND '
   '"Homo sapiens"[Organism] AND "expression profiling by high throughput sequencing"[DataSet Type]',
 "B engineered heart tissue / mechanical load":
   '("engineered heart tissue" OR "cardiac microtissue" OR "engineered cardiac" OR mechanical OR auxotonic OR stretch) AND '
   '(cardiomyocyte OR iPSC) AND "Homo sapiens"[Organism] AND '
   '"expression profiling by high throughput sequencing"[DataSet Type]',
 "C electrical pacing / stimulation":
   '(cardiomyocyte OR "heart tissue") AND (electrical stimulation OR pacing OR electromechanical) AND '
   '"Homo sapiens"[Organism] AND "expression profiling by high throughput sequencing"[DataSet Type]',
 "D long-term / adult-like maturation":
   '(iPSC OR hiPSC OR "stem cell") AND cardiomyocyte AND (long-term OR prolonged OR "adult-like" OR aged OR day100 OR "1-year") AND '
   '"Homo sapiens"[Organism] AND "expression profiling by high throughput sequencing"[DataSet Type]',
 "E splicing/promoter regulators (RBM20/MBNL/CELF/QKI/RBFOX/PTBP)":
   '(RBM20 OR MBNL1 OR MBNL2 OR CELF1 OR CELF2 OR QKI OR RBFOX1 OR RBFOX2 OR PTBP1) AND '
   '(heart OR cardiomyocyte OR muscle OR myotube) AND '
   '"expression profiling by high throughput sequencing"[DataSet Type]',
 "F myogenic differentiation (skeletal, alt-promoter switch)":
   '(myogenic differentiation OR myotube OR "skeletal muscle differentiation" OR myoblast) AND '
   '(human OR iPSC) AND "expression profiling by high throughput sequencing"[DataSet Type]',
}

seen = {}
for label, term in QUERIES.items():
    print(f"\n===== {label} =====")
    ids = esearch(term)
    time.sleep(0.4)
    res = esummary(ids)
    time.sleep(0.4)
    order = res.get("uids", ids)
    for uid in order:
        r = res.get(uid)
        if not isinstance(r, dict):
            continue
        acc = r.get("accession", "?")
        n = r.get("n_samples", "?")
        tax = (r.get("taxon", "") or "")[:22]
        gtype = (r.get("gdstype", "") or "")[:28]
        title = (r.get("title", "") or "")[:96]
        # only series (GSE), skip very small
        if not str(acc).startswith("GSE"):
            continue
        tag = "  " if acc not in seen else " *"  # * = also matched earlier query
        seen.setdefault(acc, label)
        print(f"{tag}{acc:11} n={str(n):>3} {tax:22} | {title}")
print(f"\n[{len(seen)} unique GSE series surfaced]")
