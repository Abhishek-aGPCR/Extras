#!/usr/bin/env python3
"""GSE -> BioProject -> SRA power profile. Clean one-line-per-GSE output.
Power rule (from GSE209997 failure): want PAIRED, >=25M median spots, readlen>=75, bulk."""
import json, ssl, time, re, urllib.parse, urllib.request, statistics as stx
from xml.etree import ElementTree as ET

CA = "/root/.ccr/ca-bundle.crt"
ctx = ssl.create_default_context(cafile=CA)
BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
TOOL = "syne1-atlas-screen"

CANDIDATES = [
    ("GSE335623", "E RBFOX2 autoregulation -> CM maturation"),
    ("GSE350719", "E QKI splicing fidelity in cardiogenesis"),
    ("GSE310127", "E RBFOX2 dosage self-splicing -> CM diff"),
    ("GSE329393", "E RBM20 variants Ca/metabolic"),
    ("GSE151279", "A Metabolic Maturation Media improves iPSC-CM"),
    ("GSE312218", "D adult-like metabolism defined medium"),
    ("GSE290322", "C mat.medium + nanopattern + e-stim"),
    ("GSE201437", "C physiological Ca + electrical pacing EHT"),
    ("GSE93841",  "A cardiac organoid metabolic maturation screen"),
    ("GSE307782", "B PRDM16 maturation"),
    ("GSE310576", "A lipid metabolism maturation trajectory"),
    ("GSE250210", "A KDM5 -> FAO / CM maturation"),
    ("GSE336395", "D multi-omic maturation programs"),
    ("GSE214617", "C algorithm-directed mat. (vs Callaghan?)"),
]

def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": TOOL})
    for i in range(4):
        try:
            with urllib.request.urlopen(req, context=ctx, timeout=60) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == 3: return f"__ERR__ {e}"
            time.sleep(3 * (i + 1))

def bioproject(gse):
    q = urllib.parse.urlencode(dict(db="gds", term=gse+"[ACCN]", retmode="json", tool=TOOL))
    uids = json.loads(get(BASE+"/esearch.fcgi?"+q)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    if not uids: return None
    q2 = urllib.parse.urlencode(dict(db="gds", id=",".join(uids), retmode="json", tool=TOOL))
    res = json.loads(get(BASE+"/esummary.fcgi?"+q2)).get("result", {})
    time.sleep(0.35)
    for u in res.get("uids", []):
        r = res.get(u, {})
        if r.get("accession") == gse and r.get("bioproject"):
            return r["bioproject"]
    return None

def sra_profile(prj):
    q = urllib.parse.urlencode(dict(db="sra", term=f"{prj}[BioProject]", retmax=300, retmode="json", tool=TOOL))
    ids = json.loads(get(BASE+"/esearch.fcgi?"+q)).get("esearchresult", {}).get("idlist", [])
    time.sleep(0.35)
    recs = []
    for i in range(0, len(ids), 60):
        q2 = urllib.parse.urlencode(dict(db="sra", id=",".join(ids[i:i+60]), tool=TOOL))
        txt = get(BASE+"/esummary.fcgi?"+q2)
        time.sleep(0.35)
        try: root = ET.fromstring(txt)
        except Exception: continue
        for ds in root.findall(".//DocSum"):
            exp = run = ""
            for it in ds.findall("Item"):
                if it.get("Name") == "ExpXml": exp = it.text or ""
                elif it.get("Name") == "Runs": run = it.text or ""
            layout = "PAIRED" if "PAIRED" in exp else ("SINGLE" if "SINGLE" in exp else "?")
            strat = (re.search(r'<LIBRARY_STRATEGY>([^<]+)', exp) or [None, ""])
            strat = strat.group(1) if hasattr(strat, "group") else ""
            inst = (re.search(r'instrument_model="([^"]+)"', exp) or re.search(r'<Platform[^>]*>([^<]+)', exp))
            inst = inst.group(1) if inst else ""
            sc = bool(re.search(r'10[xX]|Chromium|single[ -]cell|scRNA|snRNA', exp))
            spots = 0
            m = re.search(r'total_spots="(\d+)"\s+total_bases="(\d+)"', run)
            rl = 0
            if m:
                spots = int(m.group(1)); b = int(m.group(2)); rl = b/spots if spots else 0
            recs.append(dict(layout=layout, spots=spots, rl=rl, inst=inst, sc=sc, strat=strat))
    return recs

print(f"{'GSE':10} {'topic':42} {'BioProject':13} {'lay':6} {'n':>3} {'medM':>5} {'rlen':>4} {'flags'}")
print("-"*118)
results = {}
for gse, topic in CANDIDATES:
    prj = bioproject(gse)
    if not prj:
        print(f"{gse:10} {topic:42} {'(no bioproj)':13}"); continue
    recs = sra_profile(prj)
    if not recs:
        print(f"{gse:10} {topic:42} {prj:13} (no public SRA runs)"); continue
    lay = max(set(r['layout'] for r in recs), key=lambda L: sum(1 for r in recs if r['layout']==L))
    spots = [r['spots'] for r in recs if r['spots']]
    med = stx.median(spots)/1e6 if spots else 0
    rls = [r['rl'] for r in recs if r['rl']]
    rl = stx.median(rls) if rls else 0
    anysc = any(r['sc'] for r in recs)
    flags = []
    if anysc: flags.append("SINGLE-CELL")
    if lay=="SINGLE": flags.append("SE")
    if med and med<20: flags.append("shallow")
    if rl and rl<50 and not anysc: flags.append("short-read")
    powered = (lay=="PAIRED" and med>=25 and rl>=75 and not anysc)
    if powered: flags = ["*** POWERED ***"]
    results[gse] = dict(prj=prj, layout=lay, n=len(recs), medM=round(med,1), rl=round(rl), powered=powered, sc=anysc)
    print(f"{gse:10} {topic:42} {prj:13} {lay:6} {len(recs):>3} {med:>5.1f} {rl:>4.0f} {' '.join(flags)}")
open("/tmp/claude-0/-home-user-Extras/19cbba4a-210f-5ae0-8e5d-ba16f06cb7d3/scratchpad/sra_power_results.json","w").write(json.dumps(results, indent=1))
print("\nwrote sra_power_results.json")
