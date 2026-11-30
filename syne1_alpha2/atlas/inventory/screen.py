#!/usr/bin/env python3
"""Atlas study screening (part 1-3) — mechanical, pre-specified per atlas/screening_strategy.md.

Given an organism + tissue, query SRA (via NCBI eutils; eutils.ncbi.nlm.nih.gov is allowed),
pull per-run metadata, apply the pre-specified inclusion/exclusion rules, and emit an auditable
inventory: one per-run TSV (every run with pass/fail flags) and one per-study TSV (BioProject
rollup with include/exclude + reason). Developmental-stage binning is added from BioSample
attributes in a second pass (--biosample); v1 does study-level inclusion (bulk full-length
RNA-seq, PE/length gates, n>=3, scRNA excluded).

Nothing is decided per-study after seeing results; the thresholds below ARE the strategy doc.
"""
from __future__ import annotations
import argparse, csv, io, json, sys, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

# ---- pre-specified thresholds (atlas/screening_strategy.md) --------------------------------
MIN_AVGLEN_PE = 150   # ~2x75 (avgLength in runinfo sums mates for PE)
MIN_AVGLEN_SE = 75
MIN_RUNS_PER_STUDY = 3
# scRNA / non-full-length signals -> EXCLUDE (cannot see the alpha2 junction)
SC_KEYWORDS = ["single cell", "single-cell", "single nucleus", "single-nucleus", "snrna",
               "scrna", "10x", "10X", "chromium", "drop-seq", "dropseq", "smart-seq",
               "smartseq", "cel-seq", "quantseq", "quant-seq", "3' tag", "3'-tag", "3prime",
               "cite-seq", "cel seq", "indrop", "microwell", "nuclei", "nucleus-seq", "cage",
               "visium", "spatial", "merfish", "slide-seq"]
OK_SOURCE = "TRANSCRIPTOMIC"
OK_STRATEGY = "RNA-SEQ"
OK_PLATFORMS = {"ILLUMINA", "BGISEQ", "DNBSEQ", "ELEMENT"}


def _get(url: str, tries: int = 5) -> bytes:
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read()
        except Exception as e:  # eutils hiccups / throttle
            last = e
            time.sleep(1.5 * (i + 1))
    raise last


def _post(url: str, data: dict, tries: int = 5) -> bytes:
    body = urllib.parse.urlencode(data).encode()
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, data=body), timeout=120) as r:
                return r.read()
        except Exception as e:
            last = e
            time.sleep(1.5 * (i + 1))
    raise last


def esearch(term: str, retmax: int = 1000) -> list[str]:
    url = f"{EUTILS}/esearch.fcgi?db=sra&retmode=json&retmax={retmax}&term=" + urllib.parse.quote(term)
    js = json.loads(_get(url))
    time.sleep(0.4)
    return js.get("esearchresult", {}).get("idlist", [])


def runinfo(uids: list[str]) -> list[dict]:
    """efetch runinfo CSV for a batch of SRA UIDs."""
    rows = []
    for i in range(0, len(uids), 300):
        batch = uids[i:i + 300]
        data = {"db": "sra", "rettype": "runinfo", "retmode": "text", "id": ",".join(batch)}
        txt = _post(f"{EUTILS}/efetch.fcgi", data).decode("utf-8", "replace")
        rdr = csv.DictReader(io.StringIO(txt))
        for row in rdr:
            if row.get("Run"):
                rows.append(row)
        time.sleep(0.4)
    return rows


def bioproject_titles(accs: list[str]) -> dict:
    """Map BioProject accession -> (title, description) via esummary, for the scRNA keyword screen."""
    out = {}
    uniq = [a for a in dict.fromkeys(accs) if a]
    for acc in uniq:
        try:
            js = json.loads(_get(f"{EUTILS}/esearch.fcgi?db=bioproject&retmode=json&term=" +
                                 urllib.parse.quote(acc + "[Project Accession]")))
            ids = js.get("esearchresult", {}).get("idlist", [])
            time.sleep(0.4)
            if not ids:
                out[acc] = ("", ""); continue
            s = json.loads(_get(f"{EUTILS}/esummary.fcgi?db=bioproject&retmode=json&id={ids[0]}"))
            doc = s.get("result", {}).get(ids[0], {})
            out[acc] = (doc.get("project_title", ""), doc.get("project_description", ""))
            time.sleep(0.4)
        except Exception:
            out[acc] = ("", "")
    return out


def classify_run(r: dict, sciname: str | None = None) -> tuple[bool, list[str]]:
    reasons = []
    if sciname and (r.get("ScientificName") or "").strip().lower() != sciname.strip().lower():
        reasons.append(f"organism={r.get('ScientificName')}")
    if (r.get("LibraryStrategy") or "").upper() != OK_STRATEGY:
        reasons.append(f"strategy={r.get('LibraryStrategy')}")
    if (r.get("LibrarySource") or "").upper() != OK_SOURCE:
        reasons.append(f"source={r.get('LibrarySource')}")
    plat = (r.get("Platform") or "").upper()
    if plat and plat not in OK_PLATFORMS:
        reasons.append(f"platform={plat}")
    layout = (r.get("LibraryLayout") or "").upper()
    try:
        avglen = float(r.get("avgLength") or 0)
    except ValueError:
        avglen = 0
    if layout == "PAIRED" and avglen and avglen < MIN_AVGLEN_PE:
        reasons.append(f"avgLen={avglen:.0f}<{MIN_AVGLEN_PE}(PE)")
    if layout == "SINGLE" and avglen and avglen < MIN_AVGLEN_SE:
        reasons.append(f"avgLen={avglen:.0f}<{MIN_AVGLEN_SE}(SE)")
    hay = " ".join(str(r.get(k, "")) for k in ("LibraryName", "SampleName", "Experiment")).lower()
    sc = [k for k in SC_KEYWORDS if k.lower() in hay]
    if sc:
        reasons.append("scRNA-hint:" + ",".join(sc[:2]))
    return (len(reasons) == 0, reasons)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True, help="label, e.g. zebrafish")
    ap.add_argument("--taxid", required=True, help="NCBI taxon id, e.g. 7955")
    ap.add_argument("--tissue", required=True, help="label, e.g. cardiac")
    ap.add_argument("--terms", required=True, help="tissue query, e.g. 'heart OR cardiac OR myocard*'")
    ap.add_argument("--sciname", default=None, help="exact ScientificName to require, e.g. 'Danio rerio'")
    ap.add_argument("--retmax", type=int, default=800)
    args = ap.parse_args()

    term = (f"txid{args.taxid}[Organism:exp] AND RNA-Seq[Strategy] AND transcriptomic[Source] "
            f"AND biomol_rna[Properties] AND ({args.terms})")
    print(f"[esearch] {term}")
    uids = esearch(term, args.retmax)
    print(f"[esearch] {len(uids)} SRA UIDs")
    if not uids:
        print("no hits"); return
    rows = runinfo(uids)
    print(f"[runinfo] {len(rows)} runs")

    # per-run classification
    for r in rows:
        ok, reasons = classify_run(r, args.sciname)
        r["_pass"] = ok
        r["_reasons"] = ";".join(reasons)

    # scRNA screen at study level via BioProject titles
    projs = [r.get("BioProject") for r in rows]
    titles = bioproject_titles(projs)
    for r in rows:
        t, d = titles.get(r.get("BioProject"), ("", ""))
        hay = (t + " " + d).lower()
        sc = [k for k in SC_KEYWORDS if k.lower() in hay]
        if sc and r["_pass"]:
            r["_pass"] = False
            r["_reasons"] = (r["_reasons"] + ";" if r["_reasons"] else "") + "study-scRNA:" + ",".join(sc[:2])

    # write per-run TSV
    cols = ["Run", "BioProject", "BioSample", "SampleName", "ScientificName", "LibraryLayout",
            "avgLength", "spots", "Platform", "Model", "LibraryStrategy", "LibrarySource",
            "LibrarySelection", "LibraryName", "_pass", "_reasons"]
    runs_tsv = HERE / f"{args.species}_{args.tissue}_runs.tsv"
    with runs_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        for r in rows:
            w.writerow([r.get(c, "") for c in cols])

    # per-study rollup
    studies = {}
    for r in rows:
        bp = r.get("BioProject") or "?"
        s = studies.setdefault(bp, {"runs": 0, "pass": 0, "layouts": set(), "avglens": [],
                                     "title": titles.get(bp, ("", ""))[0]})
        s["runs"] += 1
        s["layouts"].add(r.get("LibraryLayout"))
        try:
            s["avglens"].append(float(r.get("avgLength") or 0))
        except ValueError:
            pass
        if r["_pass"]:
            s["pass"] += 1

    studies_tsv = HERE / f"{args.species}_{args.tissue}_studies.tsv"
    included = 0
    with studies_tsv.open("w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["BioProject", "n_pass", "n_total", "layouts", "avgLen_range", "include", "reason", "title"])
        for bp, s in sorted(studies.items(), key=lambda kv: -kv[1]["pass"]):
            inc = s["pass"] >= MIN_RUNS_PER_STUDY
            reason = "ok" if inc else f"only {s['pass']} qualifying runs (<{MIN_RUNS_PER_STUDY})"
            al = s["avglens"] or [0]
            w.writerow([bp, s["pass"], s["runs"], "/".join(sorted(x for x in s["layouts"] if x)),
                        f"{min(al):.0f}-{max(al):.0f}", "YES" if inc else "no", reason, s["title"][:90]])
            included += inc
    print(f"[out] {runs_tsv.name}  {studies_tsv.name}")
    print(f"[summary] {len(studies)} studies; {included} with >={MIN_RUNS_PER_STUDY} qualifying bulk runs")


if __name__ == "__main__":
    main()
