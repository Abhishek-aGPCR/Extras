#!/usr/bin/env python3
"""Atlas per-sample RNA-seq pipeline on usegalaxy.eu — resumable, non-blocking.

Phase 1 (this file): fasterq-dump(SRR) -> RNA STAR (built-in index, 2-pass Basic, SJ.out.tab)
-> extract the alpha2 vs giant junction read counts (atlas/junctions.json) -> alpha2 share.
STAR reports every novel junction in SJ.out.tab, so no GTF is needed for the junction readout
(the alpha2 donor is GC-AG/novel). AKAP6 gene quantification (needs a naming-matched GTF +
STAR GeneCounts) and fastp trimming + paired-end wiring are Phase 2.

State lives in atlas/runs/<SRR>.json; each `advance` launches the next ready step or reports
what it's waiting on, so the run survives container restarts and never blocks a turn.

Usage:
  python3 atlas/pipeline.py --srr SRR37486194 --species zebrafish   # create + advance
  python3 atlas/pipeline.py --srr SRR37486194                        # advance again (poll)
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from galaxy_client import GX  # noqa: E402

RUNS = HERE / "runs"
JUNCTIONS = json.loads((HERE / "junctions.json").read_text())
AKAP6 = json.loads((HERE / "akap6_junctions.json").read_text())
PCNT = json.loads((HERE / "pcnt_junctions.json").read_text())
# STAR built-in index: match the genomeDir option whose label contains one of these per species.
# The built-in index assembly MUST equal the assembly the junction coords were derived on
# (junctions.json), else SJ.out.tab coordinates won't line up. zebrafish/human/mouse match;
# rat does NOT (Galaxy has only rn6/Rnor_6.0, our model is GRCr8) -> needs a history genome or
# a coordinate remap before rat can run. Guarded in advance().
INDEX_HINT = {"zebrafish": ["danRer11"], "human": ["hg38canon", "hg38"], "mouse": ["mm39"], "rat": ["rn6"]}
BUILTIN_ASSEMBLY = {"zebrafish": "GRCz11", "human": "GRCh38", "mouse": "GRCm39", "rat": "Rnor_6.0"}
TERMINAL = ("ok", "error", "deleted", "discarded", "failed", "paused")


def load(srr):
    f = RUNS / f"{srr}.json"
    return json.loads(f.read_text()) if f.exists() else None


def save(st):
    RUNS.mkdir(exist_ok=True)
    (RUNS / f"{st['srr']}.json").write_text(json.dumps(st, indent=2) + "\n")


def resolve_genomedir(gx, species):
    det = gx.gi.tools.show_tool(gx.latest_tool("rgrnastar/rna_star"), io_details=True)
    opts = []
    def find(inp):
        for p in inp:
            if p.get("name") == "genomeDir" and p.get("options"):
                opts.extend(p["options"])
            for key in ("cases", "inputs"):
                for c in (p.get(key) or []):
                    if isinstance(c, dict) and c.get("inputs"):
                        find(c["inputs"])
    find(det["inputs"])
    for h in INDEX_HINT[species]:                       # prefer hints in order (hg38canon before hg38full)
        for label, value, *_ in opts:
            if h.lower() in (label + value).lower():
                return value
    raise LookupError(f"no built-in STAR index for {species}; options sample={[o[0] for o in opts[:3]]}")


def known_sj_text(species):
    """α2 + giant introns as a STAR --sjdbFileChrStartEnd file (Chr Start End Strand).
    The α2 donor is non-canonical GC-AG in every species, so STAR under-calls it in deep
    libraries; inserting both junctions as *known* forces detection regardless of motif.
    Built-in indexes (danRer11/hg38/mm39) are UCSC, hence the 'chr' prefix."""
    j = JUNCTIONS[species]
    chrom = "chr" + str(j["chrom"]).lstrip("chr")
    strand = "-" if str(j.get("strand", "+")).startswith("-") else "+"
    a2, gi = j["alpha2_intron"], j["giant_intron"]
    return (f"{chrom}\t{a2[0]}\t{a2[1]}\t{strand}\n"
            f"{chrom}\t{gi[0]}\t{gi[1]}\t{strand}\n")


def job_state(gx, job_id):
    return gx.gi.jobs.show_job(job_id).get("state")


def _is_fastq(ext):
    return "fastq" in (ext or "")


def get_reads(gx, history_id, job_id, layout):
    """Return STAR-ready reads from a fasterq-dump job, as
    {'mode':'paired','input1':{hda fwd},'input2':{hda rev}} or {'mode':'single','input1':{hda}}.
    fasterq emits a `list:paired` (a LIST of one pair per run); STAR wants the forward/reverse
    datasets, so we descend list:paired -> element -> paired -> forward/reverse."""
    job = gx.gi.jobs.show_job(job_id, full_details=True)
    colls = job.get("output_collections") or {}

    def find_coll(ctype):
        for name in ("list_paired", "output_collection"):
            if name in colls:
                return colls[name]["id"]
        for d in gx.gi.histories.show_history(history_id, contents=True):
            if d.get("history_content_type") == "dataset_collection" and d.get("collection_type") == ctype:
                return d["id"]
        return None

    if layout == "paired":
        cid = find_coll("list:paired")
        if not cid:
            return None
        c = gx.gi.dataset_collections.show_dataset_collection(cid)
        pair = c["elements"][0]["object"]  # list:paired -> first element is a `paired` collection
        if pair.get("collection_type") != "paired":
            pair = c["elements"][0]["object"]
        fwd = rev = None
        for sub in pair.get("elements", []):
            eid, dsid = sub.get("element_identifier"), (sub.get("object") or {}).get("id")
            if eid == "forward":
                fwd = dsid
            elif eid == "reverse":
                rev = dsid
        if fwd and rev:
            return {"mode": "paired", "input1": {"src": "hda", "id": fwd}, "input2": {"src": "hda", "id": rev}}
        return None

    # single-end: a plain fastq dataset
    for name, ref in (job.get("outputs") or {}).items():
        try:
            if _is_fastq(gx.gi.datasets.show_dataset(ref["id"]).get("extension")):
                return {"mode": "single", "input1": {"src": "hda", "id": ref["id"]}}
        except Exception:
            pass
    for d in reversed(gx.gi.histories.show_history(history_id, contents=True)):
        if d.get("history_content_type") == "dataset" and _is_fastq(d.get("extension")):
            return {"mode": "single", "input1": {"src": "hda", "id": d["id"]}}
    # SE sometimes arrives as a 1-element list collection of single fastqs
    cid = find_coll("list")
    if cid:
        c = gx.gi.dataset_collections.show_dataset_collection(cid)
        dsid = (c["elements"][0].get("object") or {}).get("id")
        if dsid:
            return {"mode": "single", "input1": {"src": "hda", "id": dsid}}
    return None


def star_sj_output(gx, res):
    """Return the SJ.out.tab dataset id from a STAR run result."""
    for d in res.get("outputs", []):
        ds = gx.gi.datasets.show_dataset(d["id"])
        if "splice" in (ds.get("name") or "").lower() or "SJ.out" in (ds.get("name") or ""):
            return d["id"]
    return None


def extract_junctions(sj_text, species):
    j = JUNCTIONS[species]
    chrom = j["chrom"].lstrip("chr")
    a2 = tuple(j["alpha2_intron"]); gi = tuple(j["giant_intron"])
    a2_u = a2_m = gi_u = gi_m = 0
    a2_motif = gi_motif = None
    for line in sj_text.splitlines():
        c = line.split("\t")
        if len(c) < 9:
            continue
        if c[0].lstrip("chr") != chrom:
            continue
        intron = (int(c[1]), int(c[2]))
        uniq, multi, motif = int(c[6]), int(c[7]), int(c[4])
        if intron == a2:
            a2_u, a2_m, a2_motif = uniq, multi, motif
        elif intron == gi:
            gi_u, gi_m, gi_motif = uniq, multi, motif
    tot = a2_u + gi_u
    share = (a2_u / tot) if tot else None
    return {"alpha2_unique": a2_u, "alpha2_multi": a2_m, "alpha2_motif": a2_motif,
            "giant_unique": gi_u, "giant_multi": gi_m, "giant_motif": gi_motif,
            "alpha2_share_unique": share, "junction_reads_total": tot}


def extract_akap6(sj_text, species):
    """akap6 mAKAPα vs mAKAPβ from SJ.out.tab: α_marker is an α-only (upstream-of-β-start)
    junction, total is a shared downstream junction, β = total − α_marker (same subtraction as
    the zebrafish analysis). Coords in atlas/akap6_junctions.json. Returns None where undefined."""
    j = AKAP6.get(species)
    if not j:
        return None
    chrom = str(j["chrom"]).lstrip("chr")
    am = tuple(j["alpha_marker"]); tot_i = tuple(j["total"])
    amq = tuple(j["alpha_marker_qc"]) if j.get("alpha_marker_qc") else None
    counts = {}
    for line in sj_text.splitlines():
        c = line.split("\t")
        if len(c) < 9 or c[0].lstrip("chr") != chrom:
            continue
        counts[(int(c[1]), int(c[2]))] = int(c[6])  # unique-mapping reads
    alpha = counts.get(am, 0); total = counts.get(tot_i, 0)
    beta = max(total - alpha, 0)
    return {"alpha_marker": alpha, "alpha_marker_qc": (counts.get(amq, 0) if amq else None),
            "total": total, "beta": beta,
            "alpha_share": (alpha / total if total else None),
            "beta_share": (beta / total if total else None)}


def extract_pcnt(sj_text, species):
    """PCNT Pcnt B (big/kendrin, centrosomal) vs Pcnt S (short, striated-muscle NE-MTOC) from
    SJ.out.tab: b_marker is a Pcnt-B-only junction upstream of the internal Pcnt S start (M1143),
    total is a shared downstream junction, Pcnt S = total − b_marker (same subtraction as the
    akap6 mAKAPβ and the nesprin-1α2 analyses). b_marker_qc is an independent, further-upstream
    B-only junction for coverage/mappability QC. Coords in atlas/pcnt_junctions.json. Pcnt S is
    muscle-specific (Steinfeldt, Vergarajauregui et al., JCDD 2021). Returns None where undefined."""
    j = PCNT.get(species)
    if not j:
        return None
    chrom = str(j["chrom"]).lstrip("chr")
    bm = tuple(j["b_marker"]); tot_i = tuple(j["total"])
    bmq = tuple(j["b_marker_qc"]) if j.get("b_marker_qc") else None
    dn = [tuple(x) for x in j.get("downstream", [])]
    counts = {}
    for line in sj_text.splitlines():
        c = line.split("\t")
        if len(c) < 9 or c[0].lstrip("chr") != chrom:
            continue
        counts[(int(c[1]), int(c[2]))] = int(c[6])  # unique-mapping reads
    b = counts.get(bm, 0); total = counts.get(tot_i, 0)
    # the shared junctions (exon17->18 + downstream exon18->19,19->20,20->21) all carry BOTH
    # isoforms, so they should agree; their median is a coverage-robust "total" (immune to one
    # flaky junction and to 3'-coverage bias), and the spread is a per-sample QC.
    shared = [total] + [counts.get(d, 0) for d in dn]
    ss = sorted(shared); m = len(ss)
    total_robust = ss[m // 2] if m % 2 else (ss[m // 2 - 1] + ss[m // 2]) / 2
    mx = max(shared); mn = min(shared)
    spread = round((mx - mn) / mx, 3) if mx else None   # 0 = perfectly uniform; high = degraded/non-uniform
    s = max(total_robust - b, 0)
    return {"b_marker": b, "b_marker_qc": (counts.get(bmq, 0) if bmq else None),
            "total": total, "shared": shared, "total_robust": total_robust,
            "shared_spread": spread, "b_exceeds_shared": bool(b > total_robust),
            "pcnt_s": s,
            "pcnt_b_share": (min(b, total_robust) / total_robust if total_robust else None),
            "pcnt_s_share": (s / total_robust if total_robust else None)}


def advance(srr, species=None, layout=None, known=True):
    gx = GX()
    st = load(srr)
    if st is None:
        assert species, "first call needs --species"
        h = gx.new_history(f"atlas_{species}_{srr}")
        gx.set_history_objectstore(h["id"], gx.scratch_object_store_id())
        st = {"srr": srr, "species": species, "layout": layout or "single",
              "known": bool(known),
              "history_id": h["id"], "steps": {},
              "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        save(st)
        print(f"[init] history={h['id']} (scratch) known_junctions={bool(known)}")
    species = st["species"]
    steps = st["steps"]

    # guard: junction-coord assembly must equal the built-in STAR index assembly
    model_asm = JUNCTIONS[species]["assembly"]
    if model_asm != BUILTIN_ASSEMBLY.get(species):
        raise SystemExit(
            f"ASSEMBLY MISMATCH for {species}: junctions.json is {model_asm} but Galaxy's built-in "
            f"index is {BUILTIN_ASSEMBLY.get(species)}. Provide a history genome (GRCr8 FASTA) or "
            f"remap the junctions to the built-in assembly before running {species}.")

    # ---- step 1: fasterq-dump ----
    if "fasterq" not in steps:
        tool = gx.latest_tool("sra_tools/fasterq_dump")
        res = gx.run_tool(st["history_id"], tool, {
            "input|input_select": "accession_number", "input|accession": srr,
            "adv|split": "--split-3", "adv|skip_technical": "true"})
        steps["fasterq"] = {"job": res["jobs"][0]["id"], "tool": tool}
        save(st); print(f"[fasterq] launched job={steps['fasterq']['job']}"); return st
    fs = job_state(gx, steps["fasterq"]["job"])
    if fs != "ok":
        print(f"[fasterq] state={fs}"); return st
    if "fastq_ref" not in steps["fasterq"]:
        fq = get_reads(gx, st["history_id"], steps["fasterq"]["job"], st.get("layout", "single"))
        steps["fasterq"]["fastq_ref"] = fq; save(st); print(f"[fasterq] ok, reads={fq}")
    if not steps["fasterq"].get("fastq_ref"):
        print("[fasterq] ok but no fastq output found"); return st

    # ---- step 1b: upload known α2/giant junctions (non-canonical GC-AG needs forcing) ----
    if st.get("known") and "known_sj" not in steps:
        up = gx.gi.tools.paste_content(known_sj_text(species), st["history_id"], file_type="tabular")
        steps["known_sj"] = {"id": up["outputs"][0]["id"]}
        save(st); print(f"[known_sj] uploaded {up['outputs'][0]['id']}")

    # ---- step 2: RNA STAR ----
    if "star" not in steps:
        gd = resolve_genomedir(gx, species)
        tool = gx.latest_tool("rgrnastar/rna_star")
        ref = steps["fasterq"]["fastq_ref"]
        reads_in = ({"singlePaired|sPaired": "paired",
                     "singlePaired|input1": ref["input1"], "singlePaired|input2": ref["input2"]}
                    if ref.get("mode") == "paired" else
                    {"singlePaired|sPaired": "single", "singlePaired|input1": ref["input1"]})
        twopass = ({"twopass|twopassMode": "None --sjdbFileChrStartEnd",
                    "twopass|sj_precalculated": {"src": "hda", "id": steps["known_sj"]["id"]}}
                   if st.get("known") else
                   {"twopass|twopassMode": "Basic"})
        res = gx.run_tool(st["history_id"], tool, {
            **reads_in,
            "refGenomeSource|geneSource": "indexed",
            "refGenomeSource|GTFconditional|GTFselect": "without-gtf",
            "refGenomeSource|GTFconditional|genomeDir": gd,
            **twopass,
        })
        steps["star"] = {"job": res["jobs"][0]["id"], "genomeDir": gd, "known": bool(st.get("known")),
                         "outputs": [d["id"] for d in res.get("outputs", [])],
                         "sj_id": star_sj_output(gx, res)}
        save(st); print(f"[star] launched job={steps['star']['job']} genomeDir={gd} known={bool(st.get('known'))} sj={steps['star']['sj_id']}"); return st
    ss = job_state(gx, steps["star"]["job"])
    if ss != "ok":
        print(f"[star] state={ss}"); return st

    # ---- step 3: extract junctions ----
    sj_id = steps["star"].get("sj_id")
    if not sj_id:
        print("[star] ok but SJ.out.tab not found"); return st
    raw = gx.gi.datasets.download_dataset(sj_id)  # file_path=None -> returns content bytes
    sj_text = raw.decode("utf-8", "replace") if isinstance(raw, (bytes, bytearray)) else str(raw)
    res = extract_junctions(sj_text, species)
    st["result"] = res
    ak = extract_akap6(sj_text, species)      # mAKAPα/β usage from the same alignment (canonical junctions)
    if ak is not None:
        st["akap6"] = ak
    pc = extract_pcnt(sj_text, species)       # PCNT Pcnt B/Pcnt S from the same alignment (canonical junctions)
    if pc is not None:
        st["pcnt"] = pc
    st["completed"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    save(st)
    print(f"[done] {srr} α2={res['alpha2_unique']} (motif {res['alpha2_motif']}) "
          f"giant={res['giant_unique']} (motif {res['giant_motif']}) "
          f"α2_share={res['alpha2_share_unique']}")
    return st


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--srr", required=True)
    ap.add_argument("--species", default=None)
    ap.add_argument("--layout", choices=["single", "paired"], default=None)
    ap.add_argument("--no-known", dest="known", action="store_false",
                    help="do NOT force α2/giant via --sjdbFileChrStartEnd (legacy Basic 2-pass)")
    ap.set_defaults(known=True)
    args = ap.parse_args()
    advance(args.srr, args.species, args.layout, known=args.known)


if __name__ == "__main__":
    main()
