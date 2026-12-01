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
# STAR built-in index: match the genomeDir option whose label contains one of these per species.
# The built-in index assembly MUST equal the assembly the junction coords were derived on
# (junctions.json), else SJ.out.tab coordinates won't line up. zebrafish/human/mouse match;
# rat does NOT (Galaxy has only rn6/Rnor_6.0, our model is GRCr8) -> needs a history genome or
# a coordinate remap before rat can run. Guarded in advance().
INDEX_HINT = {"zebrafish": ["danRer11"], "human": ["hg38"], "mouse": ["mm39"], "rat": ["rn6"]}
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
    for label, value, *_ in opts:
        if any(h.lower() in (label + value).lower() for h in INDEX_HINT[species]):
            return value
    raise LookupError(f"no built-in STAR index for {species}; options sample={[o[0] for o in opts[:3]]}")


def job_state(gx, job_id):
    return gx.gi.jobs.show_job(job_id).get("state")


def _is_fastq(ext):
    return "fastq" in (ext or "")


def first_fastq(gx, history_id, job_id):
    """Find the single-end fastq produced by fasterq-dump — as a dataset or inside a collection.
    Returns {'src':'hda','id':...} for a dataset or {'src':'hdca','id':...} for a collection."""
    job = gx.gi.jobs.show_job(job_id, full_details=True)
    # 1) direct dataset outputs
    for name, ref in (job.get("outputs") or {}).items():
        try:
            if _is_fastq(gx.gi.datasets.show_dataset(ref["id"]).get("extension")):
                return {"src": "hda", "id": ref["id"]}
        except Exception:
            pass
    # 2) output collections (list of fastq) — STAR accepts a collection as input1
    for name, ref in (job.get("output_collections") or {}).items():
        return {"src": "hdca", "id": ref["id"]}
    # 3) history scan: newest fastq dataset, else newest fastq collection
    contents = gx.gi.histories.show_history(history_id, contents=True)
    for d in reversed(contents):
        if d.get("history_content_type") == "dataset" and _is_fastq(d.get("extension")):
            return {"src": "hda", "id": d["id"]}
    for d in reversed(contents):
        if d.get("history_content_type") == "dataset_collection":
            return {"src": "hdca", "id": d["id"]}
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


def advance(srr, species=None):
    gx = GX()
    st = load(srr)
    if st is None:
        assert species, "first call needs --species"
        h = gx.new_history(f"atlas_{species}_{srr}")
        gx.set_history_objectstore(h["id"], gx.scratch_object_store_id())
        st = {"srr": srr, "species": species, "history_id": h["id"], "steps": {},
              "created": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
        save(st)
        print(f"[init] history={h['id']} (scratch)")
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
        fq = first_fastq(gx, st["history_id"], steps["fasterq"]["job"])
        steps["fasterq"]["fastq_ref"] = fq; save(st); print(f"[fasterq] ok, fastq={fq}")
    if not steps["fasterq"].get("fastq_ref"):
        print("[fasterq] ok but no fastq output found"); return st

    # ---- step 2: RNA STAR ----
    if "star" not in steps:
        gd = resolve_genomedir(gx, species)
        tool = gx.latest_tool("rgrnastar/rna_star")
        res = gx.run_tool(st["history_id"], tool, {
            "singlePaired|sPaired": "single",
            "singlePaired|input1": steps["fasterq"]["fastq_ref"],
            "refGenomeSource|geneSource": "indexed",
            "refGenomeSource|GTFconditional|GTFselect": "without-gtf",
            "refGenomeSource|GTFconditional|genomeDir": gd,
            "twopass|twopassMode": "Basic",
        })
        steps["star"] = {"job": res["jobs"][0]["id"], "genomeDir": gd,
                         "outputs": [d["id"] for d in res.get("outputs", [])],
                         "sj_id": star_sj_output(gx, res)}
        save(st); print(f"[star] launched job={steps['star']['job']} genomeDir={gd} sj={steps['star']['sj_id']}"); return st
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
    args = ap.parse_args()
    advance(args.srr, args.species)


if __name__ == "__main__":
    main()
