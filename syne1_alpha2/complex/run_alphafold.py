#!/usr/bin/env python3
"""Launch an AlphaFold2-multimer complex prediction on usegalaxy.eu and record the run.

Part 5 compute is offloaded to Galaxy (AlphaFold2 2.3.2, galaxy-australia). This builds a
multi-chain FASTA from construct files (repeat a file for a homodimer), creates a history
pinned to the SCRATCH object store (method-dev intermediates stay temporary), launches the
tool, and appends a run record to complex/galaxy_runs.json so any later session can poll it.

Example (human 1+1 interface-validation run):
  python3 complex/run_alphafold.py --name part5_human_1plus1 \
      --chains constructs/nesprin1a2_human_1_450.fasta constructs/akap6_human_585_1187.fasta \
      --db reduced --preds 1 --no-relax
"""
from __future__ import annotations
import argparse, json, sys, time
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from galaxy_client import GX  # noqa: E402

AF_TOOL = "toolshed.g2.bx.psu.edu/repos/galaxy-australia/alphafold2/alphafold/2.3.2+galaxy4"
RUNS = HERE / "galaxy_runs.json"


def read_seq(fp: Path) -> str:
    lines = fp.read_text().splitlines()
    return "".join(l.strip() for l in lines if l and not l.startswith(">"))


def clean_tag(fp: Path) -> str:
    return fp.stem


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--name", required=True)
    ap.add_argument("--chains", nargs="+", required=True,
                    help="construct FASTA paths in chain order (repeat a path for a homodimer); "
                         "relative to complex/ or absolute")
    ap.add_argument("--db", choices=["reduced", "full"], default="reduced")
    ap.add_argument("--preds", type=int, default=1, help="multimer predictions per model (×5 models)")
    ap.add_argument("--no-relax", action="store_true", help="skip AMBER relaxation (faster shakedown)")
    ap.add_argument("--max-template-date", default="2026-11-30")
    args = ap.parse_args()

    # build multi-chain FASTA (distinct headers; homodimer = same seq twice)
    recs, seen = [], {}
    for c in args.chains:
        fp = Path(c)
        if not fp.is_absolute():
            fp = HERE / c
        seq = read_seq(fp)
        tag = clean_tag(fp)
        seen[tag] = seen.get(tag, 0) + 1
        header = f"{tag}_copy{seen[tag]}" if args.chains.count(c) > 1 else tag
        recs.append((header, seq, len(seq)))
    fasta = "\n".join(f">{h}\n{s}" for h, s, _ in recs) + "\n"
    total = sum(n for _, _, n in recs)
    print(f"[fasta] {len(recs)} chains, {total} aa total:")
    for h, _, n in recs:
        print(f"    {h}: {n} aa")

    gx = GX()
    me = gx.whoami()
    hist = gx.new_history(f"{args.name}_AF2multimer")
    scratch = gx.scratch_object_store_id()
    gx.set_history_objectstore(hist["id"], scratch)
    print(f"[galaxy] user={me['username']} history={hist['id']} object_store={scratch}")

    inputs = {
        "fasta_or_text|input_mode": "textbox",
        "fasta_or_text|fasta_text": fasta,
        "dbs": args.db,
        "model_preset|selection": "multimer",
        "model_preset|num_multimer_predictions_per_model": str(args.preds),
        "advanced|max_template_date": args.max_template_date,
        "advanced|disable_amber_relax": "true" if args.no_relax else "false",
        "advanced|limit_model_outputs": "5",
        "outputs|confidence_scores": "true",
        "outputs|pae_csv": "true",
        "outputs|plots": "true",
    }
    res = gx.run_tool(hist["id"], AF_TOOL, inputs)
    jobs = res.get("jobs", [])
    job_id = jobs[0]["id"] if jobs else None
    out_ids = [d["id"] for d in res.get("outputs", [])]
    print(f"[launched] job={job_id} outputs={len(out_ids)}")

    record = {
        "name": args.name, "kind": "alphafold2_multimer", "tool_id": AF_TOOL,
        "history_id": hist["id"], "job_id": job_id, "output_dataset_ids": out_ids,
        "chains": [{"header": h, "len": n} for h, _, n in recs], "total_aa": total,
        "db": args.db, "preds_per_model": args.preds, "relax": not args.no_relax,
        "object_store": scratch, "launched_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "galaxy_url": f"https://usegalaxy.eu/histories/view?id={hist['id']}",
    }
    runs = json.loads(RUNS.read_text()) if RUNS.exists() else []
    runs.append(record)
    RUNS.write_text(json.dumps(runs, indent=2) + "\n")
    print(f"[recorded] {RUNS}  (job state will be queued; poll later)")
    print(json.dumps(record, indent=2))


if __name__ == "__main__":
    main()
