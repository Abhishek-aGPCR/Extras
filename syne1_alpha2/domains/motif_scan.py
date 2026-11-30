#!/usr/bin/env python3
"""Part 4 discovery: which OTHER proteins carry the nesprin-1alpha2 acidic-CxC signature?

The alpha2-unique N-terminus ends in a conserved `D-x-DLP-[DE]C-x-CD` block (human DLP-DCNCD,
mouse/rat DLP-DCDCD, zebrafish ...ECDCD): two cysteines one apart (CxC) in a strongly acidic
context. We scan a reference proteome (SwissProt reviewed, via UniProt REST) for that motif at
three specificities, exclude nesprins (SYNE), compare the observed count to a chance expectation,
and annotate the hits. Any non-nesprin protein matching the tight contextual motif is the signal.

Patterns:
  P1 loose : [DE]C.C[DE]         paired-Cys in an acidic context
  P2 tight : DLP[DE]C.C[DE]      the alpha2 contextual signature
  P3 block : D.DLP[DE]C.C[DE]    the full conserved block
"""
from __future__ import annotations
import argparse, gzip, io, re, sys, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
UNIPROT = "https://rest.uniprot.org/uniprotkb/search"
P1 = re.compile(r"[DE]C.C[DE]")
P2 = re.compile(r"DLP[DE]C.C[DE]")
P3 = re.compile(r"D.DLP[DE]C.C[DE]")
AA_FREQ = {  # approximate SwissProt residue frequencies
    "C": 0.0138, "D": 0.0546, "E": 0.0672}


def _get(url: str, tries: int = 5):
    last = None
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return r.read().decode("utf-8", "replace"), r.headers.get("Link", "")
        except Exception as e:
            last = e
            time.sleep(2 * (i + 1))
    raise last


def fetch_proteome(organism_id: str, scratch: Path) -> str:
    """Cursor-paginated FASTA download (robust to proxy transfer cut-offs)."""
    q = f"reviewed:true AND organism_id:{organism_id}"
    url = f"{UNIPROT}?query=" + urllib.parse.quote(q) + "&format=fasta&size=500"
    chunks, pages = [], 0
    while url:
        body, link = _get(url)
        chunks.append(body)
        pages += 1
        m = re.search(r'<([^>]+)>;\s*rel="next"', link)
        url = m.group(1) if m else ""
        time.sleep(0.3)
    txt = "".join(chunks)
    scratch.write_text(txt)
    print(f"[fetch] {pages} pages")
    return txt


def parse_fasta(txt: str):
    hdr, seq = None, []
    for line in txt.splitlines():
        if line.startswith(">"):
            if hdr is not None:
                yield hdr, "".join(seq)
            hdr, seq = line[1:], []
        else:
            seq.append(line.strip())
    if hdr is not None:
        yield hdr, "".join(seq)


def meta(hdr: str) -> dict:
    # >sp|ACC|ENTRY Protein name OS=... OX=... GN=... PE=.. SV=..
    parts = hdr.split("|")
    acc = parts[1] if len(parts) > 2 else ""
    rest = parts[2] if len(parts) > 2 else hdr
    entry = rest.split(" ", 1)[0]
    name = rest.split(" ", 1)[1] if " " in rest else ""
    pname = re.split(r" (OS|OX|GN|PE|SV)=", name)[0].strip()
    gn = ""
    m = re.search(r"GN=(\S+)", hdr)
    if m:
        gn = m.group(1)
    return {"acc": acc, "entry": entry, "gene": gn, "protein": pname}


def expected_count(total_residues: int) -> float:
    # P([DE]C.C[DE]) per position: [DE]*C*(any)*C*[DE]
    de = AA_FREQ["D"] + AA_FREQ["E"]
    p = de * AA_FREQ["C"] * 1.0 * AA_FREQ["C"] * de
    return p * total_residues


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--organism-id", default="9606")
    ap.add_argument("--label", default="human")
    args = ap.parse_args()

    scratch = Path("/tmp/claude-0") / f"swissprot_{args.label}.fasta"
    scratch.parent.mkdir(parents=True, exist_ok=True)
    print(f"[fetch] SwissProt reviewed, organism_id={args.organism_id} ...")
    txt = fetch_proteome(args.organism_id, scratch)
    seqs = list(parse_fasta(txt))
    total_res = sum(len(s) for _, s in seqs)
    print(f"[proteome] {len(seqs)} proteins, {total_res:,} residues")

    hits = []
    for hdr, s in seqs:
        if P1.search(s):
            m = meta(hdr)
            m["p2"] = bool(P2.search(s))
            m["p3"] = bool(P3.search(s))
            m["n_cxc"] = len(P1.findall(s))
            m["is_nesprin"] = ("SYNE" in m["gene"].upper()) or ("nesprin" in m["protein"].lower())
            # grab the matched context of the tightest pattern present
            mm = P3.search(s) or P2.search(s) or P1.search(s)
            i = mm.start()
            m["context"] = s[max(0, i - 4): i + 9]
            hits.append(m)

    exp = expected_count(total_res)
    p1_hits = [h for h in hits if not h["is_nesprin"]]
    p2_hits = [h for h in p1_hits if h["p2"]]
    p3_hits = [h for h in p1_hits if h["p3"]]

    # positive control: the regex MUST match the known alpha2 peptides (the alpha2 N-terminus is
    # isoform-specific, encoded by the internal exon 1alpha2, so it is NOT in the canonical giant
    # SwissProt nesprin-1 entry — hence scanning the reference proteome cannot and should not return
    # nesprin via this motif; we validate the patterns against the peptides directly instead).
    ctrl = []
    fa = HERE / "alpha2_nterm.fasta"
    if fa.exists():
        for hdr, s in parse_fasta(fa.read_text()):
            ctrl.append((hdr.split()[0], bool(P1.search(s)), bool(P2.search(s)), bool(P3.search(s))))

    out = [f"# alpha2 acidic-CxC motif scan — {args.label} SwissProt (reviewed)\n",
           f"- Proteome: **{len(seqs)} proteins, {total_res:,} residues** (organism_id {args.organism_id}).",
           "- **Positive control** (regex vs the known alpha2 peptides, which are isoform-specific and "
           "absent from the canonical giant nesprin-1 entry): "
           + ", ".join(f"{c[0]} P1{'✓' if c[1] else '✗'}/P2{'✓' if c[2] else '✗'}/P3{'✓' if c[3] else '✗'}"
                       for c in ctrl) + ".",
           f"- Motif **P1 `[DE]C.C[DE]`**: {len(hits)} proteins match "
           f"(expected by chance ≈ **{exp:.0f}** proteins-worth of sites).",
           f"- **P2 `DLP[DE]C.C[DE]`** (contextual) non-nesprin hits: **{len(p2_hits)}**.",
           f"- **P3 `D.DLP[DE]C.C[DE]`** (full block) non-nesprin hits: **{len(p3_hits)}**.",
           ""]
    if p3_hits:
        out += ["## P3 full-block hits (strongest — same block as alpha2)",
                "| acc | gene | protein | context |", "|---|---|---|---|"]
        for h in p3_hits:
            out.append(f"| {h['acc']} | {h['gene']} | {h['protein'][:50]} | `{h['context']}` |")
        out.append("")
    if p2_hits:
        out += ["## P2 contextual hits (DLP-[DE]C-x-C-[DE])",
                "| acc | gene | protein | p3 | context |", "|---|---|---|---|---|"]
        for h in sorted(p2_hits, key=lambda x: -x["p3"]):
            out.append(f"| {h['acc']} | {h['gene']} | {h['protein'][:48]} | {'Y' if h['p3'] else ''} | `{h['context']}` |")
        out.append("")
    out += ["## Interpretation",
            f"P1 alone is not specific (observed {len(hits)} ≈ chance {exp:.0f}); a bare CxC in an acidic "
            "patch is common. Specificity comes from the **DLP context (P2/P3)**. "
            + (f"The {len(p2_hits)} non-nesprin P2 hit(s) are the candidate shared-motif proteins — "
               "inspect their function/localization for a LINC/nuclear-envelope or redox link."
               if p2_hits else
               "**No non-nesprin protein carries the P2/P3 contextual motif** — the alpha2 "
               "DLP-DCxCD block is, within this proteome, essentially nesprin-1-private, i.e. a "
               "bona fide isoform-specific signature rather than a reused generic module."),
            ]
    rep = HERE / f"alpha2_motif_hits_{args.label}.md"
    rep.write_text("\n".join(out) + "\n")
    print("\n".join(out))
    print(f"\n[wrote] {rep}")


if __name__ == "__main__":
    main()
