#!/usr/bin/env python3
"""Exhaustive transcriptome off-target scan for the ZIP7 miR-E guides.

For each 22-nt guide we search every RefSeq mRNA (human/mouse/rat) for the SENSE 22-mer
(= revcomp(guide) = what the antisense guide base-pairs) allowing <=3 mismatches. This is the
RNAi-relevant equivalent of a BLAST off-target screen: a near-perfect antisense match to an
unintended transcript is the cleavage-pathway off-target risk. We also flag whether the guide
seed (positions 2-8) is left intact (the higher-risk case) and map every mismatch to its guide
position.

Pigeonhole seeding: a 22-mer split into 4 blocks (6/6/5/5) can carry <=3 mismatches only if at
least one block is mismatch-free, so seeding on exact block hits and verifying the full window
finds ALL <=3-mismatch matches with no heuristic loss.

Run isolated (DB FASTAs are third-party; pass paths as args):
  python3 -I scan_offtargets.py constructs.json human.fa.gz mouse.fa.gz rat.fa.gz > results.json
"""
import sys, json, gzip

K = 3                                   # max mismatches
comp = str.maketrans("ACGT", "TGCA")
rc = lambda s: s.translate(comp)[::-1]
BLOCKS = [(0, 6), (6, 6), (12, 5), (17, 5)]   # (offset, len), covers 0..21


def mism(a, b, cap):
    m = []
    for j in range(22):
        if a[j] != b[j]:
            m.append(j)
            if len(m) > cap:
                return None
    return m


def iter_fasta(path):
    acc, seq = None, []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        for line in fh:
            if line[0] == ">":
                if acc is not None:
                    yield acc, "".join(seq)
                acc = line[1:].split()[0]
                seq = []
            else:
                seq.append(line.strip().upper())
        if acc is not None:
            yield acc, "".join(seq)


def scan_species(path, queries):
    # queries: list of dict(name, q=target22). returns name -> {(acc,start): mm_positions}
    hits = {d["name"]: {} for d in queries}
    for acc, seq in iter_fasta(path):
        if len(seq) < 22:
            continue
        for d in queries:
            q = d["q"]; H = hits[d["name"]]
            for off, ln in BLOCKS:
                sub = q[off:off + ln]
                start = seq.find(sub)
                while start != -1:
                    s = start - off
                    if 0 <= s and s + 22 <= len(seq):
                        key = (acc, s)
                        if key not in H:
                            m = mism(seq[s:s + 22], q, K)
                            if m is not None:
                                H[key] = m
                    start = seq.find(sub, start + 1)
    return hits


def guide_pos(j):               # target22 0-based index -> guide 1-based position (5'->3')
    return 22 - j


def main():
    cjson = sys.argv[1]
    dbs = {"human": sys.argv[2], "mouse": sys.argv[3], "rat": sys.argv[4]}
    data = json.load(open(cjson))
    queries = []
    for p in data["panel"]:
        g = p["miR_E_shRNAmir"]["guide22_5to3"].replace("U", "T")
        queries.append(dict(name=p["name"], guide22=g, q=rc(g)))      # q = sense target22
    c = data.get("control", {})
    if c.get("miR_E_shRNAmir"):
        g = c["miR_E_shRNAmir"]["guide22_5to3"].replace("U", "T")
        queries.append(dict(name="shSCR", guide22=g, q=rc(g)))
    qmap = {d["name"]: d for d in queries}

    out = {d["name"]: {"guide22": d["guide22"], "sense_target22": d["q"], "by_species": {}}
           for d in queries}
    for sp, path in dbs.items():
        res = scan_species(path, queries)
        for name, H in res.items():
            rows = []
            for (acc, s), m in H.items():
                gp = sorted(guide_pos(j) for j in m)
                seed_intact = not any(2 <= p <= 8 for p in gp)
                rows.append(dict(acc=acc, start=s, mm=len(m),
                                 mm_guide_pos=gp, seed_intact=seed_intact))
            rows.sort(key=lambda r: (r["mm"], not r["seed_intact"], r["acc"]))
            out[name]["by_species"][sp] = rows
    print(json.dumps(out, separators=(",", ":")))


if __name__ == "__main__":
    main()
