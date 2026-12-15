#!/usr/bin/env python3
"""Search the Gimpel et al. 2017 Nesprin-1a BioID hit list (Data S1) for the
candidate zinc-switch regulators and a panel of controls.

Paper : Gimpel et al., Curr Biol 2017, 27(19):2999-3009  doi:10.1016/j.cub.2017.08.031
        (PMID 28966089; PMC5640514). BioID bait = Nesprin-1a in C2C12 (myoblast -> myotube).
Data S1: supplementary spreadsheet mmc5.xlsx, Elsevier open access, PII S0960982217310692.
        471 proteins; columns include per-protein +DOX/-DOX ratios in myoblasts (MB) and
        myotubes (MT), their ratio MT/MB, peptide/PSM counts, coverage.

This script does NOT bundle Data S1 (it is the publisher's file). Download it yourself and
pass the path; only the extracted numeric values are written to the results JSON.

Usage (run isolated; the xlsx is third-party data, so pass its path as an argument):
    python3 -I complex/gimpel2017_bioid_check.py /path/to/Data_S1_mmc5.xlsx > complex/gimpel2017_bioid_results.json

Requires: openpyxl.
"""
import sys, json
import openpyxl

COL = {"uniprot": 0, "desc": 1, "gene": 2, "mb": 3, "mt": 4,
       "sd_mb": 5, "sd_mt": 6, "mt_mb": 7, "cov": 8, "pep": 9, "psm": 10}


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def load(path):
    wb = openpyxl.load_workbook(path, read_only=True, data_only=True)
    ws = wb.worksheets[0]
    rows = [list(r) for r in ws.iter_rows(values_only=True)]
    hdr_i = next(i for i, r in enumerate(rows)
                 if r and str(r[0]).strip() == "Uniprot Accession")
    data = [r for r in rows[hdr_i + 1:]
            if r and (r[0] not in (None, "") or r[2] not in (None, ""))]
    return data


def gene_tokens(row):
    g = str(row[COL["gene"]] or "")
    return {p.strip().lower() for p in g.replace(",", ";").split(";")}


def record(row, rank):
    g = lambda k: row[COL[k]]
    return {
        "gene": g("gene"), "uniprot": g("uniprot"),
        "description": str(g("desc") or "")[:70],
        "mb_ratio": num(g("mb")), "mt_ratio": num(g("mt")),
        "sd_mb": num(g("sd_mb")), "sd_mt": num(g("sd_mt")),
        "mt_over_mb": num(g("mt_mb")), "coverage_pct": num(g("cov")),
        "peptides": g("pep"), "psms": g("psm"),
        "rank_by_myotube_ratio": rank,
    }


def main():
    path = sys.argv[1]
    data = load(path)
    # rank every protein by myotube (+DOX/-DOX) ratio, descending
    order = sorted(range(len(data)),
                   key=lambda i: (num(data[i][COL["mt"]]) if num(data[i][COL["mt"]]) is not None else -1e9),
                   reverse=True)
    rank_of = {i: r + 1 for r, i in enumerate(order)}

    def find_gene(symbol):
        s = symbol.lower()
        for i, r in enumerate(data):
            if s in gene_tokens(r):
                return record(r, rank_of[i])
        return None

    n_total = len(data)
    n_enriched = sum(1 for r in data if (num(r[COL["mt_mb"]]) or 0) > 1)

    zip_family = ["Slc39a%d" % k for k in range(1, 15)]
    znt_family = ["Slc30a%d" % k for k in range(1, 11)]
    zinc_present = [g for g in (zip_family + znt_family) if find_gene(g)]
    zinc_absent = [g for g in (zip_family + znt_family) if not find_gene(g)]

    controls = ["Syne1", "Akap9", "Akap6", "Klc1", "Klc2", "Kif5b",
                "Pcm1", "Cep170", "Pcnt", "Cdk5rap2", "Sun1", "Sun2"]

    out = {
        "source": {
            "paper": "Gimpel et al., Curr Biol 2017",
            "doi": "10.1016/j.cub.2017.08.031",
            "pmid": "28966089", "pmc": "PMC5640514",
            "data_s1": "mmc5.xlsx (Elsevier open access, PII S0960982217310692)",
            "bait": "Nesprin-1a (BioID) in C2C12 myoblast->myotube",
        },
        "totals": {
            "proteins_listed": n_total,
            "myotube_enriched_MTMB_gt1": n_enriched,
            "note": "The paper reports 446 proteins 'preferentially associated with "
                    "Nesprin-1a in myotubes'; this equals the count with MT/MB > 1.",
        },
        "primary_zip7": find_gene("Slc39a7"),
        "ck2_subunits": [r for r in (find_gene("Csnk2a1"), find_gene("Csnk2a2"),
                                     find_gene("Csnk2b")) if r],
        "zinc_transporter_family": {
            "searched": zip_family + znt_family,
            "present": zinc_present,
            "absent": zinc_absent,
            "note": "Only the importer ZIP7 (Slc39a7) is detected; the loader ZnT7 "
                    "(Slc30a7) and all other SLC30/SLC39 members are absent.",
        },
        "controls": {c: find_gene(c) for c in controls},
        "caveats": "BioID reports proximity + labelable-lysine accessibility, not complex "
                   "membership. ZIP7/CK2 are weak-to-moderate, myotube-enriched hits "
                   "(MT/MB ~1.1-1.4). Absence (e.g. ZnT7) does not prove absence in vivo.",
    }
    print(json.dumps(out, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
