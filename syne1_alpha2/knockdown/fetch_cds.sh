#!/usr/bin/env bash
# Fetch the SLC39A7/Slc39a7 (ZIP7) RefSeq CDS used for the pan-species knockdown design.
# Source: NCBI E-utilities (eutils.ncbi.nlm.nih.gov). Re-run to refresh knockdown/cds/.
set -euo pipefail
OUT="$(dirname "$0")/cds"; mkdir -p "$OUT"
EU="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
# accession -> output label
declare -A ACC=(
  [NM_006979.3]="human_SLC39A7_NM_006979.3"           # human isoform 1 (469 aa)
  [NM_008202.2]="mouse_Slc39a7_NM_008202.2"           # mouse (476 aa)
  [NM_001008885.2]="rat_Slc39a7_NM_001008885.2"       # rat (468 aa)
  [NM_001288777.2]="human_SLC39A7_isoform2_NM_001288777.2"  # human isoform 2 (344 aa)
)
for acc in "${!ACC[@]}"; do
  curl -gsS --max-time 90 "$EU?db=nuccore&id=${acc}&rettype=fasta_cds_na&retmode=text" \
    -o "$OUT/${ACC[$acc]}.fa"
  echo "fetched $acc -> ${ACC[$acc]}.fa"
done
