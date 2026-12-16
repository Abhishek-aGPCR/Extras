#!/usr/bin/env bash
# Fetch the RefSeq mRNA transcriptomes used for the ZIP7 guide off-target screen.
# Transcript sequences are assembly-independent; mm10/rn6 are used only because the newer
# mm39/rn7 assemblies do not ship the legacy refMrna.fa.gz. Usage: bash fetch_db.sh <outdir>
set -euo pipefail
OUT="${1:?usage: fetch_db.sh <outdir>}"
base="https://hgdownload.soe.ucsc.edu/goldenPath"
declare -A A=( [human]=hg38 [mouse]=mm10 [rat]=rn6 )
for sp in human mouse rat; do
  mkdir -p "$OUT/$sp"
  curl -fL -o "$OUT/$sp/refMrna.fa.gz" "$base/${A[$sp]}/bigZips/refMrna.fa.gz"
  gzip -t "$OUT/$sp/refMrna.fa.gz"
  echo "$sp (${A[$sp]}): $(zcat "$OUT/$sp/refMrna.fa.gz" | grep -c '^>') transcripts"
done
