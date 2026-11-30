#!/usr/bin/env bash
# OrthoFinder across the manifest proteomes (one protein per gene, results/<acc>/proteins.faa.gz,
# the same set eggNOG-mapper used). Runs on Raven in the OrthoFinder 2.5.5 container.
#
# Usage:  scripts/orthofinder.sh [NAME] [ACCESSION ...]
#         NAME defaults to "all"; with no accessions, every manifest row with proteins is used.
# Env:    THREADS (default 32), ATHREADS (default 8), SIF (container path)
# Output: data/orthofinder/<NAME>/input/<accession>.faa   (headers: first word, ':' -> '_')
#         data/orthofinder/<NAME>/out/Results_<NAME>/      (OrthoFinder results)
#         progress lines in the caller's stdout, ending with ORTHOFINDER_DONE or ORTHOFINDER_FAILED
set -uo pipefail
cd "$(dirname "$0")/.."

NAME=${1:-all}; shift || true
THREADS=${THREADS:-32}
ATHREADS=${ATHREADS:-8}
SIF=${SIF:-/home/shared/16TB_HDD_01/sr320/containers/orthofinder_2.5.5.sif}
BASE=$(readlink -f data)/orthofinder/$NAME

if [ $# -gt 0 ]; then
  accs=("$@")
else
  mapfile -t accs < <(grep -v '^#' manifest/species.tsv |
    awk -F'\t' 'NR==1{for(i=1;i<=NF;i++)h[$i]=i; next} {print $h["accession"]}')
fi

mkdir -p "$BASE/input"
n=0
for a in "${accs[@]}"; do
  src=results/$a/proteins.faa.gz
  [ -f "$src" ] || { echo "skip $a (no proteins.faa.gz)"; continue; }
  # First word of each header only; ':' would break Newick gene trees.
  zcat "$src" | awk '/^>/{split($1,w," "); gsub(":","_",w[1]); print w[1]; next} {print}' \
    > "$BASE/input/$a.faa"
  n=$((n + 1))
done
echo "[$(date '+%F %T')] $n proteomes in $BASE/input"

# -o must not exist yet; rerunning a name starts over.
rm -rf "$BASE/out"
ulimit -n "$(ulimit -Hn)" 2>/dev/null || true
if singularity exec --cleanenv -B /home/shared/16TB_HDD_01 "$SIF" \
     orthofinder -f "$BASE/input" -o "$BASE/out" -n "$NAME" -S diamond \
     -t "$THREADS" -a "$ATHREADS" > "$BASE/orthofinder.log" 2>&1; then
  echo "[$(date '+%F %T')] ORTHOFINDER_DONE $BASE/out/Results_$NAME"
else
  echo "[$(date '+%F %T')] ORTHOFINDER_FAILED (see $BASE/orthofinder.log)"
fi
