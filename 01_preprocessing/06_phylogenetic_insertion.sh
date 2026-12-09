#!/usr/bin/env bash
# Reconstructed portfolio workflow; historical execution is not asserted.
# Usage: bash 06_phylogenetic_insertion.sh rep-seqs.qza table.qza reference.qza output_dir [threads]
set -Eeuo pipefail
[[ $# -ge 4 && $# -le 5 ]] || { echo "Usage: $0 rep-seqs.qza table.qza reference.qza output_dir [threads]" >&2; exit 2; }
seqs=$1; table=$2; reference=$3; out=$4; threads=${5:-20}
for cmd in qiime sha256sum tee date; do command -v "$cmd" >/dev/null || { echo "Missing dependency: $cmd" >&2; exit 1; }; done
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid thread count' >&2; exit 2; }
for f in "$seqs" "$table" "$reference"; do [[ -s $f ]] || { echo "Missing input: $f" >&2; exit 1; }; done
mkdir -- "$out"
exec > >(tee "$out/run.log") 2>&1
trap 'echo "Failed at line $LINENO" >&2' ERR
{
  printf 'Workflow: reconstructed SEPP insertion\nUTC: %s\nThreads: %s\n' "$(date -u +%FT%TZ)" "$threads"
  qiime info
  sha256sum -- "$seqs" "$table" "$reference"
} > "$out/provenance.txt"
for f in "$seqs" "$table" "$reference"; do qiime tools validate "$f"; done
qiime fragment-insertion sepp \
  --i-representative-sequences "$seqs" \
  --i-reference-database "$reference" \
  --p-threads "$threads" \
  --o-tree "$out/insertion-tree.qza" \
  --o-placements "$out/insertion-placements.qza"
# Preserve both retained and rejected features for downstream loss auditing.
qiime fragment-insertion filter-features \
  --i-table "$table" --i-tree "$out/insertion-tree.qza" \
  --o-filtered-table "$out/tree-matched-table.qza" \
  --o-removed-table "$out/tree-unmatched-table.qza"
for f in insertion-tree insertion-placements tree-matched-table tree-unmatched-table; do
  qiime tools validate "$out/$f.qza"
done
qiime tools export --input-path "$out/insertion-tree.qza" --output-path "$out/tree_export"
qiime tools export --input-path "$out/tree-matched-table.qza" --output-path "$out/matched_export"
qiime tools export --input-path "$out/tree-unmatched-table.qza" --output-path "$out/unmatched_export"
(cd "$out"; sha256sum -- ./*.qza > output_checksums.sha256)
echo 'Completed. Audit removed feature counts and read abundance before accepting the matched table.'

