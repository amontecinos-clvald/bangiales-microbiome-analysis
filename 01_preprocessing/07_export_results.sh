#!/usr/bin/env bash
# Reconstructed portfolio workflow; not an archived historical script.
set -Eeuo pipefail
if [[ $# -ne 6 ]]; then
  echo "Usage: $0 TABLE.qza SEQUENCES.qza TAXONOMY.qza TREE.qza STATS.qza OUTPUT_DIR" >&2
  exit 2
fi
for cmd in qiime biom sha256sum realpath tee; do
  command -v "$cmd" >/dev/null || { echo "Missing dependency: $cmd" >&2; exit 1; }
done
inputs=()
for f in "${@:1:5}"; do
  [[ -f "$f" && -s "$f" ]] || { echo "Invalid input: $f" >&2; exit 1; }
  inputs+=("$(realpath "$f")")
done
out=$6
mkdir -- "$out" # Refuse existing output directories.
out=$(realpath "$out")
exec > >(tee "$out/run.log") 2>&1
trap 'echo "Export failed at line $LINENO" >&2' ERR
{
  date -u +'%Y-%m-%dT%H:%M:%SZ'
  echo 'Workflow: reconstructed QIIME 2 export'
  qiime info
  biom --version
  sha256sum "${inputs[@]}"
} > "$out/provenance.txt"
for f in "${inputs[@]}"; do
  qiime tools validate "$f"
done
names=(table sequences taxonomy tree stats)
for i in "${!names[@]}"; do
  qiime tools export --input-path "${inputs[$i]}" --output-path "$out/${names[$i]}"
done
biom convert -i "$out/table/feature-table.biom" -o "$out/table/otu_table.tsv" --to-tsv
for f in table/feature-table.biom table/otu_table.tsv sequences/dna-sequences.fasta taxonomy/taxonomy.tsv tree/tree.nwk stats/stats.tsv; do
  [[ -s "$out/$f" ]] || { echo "Missing or empty output: $f" >&2; exit 1; }
done
(cd "$out"; sha256sum table/feature-table.biom table/otu_table.tsv sequences/dna-sequences.fasta taxonomy/taxonomy.tsv tree/tree.nwk stats/stats.tsv provenance.txt > output_checksums.sha256)
echo 'Export completed. Feature reconciliation and biological filtering remain downstream.'
