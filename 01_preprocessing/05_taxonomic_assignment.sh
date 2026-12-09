#!/usr/bin/env bash
# Reconstructed portfolio workflow; not an archived historical script amv.
# Usage: bash 05_taxonomic_assignment.sh rep-seqs.qza classifier.qza output_dir [jobs]
set -Eeuo pipefail
if (( $# < 3 || $# > 4 )); then
  echo 'Usage: bash 05_taxonomic_assignment.sh rep-seqs.qza classifier.qza output_dir [jobs]' >&2
  exit 2
fi
reads=$1; classifier=$2; out=$3; jobs=${4:-10}
for cmd in qiime sha256sum tee; do
  command -v "$cmd" >/dev/null || { echo "Missing dependency: $cmd" >&2; exit 1; }
done
[[ $jobs =~ ^[1-9][0-9]*$ ]] || { echo 'Jobs must be a positive integer' >&2; exit 2; }
for f in "$reads" "$classifier"; do
  [[ -f $f && -s $f && -r $f ]] || { echo "Invalid input: $f" >&2; exit 1; }
done
[[ ! -e $out ]] || { echo "Output already exists: $out" >&2; exit 1; }
mkdir -p -- "$out"
exec > >(tee -a "$out/run.log") 2>&1
trap 'echo "Failed at line $LINENO" >&2' ERR
{
  printf 'Started UTC: %s\n' "$(date -u +%FT%TZ)"
  printf 'Method: classify-sklearn\nJobs: %s\n' "$jobs"
  echo 'Classifier database, region and training provenance must be verified separately.'
  qiime info
  sha256sum -- "$reads" "$classifier"
} > "$out/provenance.txt"
qiime tools validate "$reads"
qiime tools validate "$classifier"
qiime feature-classifier classify-sklearn \
  --i-classifier "$classifier" \
  --i-reads "$reads" \
  --p-n-jobs "$jobs" \
  --o-classification "$out/taxonomy.qza"
qiime tools validate "$out/taxonomy.qza"
qiime metadata tabulate --m-input-file "$out/taxonomy.qza" --o-visualization "$out/taxonomy.qzv"
qiime tools export --input-path "$out/taxonomy.qza" --output-path "$out/exported"
[[ -s "$out/exported/taxonomy.tsv" ]]
(cd "$out" && sha256sum taxonomy.qza taxonomy.qzv exported/taxonomy.tsv > output_checksums.sha256)
printf 'Completed UTC: %s\n' "$(date -u +%FT%TZ)" >> "$out/provenance.txt"
echo 'Taxonomic assignment completed.'
