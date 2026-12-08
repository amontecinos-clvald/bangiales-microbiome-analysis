#!/usr/bin/env bash
# Reconstructed portfolio workflow; historical command not verified.
# Usage: bash 03_qiime_import.sh TRIMMED_DIR NEW_OUTPUT_DIR [PHRED_OFFSET]
set -Eeuo pipefail
shopt -s nullglob
[[ $# -ge 2 && $# -le 3 ]] || { echo 'Usage: bash 03_qiime_import.sh TRIMMED_DIR NEW_OUTPUT_DIR [33|64]' >&2; exit 2; }
command -v qiime >/dev/null || { echo 'Activate the QIIME 2 environment first.' >&2; exit 1; }
[[ -d "$1" ]] || { echo 'Input directory missing' >&2; exit 1; }
input=$(cd "$1" && pwd -P)
out=$2
phred=${3:-33}
[[ "$phred" == 33 || "$phred" == 64 ]] || { echo 'Invalid Phred offset' >&2; exit 2; }
[[ ! -e "$out" ]] || { echo 'Output already exists' >&2; exit 1; }
forward=("$input"/*_R1.fastq.gz)
reverse=("$input"/*_R2.fastq.gz)
[[ ${#forward[@]} -gt 0 && ${#forward[@]} -eq ${#reverse[@]} ]] || { echo 'Missing or unequal read pairs' >&2; exit 1; }
for f in "${forward[@]}"; do
  r=${f%_R1.fastq.gz}_R2.fastq.gz
  id=${f##*/}; id=${id%_R1.fastq.gz}
  [[ "$id" =~ ^[A-Za-z0-9][A-Za-z0-9._-]*$ && -s "$f" && -s "$r" && -r "$f" && -r "$r" ]] || { echo "Invalid sample or pair: $id" >&2; exit 1; }
  [[ "$f$r" != *$'\t'* && "$f$r" != *$'\n'* ]] || { echo 'Invalid path for TSV' >&2; exit 1; }
done
mkdir -- "$out"
exec > >(tee "$out/import.log") 2>&1
trap 'echo "Import workflow failed; inspect log." >&2' ERR
printf 'sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n' > "$out/manifest.tsv"
for f in "${forward[@]}"; do
  id=${f##*/}; id=${id%_R1.fastq.gz}
  printf '%s\t%s\t%s\n' "$id" "$f" "${f%_R1.fastq.gz}_R2.fastq.gz" >> "$out/manifest.tsv"
done
{
  printf 'UTC: %s\nSamples: %s\nPhred offset: %s\n' "$(date -u +%FT%TZ)" "${#forward[@]}" "$phred"
  qiime info
} > "$out/provenance.txt"
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path "$out/manifest.tsv" \
  --input-format "PairedEndFastqManifestPhred${phred}V2" \
  --output-path "$out/demux-paired-end.qza"
qiime tools validate "$out/demux-paired-end.qza"
qiime demux summarize --i-data "$out/demux-paired-end.qza" --o-visualization "$out/demux-summary.qzv"
[[ -s "$out/demux-paired-end.qza" && -s "$out/demux-summary.qzv" ]]
echo 'Import completed successfully.'
