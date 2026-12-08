#!/usr/bin/env bash
# Reconstructed portfolio workflow; historical Cutadapt settings unverified.
# Usage: bash 02_primer_trimming.sh INPUT_DIR OUTPUT_DIR [THREADS]
# Input naming convention: SAMPLE_R1.fastq.gz / SAMPLE_R2.fastq.gz
set -Eeuo pipefail
shopt -s nullglob
[[ $# -ge 2 && $# -le 3 ]] || { echo 'Usage: script INPUT_DIR OUTPUT_DIR [THREADS]' >&2; exit 2; }
input=$1; output=$2; threads=${3:-8}
forward=${FORWARD_PRIMER:-CCTACGGGNGGCWGCAG}
reverse=${REVERSE_PRIMER:-GACTACHVGGGTATCTAATCC}
error_rate=${ERROR_RATE:-0.1}; overlap=${MIN_OVERLAP:-3}
command -v cutadapt >/dev/null || { echo 'Cutadapt not installed' >&2; exit 1; }
[[ $threads =~ ^[1-9][0-9]*$ ]] || exit 2
[[ -d $input && ! -e $output ]] || { echo 'Invalid input or existing output' >&2; exit 1; }
r1=("$input"/*_R1.fastq.gz); r2=("$input"/*_R2.fastq.gz)
(( ${#r1[@]} > 0 && ${#r1[@]} == ${#r2[@]} )) || { echo 'Missing or unequal read pairs' >&2; exit 1; }
for f in "${r1[@]}"; do
  [[ -s $f && -s ${f%_R1.fastq.gz}_R2.fastq.gz ]] || { echo "Missing mate: $f" >&2; exit 1; }
done
mkdir -- "$output"
mkdir -- "$output/trimmed" "$output/logs"
trap 'echo "Workflow failed; inspect logs" >&2' ERR
{
  date -u; cutadapt --version
  printf 'threads=%s\nforward=%s\nreverse=%s\nerror_rate=%s\nmin_overlap=%s\n' "$threads" "$forward" "$reverse" "$error_rate" "$overlap"
  echo 'Anchored 5-prime primers; untrimmed pairs retained; reconstructed settings.'
} > "$output/provenance.txt"
for f in "${r1[@]}"; do
  sample=${f##*/}; sample=${sample%_R1.fastq.gz}
  mate=${f%_R1.fastq.gz}_R2.fastq.gz
  cutadapt -j "$threads" -g "^$forward" -G "^$reverse" \
    -e "$error_rate" -O "$overlap" \
    -o "$output/trimmed/${sample}_R1.fastq.gz" \
    -p "$output/trimmed/${sample}_R2.fastq.gz" \
    "$f" "$mate" > "$output/logs/${sample}.log" 2>&1
  gzip -t "$output/trimmed/${sample}_R1.fastq.gz" "$output/trimmed/${sample}_R2.fastq.gz"
done
printf 'Completed pairs: %s\n' "${#r1[@]}" | tee "$output/completion.txt"
