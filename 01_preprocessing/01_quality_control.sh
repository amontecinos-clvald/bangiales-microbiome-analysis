#!/usr/bin/env bash
# Reconstructed portfolio workflow; not an archived original script.
# Usage: bash 01_quality_control.sh INPUT_DIR OUTPUT_DIR [THREADS]
set -Eeuo pipefail
shopt -s nullglob
[[ $# -ge 2 && $# -le 3 ]] || { echo "Usage: $0 INPUT_DIR OUTPUT_DIR [THREADS]" >&2; exit 2; }
input=$1
output=$2
threads=${3:-8}
[[ -d "$input" ]] || { echo 'Input directory not found' >&2; exit 2; }
[[ "$threads" =~ ^[1-9][0-9]*$ ]] || { echo 'Threads must be a positive integer' >&2; exit 2; }
for cmd in fastqc multiqc tee; do
  command -v "$cmd" >/dev/null || { echo "Missing dependency: $cmd" >&2; exit 2; }
done
files=("$input"/*.fastq.gz "$input"/*.fq.gz)
(( ${#files[@]} > 0 )) || { echo 'No compressed FASTQ files found' >&2; exit 2; }
for file in "${files[@]}"; do
  [[ -f "$file" && -r "$file" && -s "$file" ]] || { echo "Invalid input: $file" >&2; exit 2; }
done
# Refuse to overwrite an existing run.
mkdir -- "$output"
mkdir -- "$output/fastqc" "$output/multiqc"
exec > >(tee "$output/run.log") 2>&1
trap 'echo "ERROR at line $LINENO" >&2' ERR
printf 'Started (UTC): %s\n' "$(date -u +%FT%TZ)"
printf 'Input files: %s\nThreads: %s\n' "${#files[@]}" "$threads"
fastqc --version
multiqc --version
printf '%s\n' "${files[@]}" > "$output/input_files.txt"
fastqc -t "$threads" -o "$output/fastqc" "${files[@]}"
multiqc "$output/fastqc" -o "$output/multiqc"
[[ -s "$output/multiqc/multiqc_report.html" ]] || { echo 'MultiQC report missing' >&2; exit 1; }
printf 'Completed (UTC): %s\n' "$(date -u +%FT%TZ)"
