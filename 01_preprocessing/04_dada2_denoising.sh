#!/usr/bin/env bash
# Bangiales microbiome portfolio: reconstructed DADA2 workflow.
# Historical parameters: truncation 250/220; maximum expected errors 2/3.
# Other defaults below are reconstruction choices, not verified historical settings.
set -Eeuo pipefail
if [[ $# -lt 2 || $# -gt 3 ]]; then
  echo "Usage: $0 demux-paired-end.qza output_directory [threads]" >&2; exit 2
fi
input=$1; output=$2; threads=${3:-8}
[[ $threads =~ ^[1-9][0-9]*$ ]] || { echo 'Invalid thread count' >&2; exit 2; }
command -v qiime >/dev/null || { echo 'Activate the QIIME 2 environment first' >&2; exit 1; }
[[ -f $input && -r $input ]] || { echo 'Missing input artifact' >&2; exit 1; }
[[ ! -e $output ]] || { echo 'Output already exists' >&2; exit 1; }
qiime tools validate "$input"
mkdir -p -- "$output"
exec > >(tee "$output/run.log") 2>&1
trap 'echo "Workflow failed at line $LINENO" >&2' ERR
trunc_f=${TRUNC_F:-250}; trunc_r=${TRUNC_R:-220}
maxee_f=${MAXEE_F:-2}; maxee_r=${MAXEE_R:-3}
trim_f=${TRIM_F:-0}; trim_r=${TRIM_R:-0}
{
  date -u +%FT%TZ
  qiime info
  printf 'input=%s\nthreads=%s\ntrunc_f=%s\ntrunc_r=%s\nmaxee_f=%s\nmaxee_r=%s\ntrim_f=%s\ntrim_r=%s\nchimera_method=consensus\n' "$input" "$threads" "$trunc_f" "$trunc_r" "$maxee_f" "$maxee_r" "$trim_f" "$trim_r"
  sha256sum -- "$input"
} > "$output/provenance.txt"
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs "$input" \
  --p-trunc-len-f "$trunc_f" --p-trunc-len-r "$trunc_r" \
  --p-trim-left-f "$trim_f" --p-trim-left-r "$trim_r" \
  --p-max-ee-f "$maxee_f" --p-max-ee-r "$maxee_r" \
  --p-chimera-method consensus --p-n-threads "$threads" \
  --o-table "$output/table.qza" \
  --o-representative-sequences "$output/rep-seqs.qza" \
  --o-denoising-stats "$output/denoising-stats.qza"
for artifact in table rep-seqs denoising-stats; do
  qiime tools validate "$output/$artifact.qza"
done
qiime metadata tabulate --m-input-file "$output/denoising-stats.qza" --o-visualization "$output/denoising-stats.qzv"
qiime feature-table summarize --i-table "$output/table.qza" --o-visualization "$output/table.qzv"
qiime tools validate "$output/denoising-stats.qzv"
qiime tools validate "$output/table.qzv"
sha256sum -- "$output"/*.qza "$output"/*.qzv > "$output/output_checksums.sha256"
printf 'Completed: %s\n' "$(date -u +%FT%TZ)"
