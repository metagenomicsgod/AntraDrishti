#!/usr/bin/env bash
# Comparator: the standard QIIME 2 workflow (moving-pictures style) on one mock.
# import -> [cutadapt trim-paired] -> dada2 denoise-paired -> classify-sklearn (SILVA, default confidence 0.7).
# Usage: qiime2_standard.sh <mock> <primer_forward|-> <primer_reverse|-> <trunc_f> <trunc_r> <silva_classifier> <outdir> <threads>
set -euo pipefail
mock=$1; pf=$2; pr=$3; tf=$4; tr=$5; classifier=$6; out=$7; threads=${8:-4}
here=$(cd "$(dirname "$0")" && pwd)
data=$here/data/$mock
mkdir -p "$out"
start=$(date +%s)
printf 'sample-id\tforward-absolute-filepath\treverse-absolute-filepath\n%s\t%s\t%s\n' \
  "$mock" "$data/mock-forward-read.fastq.gz" "$data/mock-reverse-read.fastq.gz" > "$out/manifest.tsv"
qiime tools import --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path "$out/manifest.tsv" --input-format PairedEndFastqManifestPhred33V2 --output-path "$out/demux.qza"
reads=$out/demux.qza
if [ "$pf" != "-" ]; then
  qiime cutadapt trim-paired --i-demultiplexed-sequences "$out/demux.qza" \
    --p-front-f "$pf" --p-front-r "$pr" --p-cores "$threads" --o-trimmed-sequences "$out/trimmed.qza"
  reads=$out/trimmed.qza
fi
qiime dada2 denoise-paired --i-demultiplexed-seqs "$reads" \
  --p-trunc-len-f "$tf" --p-trunc-len-r "$tr" --p-n-threads "$threads" \
  --o-table "$out/table.qza" --o-representative-sequences "$out/rep_seqs.qza" \
  --o-denoising-stats "$out/stats.qza" --o-base-transition-stats "$out/base_transition_stats.qza"
qiime feature-classifier classify-sklearn --i-classifier "$classifier" --i-reads "$out/rep_seqs.qza" \
  --p-n-jobs 1 --o-classification "$out/taxonomy.qza"
qiime tools export --input-path "$out/table.qza" --output-path "$out/export"
biom convert -i "$out/export/feature-table.biom" -o "$out/feature_table.tsv" --to-tsv
qiime tools export --input-path "$out/taxonomy.qza" --output-path "$out/export"
cp "$out/export/taxonomy.tsv" "$out/taxonomy.tsv"
echo "{\"mock\": \"$mock\", \"wall_seconds\": $(( $(date +%s) - start )), \"threads\": $threads, \"qiime2\": \"$(qiime --version | head -1)\"}" > "$out/runtime.json"
