#!/usr/bin/env bash
# Pre-run Deblur trim length for one mock: merge the first 20,000 read pairs the way the pipeline does
# (cutadapt when primers are on the reads, then vsearch merge-pairs with its defaults, as q2-vsearch uses),
# and report the merge rate and merged-length percentiles. The trim length is the 5th percentile.
# Usage: deblur_trim.sh <mock> <primer_forward|-> <primer_reverse|-> <outdir>
set -euo pipefail
mock=$1; pf=$2; pr=$3; out=$4
here=$(cd "$(dirname "$0")" && pwd)
data=$here/data/$mock
mkdir -p "$out"; tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
{ zcat "$data/mock-forward-read.fastq.gz" || true; } | head -n 80000 > "$tmp/r1.fq"
{ zcat "$data/mock-reverse-read.fastq.gz" || true; } | head -n 80000 > "$tmp/r2.fq"
if [ "$pf" != "-" ]; then
  cutadapt -q 0 --error-rate 0.1 --minimum-length 50 -g "$pf" -G "$pr" \
    -o "$tmp/t1.fq" -p "$tmp/t2.fq" "$tmp/r1.fq" "$tmp/r2.fq" > /dev/null
  mv "$tmp/t1.fq" "$tmp/r1.fq"; mv "$tmp/t2.fq" "$tmp/r2.fq"
fi
vsearch --fastq_mergepairs "$tmp/r1.fq" --reverse "$tmp/r2.fq" --fastaout "$tmp/merged.fa" --quiet 2> /dev/null || true
pairs=$(awk 'END{print NR/4}' "$tmp/r1.fq")
awk '/^>/{if(l)print l;l=0;next}{l+=length($0)}END{if(l)print l}' "$tmp/merged.fa" | sort -n > "$tmp/len.txt"
merged=$(wc -l < "$tmp/len.txt")
pct() { [ "$merged" -gt 0 ] && sed -n "$(( (merged * $1 + 99) / 100 ))p" "$tmp/len.txt" || echo 0; }
p5=$(pct 5); p50=$(pct 50); p95=$(pct 95)
printf '{"mock": "%s", "pairs": %s, "merged": %s, "merge_rate": %s, "p5": %s, "p50": %s, "p95": %s, "deblur_trim_length": %s}\n' \
  "$mock" "$pairs" "$merged" "$(awk -v m="$merged" -v p="$pairs" 'BEGIN{printf "%.4f", (p ? m/p : 0)}')" "$p5" "$p50" "$p95" "$p5" \
  | tee "$out/$mock.deblur_trim.json"
