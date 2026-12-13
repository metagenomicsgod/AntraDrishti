#!/usr/bin/env bash
# Download the benchmark mock communities from mockrobiota (Bokulich et al. 2016) into
# benchmarks/data/<mock>/ and record source URLs, sizes and SHA-256 checksums.
# Usage: bash benchmarks/fetch_mockrobiota.sh [mock-12 mock-20 ...]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
mocks=("$@"); [ ${#mocks[@]} -gt 0 ] || mocks=(mock-12 mock-20 mock-21 mock-22 mock-23)
reads_base=https://s3-us-west-2.amazonaws.com/mockrobiota/latest
meta_base=https://raw.githubusercontent.com/caporaso-lab/mockrobiota/master/data
fetch() {  # url destination
  curl -fsSL --retry 4 --retry-delay 5 --connect-timeout 30 -o "$2.part" "$1"
  mv "$2.part" "$2"
}
for mock in "${mocks[@]}"; do
  out="$here/data/$mock"; mkdir -p "$out"
  for item in \
      "$reads_base/$mock/mock-forward-read.fastq.gz|mock-forward-read.fastq.gz" \
      "$reads_base/$mock/mock-reverse-read.fastq.gz|mock-reverse-read.fastq.gz" \
      "$meta_base/$mock/silva/123/99-otus/expected-taxonomy.tsv|expected-taxonomy-silva123.tsv" \
      "$meta_base/$mock/greengenes/13-8/99-otus/expected-taxonomy.tsv|expected-taxonomy-gg13_8.tsv" \
      "$meta_base/$mock/source/expected-sequences.fasta|expected-sequences.fasta" \
      "$meta_base/$mock/source/taxonomy.tsv|source-taxonomy.tsv" \
      "$meta_base/$mock/sample-metadata.tsv|sample-metadata.tsv" \
      "$meta_base/$mock/dataset-metadata.tsv|dataset-metadata.tsv"; do
    url=${item%%|*}; name=${item##*|}
    if [ -s "$out/$name" ]; then echo "$mock/$name already present"; continue; fi
    if fetch "$url" "$out/$name"; then echo "$mock/$name downloaded"; else echo "$mock/$name NOT AVAILABLE ($url)"; rm -f "$out/$name.part"; fi
  done
  ( cd "$out" && for f in *; do [ -f "$f" ] && [ "$f" != checksums.tsv ] && printf '%s\t%s\t%s\n' "$f" "$(stat -c %s "$f")" "$(sha256sum "$f" | cut -d' ' -f1)"; done ) > "$out/checksums.tsv"
done
date -u +%Y-%m-%dT%H:%M:%SZ > "$here/data/downloaded_at.txt"
echo "done"
