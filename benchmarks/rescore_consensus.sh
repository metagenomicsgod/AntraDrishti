#!/usr/bin/env bash
# Recompute the consensus taxonomy of finished benchmark runs with the current bin/gmp_taxonomy_consensus.py,
# from each run's per-database taxonomy tables (run outputs are only read), and score it as "consensus_v2".
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
for run in "$here"/results/mock-*/antradrishti_*; do
  r=$run/results/16s
  [ -s "$r/feature_table/feature_table/feature_table.tsv" ] || continue
  mock=$(basename "$(dirname "$run")"); pipe=$(basename "$run")
  out=$run/consensus_v2
  python3 -I "$repo/bin/gmp_taxonomy_consensus.py" \
    --input "silva=$r/taxonomy/silva_classifier/taxonomy/taxonomy.tsv" \
    --input "gtdb_ssu=$r/taxonomy/gtdb_r220/taxonomy/taxonomy.tsv" \
    --input "greengenes2=$r/taxonomy/greengenes2_2024_09_full_length/taxonomy/taxonomy.tsv" \
    --min-confidence 0.7 --output-dir "$out"
  table=$r/feature_table/feature_table/feature_table.tsv
  python3 -I "$here/score_mock.py" --label "$mock $pipe consensus_v2" --table "$table" \
    --sample "$(grep -m1 '^#OTU ID' "$table" | cut -f2)" --taxonomy "$out/consensus_taxonomy.tsv" \
    --taxonomy-column consensus_taxonomy --expected-taxonomy "$here/data/$mock/expected-taxonomy-silva123.tsv" \
    --rep-seqs "$r/denoise/qiime2/rep_seqs.qza" --expected-sequences "$here/data/$mock/expected-sequences.fasta" \
    --output "$here/results/scores/${mock}__${pipe}_consensus_v2.json"
done
