#!/usr/bin/env bash
# Run every pipeline on every mock listed in settings.tsv, then score.
# Outputs: benchmarks/results/<mock>/<pipeline>/ and benchmarks/results/scores/*.json.
# Nextflow uses its own work directory (benchmarks/work) so the main work/ cache is untouched.
# Usage: bash benchmarks/run_benchmark.sh [mock ...]     (re-running resumes finished steps)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(dirname "$here")
res=$here/results
threads=${BENCH_THREADS:-$(nproc)}
silva=$repo/references/silva_classifier.qza
gtdb=$repo/references/classifiers/gtdb_r220.qza
gg2=$repo/references/classifiers/greengenes2_2024_09_full_length.qza
env_bin=$(dirname "$(ls "$HOME"/.cache/gut-microbiome-pipeline/conda/env-*/bin/qiime | head -1)")
want=" $* "
log() { echo "[$(date '+%H:%M:%S')] $*"; }

run_antradrishti() {  # mock denoiser pf pr tf tr trim
  local mock=$1 denoiser=$2 pf=$3 pr=$4 tf=$5 tr=$6 trim=$7
  local out=$res/$mock/antradrishti_$denoiser
  if [ -s "$out/results/16s/feature_table/feature_table/feature_table.tsv" ]; then log "$mock antradrishti_$denoiser already done"; return 0; fi
  mkdir -p "$out"
  local status=absent; [ "$pf" != "-" ] && status=present
  printf 'sample_id,library_id,r1,r2,bam,analysis_mode,marker_type,read_type,layout,platform,barcode,run_id,chip_type,primer_set,region,primer_status,control_type\n%s,%s,%s,%s,,generic_16s,16s,short,paired,illumina,,%s,,515F_806R,V4,%s,sample\n' \
    "${mock/-/}" "${mock/-/}" "$here/data/$mock/mock-forward-read.fastq.gz" "$here/data/$mock/mock-reverse-read.fastq.gz" "${mock^^}" "$status" > "$out/samplesheet.csv"
  python3 - "$out/params.json" <<PY
import json, sys
p = {"input": "$out/samplesheet.csv", "outdir": "$out/results", "analysis_mode": "generic_16s", "read_type": "short",
     "amplicon_denoiser": "$denoiser", "qiime_trunc_len_f": $tf, "qiime_trunc_len_r": $tr,
     "deblur_trim_length": ${trim/NA/0}, "run_picrust2": False, "phylogeny_method": "denovo",
     "silva_classifier": "$silva", "gtdb_ssu_classifier": "$gtdb", "greengenes2_classifier": "$gg2",
     "taxonomy_primary": "consensus", "max_cpus": $threads, "memory_medium": "12 GB", "memory_high": "16 GB"}
if "$pf" != "-":
    p["primer_forward"], p["primer_reverse"] = "$pf", "$pr"
json.dump(p, open(sys.argv[1], "w"), indent=1)
PY
  log "$mock antradrishti_$denoiser: starting Nextflow"
  local start=$(date +%s)
  ( cd "$repo" && source ./activate-linux.sh >/dev/null 2>&1; nextflow -q -c config/wsl-stable.config run main.nf -profile conda -resume \
      -w "$here/work" -params-file "$out/params.json" -with-trace "$out/execution_trace.tsv" -with-report "$out/execution_report.html" ) \
      > "$out/nextflow_stdout.txt" 2>&1
  local rc=$?
  echo "{\"wall_seconds\": $(( $(date +%s) - start )), \"exit_code\": $rc, \"threads\": $threads}" > "$out/runtime.json"
  log "$mock antradrishti_$denoiser: exit $rc after $(( $(date +%s) - start )) s"
}

run_qiime2() {  # mock pf pr tf tr
  local out=$res/$1/qiime2_standard
  if [ -s "$out/feature_table.tsv" ]; then log "$1 qiime2_standard already done"; return 0; fi
  log "$1 qiime2_standard: starting"
  ( export PATH=$env_bin:$PATH; bash "$here/qiime2_standard.sh" "$1" "$2" "$3" "$4" "$5" "$silva" "$out" "$threads" ) > "$res/$1/qiime2_standard.log" 2>&1
  log "$1 qiime2_standard: exit $?"
}

score_one() {  # mock label table taxonomy column repseqs
  local mock=$1 label=$2 table=$3 tax=$4 col=$5 seqs=$6
  [ -s "$table" ] || { log "$mock $label: no table to score"; return 0; }
  local sample; sample=$(grep -m1 '^#OTU ID' "$table" | cut -f2)
  mkdir -p "$res/scores"
  python3 -I "$here/score_mock.py" --label "$mock $label" --table "$table" --sample "$sample" --taxonomy "$tax" \
    --taxonomy-column "$col" --expected-taxonomy "$here/data/$mock/expected-taxonomy-silva123.tsv" \
    --rep-seqs "$seqs" --expected-sequences "$here/data/$mock/expected-sequences.fasta" \
    --output "$res/scores/${mock}__${label// /_}.json"
}

tail -n +2 "$here/settings.tsv" | awk -F'\t' 'BEGIN{OFS="\t"}{for(i=1;i<=NF;i++) if($i=="") $i="-"; print}' > "$res/.settings_rows.tsv"
while IFS=$'\t' read -r mock status pf pr tf tr trim note; do
  [ "$want" != "  " ] && [[ "$want" != *" $mock "* ]] && continue
  run_antradrishti "$mock" dada2 "$pf" "$pr" "$tf" "$tr" "$trim"
  [ "$trim" != "NA" ] && run_antradrishti "$mock" deblur "$pf" "$pr" "$tf" "$tr" "$trim"
  run_qiime2 "$mock" "$pf" "$pr" "$tf" "$tr"
  for d in dada2 deblur; do
    r=$res/$mock/antradrishti_$d/results/16s
    for col in consensus silva gtdb_ssu greengenes2; do
      score_one "$mock" "antradrishti_${d} ${col}" "$r/feature_table/feature_table/feature_table.tsv" \
        "$r/taxonomy_consensus/taxonomy_consensus/consensus_taxonomy.tsv" "${col}_taxonomy" "$r/denoise/qiime2/rep_seqs.qza"
    done
  done
  q=$res/$mock/qiime2_standard
  score_one "$mock" "qiime2_standard silva" "$q/feature_table.tsv" "$q/taxonomy.tsv" Taxon "$q/rep_seqs.qza"
done < "$res/.settings_rows.tsv"
log "all done"
