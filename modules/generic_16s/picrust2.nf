process PICRUST2_FUNCTION {
    tag "PICRUSt2 predicted functional profile (${source_branch})"
    label 'process_high'
    publishDir "${params.outdir}/16s/function", mode: 'copy'

    input:
    val source_branch
    path table
    path sequences

    output:
    path 'picrust2', emit: results
    path 'picrust2.functional_summary.json', emit: summary

    script:
    """
    rm -rf exported_table exported_sequences picrust2
    mkdir -p exported_table exported_sequences picrust2/tables
    unzip -j ${table} '*/data/feature-table.biom' -d exported_table
    unzip -j ${sequences} '*/data/dna-sequences.fasta' -d exported_sequences
    python3 ${projectDir}/bin/gmp_picrust2_filter.py \
      --table exported_table/feature-table.biom \
      --sequences exported_sequences/dna-sequences.fasta \
      --output-table exported_table/feature-table.filtered.biom \
      --output-sequences exported_sequences/dna-sequences.filtered.fasta \
      --min-total-count ${params.picrust2_min_feature_count} \
      --min-prevalence ${params.picrust2_min_prevalence} \
      --max-features ${params.picrust2_max_features} \
      --summary picrust2/feature_filter_summary.json
    # Place ASVs in batches of 500 instead of PICRUSt2's fixed 5000 so epa-ng
    # memory stays bounded; placements are per-sequence and therefore unchanged.
    export GMP_REAL_EPA_NG=\$(command -v epa-ng)
    export GMP_EPA_NG_CHUNK_SIZE=500
    mkdir -p epa_ng_chunked
    cp ${projectDir}/bin/gmp_epa_ng_chunked.sh epa_ng_chunked/epa-ng
    chmod +x epa_ng_chunked/epa-ng
    export PATH="\$PWD/epa_ng_chunked:\$PATH"
    # PICRUSt2 2.6 needs >12 GB to read its reference trait tables and ~18 GB plus
    # swap for placement.  Run it under a hard memory cap so an overrun stops only
    # PICRUSt2 instead of crashing WSL (and Studio with every running analysis).
    export GMP_MEMORY_CAP_STATUS=picrust2/memory_cap_status.txt
    set +e
    bash ${projectDir}/bin/gmp_memory_capped.sh picrust2_pipeline.py \
      -s exported_sequences/dna-sequences.filtered.fasta \
      -i exported_table/feature-table.filtered.biom \
      -o picrust2/raw -p ${task.cpus} \
      > picrust2/picrust2.stdout.log 2> picrust2/picrust2.stderr.log
    picrust_status=\$?
    set -e
    if [[ \$picrust_status -ne 0 ]] && grep -q '^memory_cap_exceeded' picrust2/memory_cap_status.txt; then
      cap_gb=\$(awk -F'cap_mb=' '{split(\$2, a, " "); printf "%.1f", a[1] / 1024}' picrust2/memory_cap_status.txt)
      python3 ${projectDir}/bin/gmp_function_summary.py \
        --method PICRUSt2 --version 2.6.3 --evidence predicted \
        --source-branch '${source_branch}' \
        --unavailable-reason "PICRUSt2 was stopped because it needed more than the \${cap_gb} GB memory limit set to protect the computer. Taxonomy, diversity and Target Species results are unaffected. PICRUSt2 2.6 needs about 32 GB of memory (RAM plus swap); rerun on a machine with more memory or raise the WSL memory setting." \
        --output picrust2.functional_summary.json
      cp picrust2.functional_summary.json picrust2/picrust2.functional_summary.json
      exit 0
    fi
    if [[ \$picrust_status -ne 0 ]]; then
      if grep -q 'input sequences aligned poorly to reference sequences' picrust2/picrust2.stderr.log; then
        python3 ${projectDir}/bin/gmp_function_summary.py \
          --method PICRUSt2 --version 2.6.3 --evidence predicted \
          --source-branch '${source_branch}' \
          --unavailable-reason 'PICRUSt2 prediction was unavailable because no ASV met the reference-alignment threshold; review marker identity, primer trimming, and sequence quality.' \
          --output picrust2.functional_summary.json
        cp picrust2.functional_summary.json picrust2/picrust2.functional_summary.json
        exit 0
      fi
      cat picrust2/picrust2.stderr.log >&2
      exit \$picrust_status
    fi
    gzip -cd picrust2/raw/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz > picrust2/tables/ko_abundance.tsv
    gzip -cd picrust2/raw/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz > picrust2/tables/ec_abundance.tsv
    gzip -cd picrust2/raw/pathways_out/path_abun_unstrat.tsv.gz > picrust2/tables/metacyc_pathway_abundance.tsv
    gzip -cd picrust2/raw/EC_metagenome_out/weighted_nsti.tsv.gz > picrust2/tables/weighted_nsti.tsv
    add_descriptions.py -i picrust2/raw/KO_metagenome_out/pred_metagenome_unstrat.tsv.gz -m KO -o picrust2/tables/ko_abundance_annotated.tsv.gz
    add_descriptions.py -i picrust2/raw/EC_metagenome_out/pred_metagenome_unstrat.tsv.gz -m EC -o picrust2/tables/ec_abundance_annotated.tsv.gz
    add_descriptions.py -i picrust2/raw/pathways_out/path_abun_unstrat.tsv.gz -m METACYC -o picrust2/tables/metacyc_pathway_abundance_annotated.tsv.gz
    gzip -cd picrust2/tables/ko_abundance_annotated.tsv.gz > picrust2/tables/ko_abundance_annotated.tsv
    gzip -cd picrust2/tables/ec_abundance_annotated.tsv.gz > picrust2/tables/ec_abundance_annotated.tsv
    gzip -cd picrust2/tables/metacyc_pathway_abundance_annotated.tsv.gz > picrust2/tables/metacyc_pathway_abundance_annotated.tsv
    if [[ -f picrust2/raw/pathways_out/path_cov_unstrat.tsv.gz ]]; then
      gzip -cd picrust2/raw/pathways_out/path_cov_unstrat.tsv.gz > picrust2/tables/metacyc_pathway_coverage.tsv
      python3 ${projectDir}/bin/gmp_function_summary.py \
        --method PICRUSt2 --version 2.6.3 --evidence predicted \
        --source-branch '${source_branch}' \
        --input ko=picrust2/tables/ko_abundance.tsv \
        --input ec=picrust2/tables/ec_abundance.tsv \
        --input metacyc_pathway_abundance=picrust2/tables/metacyc_pathway_abundance.tsv \
        --input metacyc_pathway_coverage=picrust2/tables/metacyc_pathway_coverage.tsv \
        --audit-json picrust2/feature_filter_summary.json \
        --output picrust2.functional_summary.json
    else
      python3 ${projectDir}/bin/gmp_function_summary.py \
        --method PICRUSt2 --version 2.6.3 --evidence predicted \
        --source-branch '${source_branch}' \
        --input ko=picrust2/tables/ko_abundance.tsv \
        --input ec=picrust2/tables/ec_abundance.tsv \
        --input metacyc_pathway_abundance=picrust2/tables/metacyc_pathway_abundance.tsv \
        --audit-json picrust2/feature_filter_summary.json \
        --warning 'PICRUSt2 did not emit a MetaCyc pathway-coverage table; pathway abundance remains available.' \
        --output picrust2.functional_summary.json
    fi
    python3 ${projectDir}/bin/gmp_function_view.py \
      --method PICRUSt2 --evidence predicted \
      --table ko=picrust2/tables/ko_abundance_annotated.tsv \
      --table ec=picrust2/tables/ec_abundance_annotated.tsv \
      --table metacyc_pathway_abundance=picrust2/tables/metacyc_pathway_abundance_annotated.tsv \
      --output picrust2/functional_profile.html
    cp picrust2.functional_summary.json picrust2/picrust2.functional_summary.json
    """

    stub:
    """
    mkdir -p picrust2
    echo '{}' > picrust2.functional_summary.json
    """
}
