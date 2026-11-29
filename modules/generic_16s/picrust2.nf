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
    set +e
    picrust2_pipeline.py \
      -s exported_sequences/dna-sequences.filtered.fasta \
      -i exported_table/feature-table.filtered.biom \
      -o picrust2/raw -p ${task.cpus} \
      > picrust2/picrust2.stdout.log 2> picrust2/picrust2.stderr.log
    picrust_status=\$?
    set -e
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
}
