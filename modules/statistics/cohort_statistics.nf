process COHORT_STATISTICS {
    tag "${analysis_mode} cohort statistics"
    label 'process_medium'
    publishDir "${params.outdir}/statistics", mode: 'copy', \
        saveAs: { filename -> "${analysis_mode}/${filename}" }

    input:
    val analysis_mode
    path feature_table
    path metadata

    output:
    path 'cohort_statistics/alpha_diversity.tsv', emit: alpha
    path 'cohort_statistics/alpha_group_tests.tsv', emit: alpha_tests
    path 'cohort_statistics/bray_curtis.tsv', emit: bray_curtis
    path 'cohort_statistics/dispersion.tsv', emit: dispersion
    path 'cohort_statistics/feature_permutation_tests.tsv', emit: feature_tests
    path "cohort_statistics/${analysis_mode}.statistics_summary.json", emit: summary
    path 'contaminants/contaminant_flags.tsv', emit: contaminant_flags
    path "contaminants/${analysis_mode}.contaminant_summary.json", emit: contaminant_summary
    path 'contaminants/analysis_feature_table.tsv', emit: analysis_table

    script:
    """
    python3 ${projectDir}/bin/gmp_contaminants.py \
      --feature-table ${feature_table} --metadata ${metadata} \
      --prevalence-ratio ${params.contaminant_prevalence_ratio} \
      --abundance-ratio ${params.contaminant_abundance_ratio} \
      --min-control-prevalence ${params.contaminant_min_control_prevalence} \
      ${params.remove_contaminants ? '--remove' : ''} \
      --output-dir contaminants
    python3 ${projectDir}/bin/gmp_statistics.py \
      --feature-table contaminants/analysis_feature_table.tsv \
      --metadata ${metadata} \
      --group-column '${params.statistics_group_column}' \
      --permutations ${params.statistics_permutations} \
      --seed ${params.statistics_seed} \
      --min-group-size ${params.statistics_min_group_size} \
      --output-dir cohort_statistics
    mv cohort_statistics/statistics_summary.json \
      cohort_statistics/${analysis_mode}.statistics_summary.json
    mv contaminants/contaminant_summary.json \
      contaminants/${analysis_mode}.contaminant_summary.json
    """

    stub:
    """
    mkdir -p cohort_statistics contaminants
    touch cohort_statistics/alpha_diversity.tsv cohort_statistics/alpha_group_tests.tsv cohort_statistics/bray_curtis.tsv cohort_statistics/dispersion.tsv cohort_statistics/feature_permutation_tests.tsv
    echo '{}' > cohort_statistics/${analysis_mode}.statistics_summary.json
    touch contaminants/contaminant_flags.tsv contaminants/analysis_feature_table.tsv
    echo '{}' > contaminants/${analysis_mode}.contaminant_summary.json
    """
}
