process DIVERSITY_VIEW {
    tag "${analysis_mode} diversity dashboard"
    label 'process_low'
    publishDir "${params.outdir}/statistics", mode: 'copy', \
        saveAs: { filename -> "${analysis_mode}/${filename}" }

    input:
    val analysis_mode
    path feature_table
    path metadata

    output:
    path 'diversity_view/diversity_profile.html', emit: html
    path "diversity_view/${analysis_mode}.diversity_summary.json", emit: summary

    script:
    """
    mkdir -p diversity_view
    python3 ${projectDir}/bin/gmp_diversity_view.py \
      --feature-table ${feature_table} \
      --metadata ${metadata} \
      --group-column '${params.statistics_group_column}' \
      --alpha-view '${params.diversity_alpha_view}' \
      --beta-view '${params.diversity_beta_view}' \
      --output diversity_view/diversity_profile.html \
      --summary diversity_view/${analysis_mode}.diversity_summary.json
    """

    stub:
    """
    mkdir -p diversity_view
    touch diversity_view/diversity_profile.html
    echo '{}' > diversity_view/${analysis_mode}.diversity_summary.json
    """
}
