process LONGITUDINAL_STATISTICS {
    tag "${analysis_mode} change over time"
    label 'process_medium'
    publishDir "${params.outdir}/statistics", mode: 'copy', \
        saveAs: { filename -> "${analysis_mode}/${filename}" }

    input:
    val analysis_mode
    path feature_table
    path taxonomy
    path metadata
    // Faith PD and UniFrac exports from core phylogenetic diversity, or a placeholder file.
    path distances, stageAs: 'distances/*'

    output:
    path 'longitudinal/longitudinal.html', emit: html
    path "longitudinal/${analysis_mode}.longitudinal_summary.json", emit: summary
    path 'longitudinal/*.tsv', optional: true, emit: tables

    script:
    def order = params.timepoint_order ? "--timepoint-order '${params.timepoint_order}'" : ''
    def baseline = params.timepoint_baseline ? "--baseline '${params.timepoint_baseline}'" : ''
    def group_order = params.statistics_group_order ? "--group-order '${params.statistics_group_order}'" : ''
    """
    python3 ${projectDir}/bin/gmp_longitudinal.py \\
      --feature-table ${feature_table} --taxonomy ${taxonomy} --metadata ${metadata} \\
      --group-column '${params.statistics_group_column}' ${group_order} ${order} ${baseline} \\
      --distance-dir distances \\
      --rarefaction-depth ${params.qiime_sampling_depth} \\
      --permutations ${params.statistics_permutations} --seed ${params.statistics_seed} \\
      --output-dir longitudinal
    mv longitudinal/longitudinal_summary.json longitudinal/${analysis_mode}.longitudinal_summary.json
    """

    stub:
    """
    mkdir -p longitudinal
    touch longitudinal/longitudinal.html longitudinal/design.tsv
    echo '{"status": "NOT_AVAILABLE"}' > longitudinal/${analysis_mode}.longitudinal_summary.json
    """
}
