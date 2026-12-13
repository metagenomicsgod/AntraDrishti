process MOCK_COMMUNITY_QUALITY {
    tag 'mock-community positive-control quality'
    label 'process_low'
    publishDir "${params.outdir}/quality/mock_community", mode: 'copy'

    input:
    path feature_table
    path taxonomy
    path expected_composition

    output:
    path 'mock_quality/mock_quality_summary.json', emit: summary
    path 'mock_quality/mock_quality_by_rank.tsv', emit: metrics
    path 'mock_quality/mock_quality_taxa.tsv', emit: taxa
    path 'mock_quality/mock_quality_report.html', emit: report

    script:
    """
    python3 ${projectDir}/bin/gmp_mock_quality.py \
      --feature-table ${feature_table} \
      --taxonomy ${taxonomy} \
      --expected-composition ${expected_composition} \
      --required-depth ${params.mock_taxonomy_depth} \
      --min-taxon-detection-rate ${params.mock_min_taxon_detection_rate} \
      --max-bray-curtis ${params.mock_max_bray_curtis} \
      --min-observed-relative-abundance ${params.mock_min_observed_relative_abundance} \
      --output-dir mock_quality
    """

    stub:
    """
    mkdir -p mock_quality
    echo '{}' > mock_quality/mock_quality_summary.json
    touch mock_quality/mock_quality_by_rank.tsv mock_quality/mock_quality_taxa.tsv mock_quality/mock_quality_report.html
    """
}
