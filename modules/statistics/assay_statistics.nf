process ASSAY_STATISTICS_INTERFACE {
    tag 'assay-aware statistics'
    label 'process_medium'
    publishDir "${params.outdir}/statistics", mode: 'copy'

    input:
    val analysis_mode
    path feature_tables, stageAs: 'feature_tables/input??/*'
    path metadata

    output:
    path 'statistics/statistics_input_manifest.json', emit: manifest

    script:
    def tableNames = feature_tables.collect { it.toString() }
    def payload = groovy.json.JsonOutput.toJson([analysis_mode: analysis_mode, feature_tables: tableNames, metadata: metadata.toString()])
    """
    mkdir -p statistics
    cat > statistics/statistics_input_manifest.json <<'JSON'
    ${payload}
    JSON
    """

    stub:
    """
    mkdir -p statistics
    echo '{}' > statistics/statistics_input_manifest.json
    """
}
