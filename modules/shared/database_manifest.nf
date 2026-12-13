process VALIDATE_DATABASE_MANIFEST {
    tag 'database manifest validation'
    label 'process_low'
    publishDir "${params.outdir}/database_validation", mode: 'copy'

    input:
    path manifest
    val required_databases

    output:
    path 'database_validation/database_manifest_validation.json', emit: summary
    path 'database_validation/database_manifest_issues.tsv', emit: issues

    script:
    def requirements = required_databases.collect { "--require ${it}" }.join(' ')
    """
    python3 ${projectDir}/bin/gmp_database_manifest.py \
      --manifest ${manifest} ${requirements} \
      --base-dir ${launchDir} --output-dir database_validation
    """

    stub:
    """
    mkdir -p database_validation
    echo '{}' > database_validation/database_manifest_validation.json
    touch database_validation/database_manifest_issues.tsv
    """
}
