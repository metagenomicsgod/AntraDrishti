process RUN_PROVENANCE {
    tag 'run provenance manifest'
    label 'process_low'
    cache false
    publishDir "${params.outdir}", mode: 'copy'

    input:
    val parameters_json
    path database_manifest

    output:
    path 'run_provenance.json', emit: manifest

    script:
    """
    cat > parameters.json <<'PARAMETERS'
    ${parameters_json}
    PARAMETERS
    python3 ${projectDir}/bin/gmp_provenance.py \
      --project ${projectDir} \
      --parameter-file parameters.json \
      --database-manifest ${database_manifest} \
      --output run_provenance.json
    """

    stub:
    """
    echo '{}' > run_provenance.json
    """
}
