process VALIDATE_INPUTS_PROCESS {
    tag 'input validation'
    publishDir "${params.outdir}/validation", mode: 'copy', \
        saveAs: { filename -> filename.tokenize('/').last() }

    input:
    path samplesheet
    path metadata
    val metadata_present
    val expected_analysis_mode
    val expected_read_type

    output:
    path 'validation/validated_manifest.json', emit: manifest
    path 'validation/validated_samplesheet.csv', emit: samplesheet
    path 'validation/validation_summary.json', emit: summary
    path 'validation/validation_issues.tsv', emit: issues

    script:
    def metadataArg = metadata_present ? "--metadata ${metadata}" : ''
    def modeArg = expected_analysis_mode ? "--analysis-mode ${expected_analysis_mode}" : ''
    def readTypeArg = expected_read_type ? "--read-type ${expected_read_type}" : ''
    """
    python3 ${projectDir}/bin/gmp_input.py validate \\
      --samplesheet ${samplesheet} \\
      ${metadataArg} \\
      ${modeArg} ${readTypeArg} \\
      --denoiser ${params.amplicon_denoiser} \\
      --base-dir ${launchDir} \\
      --output-dir validation
    """
}

workflow VALIDATE_INPUTS {
    take:
    samplesheet
    metadata
    metadata_present
    expected_analysis_mode
    expected_read_type

    main:
    VALIDATE_INPUTS_PROCESS(samplesheet, metadata, metadata_present, expected_analysis_mode, expected_read_type)

    emit:
    manifest = VALIDATE_INPUTS_PROCESS.out.manifest
    samplesheet = VALIDATE_INPUTS_PROCESS.out.samplesheet
    summary = VALIDATE_INPUTS_PROCESS.out.summary
    issues = VALIDATE_INPUTS_PROCESS.out.issues
}
