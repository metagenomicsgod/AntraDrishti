process ION_TARGET_REFERENCE_VALIDATE {
    tag 'Target Species reference validation'
    label 'process_low'
    publishDir "${params.outdir}/ion/target_species/reference_validation", mode: 'copy', \
        saveAs: { filename -> filename.contains('ion_target_reference_') ? filename.tokenize('/').last() : null }

    input:
    path reference
    path reference_metadata

    output:
    path reference, emit: reference
    path reference_metadata, emit: metadata
    path 'reference_validation/ion_target_reference_validation.json', emit: summary
    path 'reference_validation/ion_target_reference_issues.tsv', emit: issues

    script:
    """
    python3 ${projectDir}/bin/gmp_ion_reference.py validate \
      --reference ${reference} \
      --metadata ${reference_metadata} \
      --catalogue ${projectDir}/references/ion_target_species/panel_species.tsv \
      --output-dir reference_validation
    """

    stub:
    """
    mkdir -p reference_validation
    echo '{}' > reference_validation/ion_target_reference_validation.json
    touch reference_validation/ion_target_reference_issues.tsv
    """
}

process ION_TARGET_REFERENCE_INDEX {
    tag 'Target Species reference index'
    label 'process_medium'

    input:
    path reference

    output:
    path 'target_species_reference.mmi', emit: index

    script:
    """
    minimap2 -d target_species_reference.mmi ${reference}
    """

    stub:
    """
    touch target_species_reference.mmi
    """
}
