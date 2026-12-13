process ION_TARGET_IMPORT {
    tag 'Target Species results'
    label 'process_low'
    publishDir "${params.outdir}/ion/target_species", mode: 'copy'

    input:
    path result_tables

    output:
    path 'target_species/target_species_canonical.tsv', emit: canonical
    path 'target_species/target_species_import_issues.tsv', emit: issues
    path 'target_species/target_species_import_summary.json', emit: summary

    script:
    def inputArgs = result_tables.collect { "--input ${it}" }.join(' ')
    """
    python3 ${projectDir}/bin/gmp_ion_target_import.py ${inputArgs} \\
      --output-dir target_species
    """

    stub:
    """
    mkdir -p target_species
    touch target_species/target_species_canonical.tsv target_species/target_species_import_issues.tsv
    echo '{}' > target_species/target_species_import_summary.json
    """
}
