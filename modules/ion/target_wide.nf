process ION_TARGET_WIDE_TABLE {
    tag 'Target Species cohort matrix'
    label 'process_low'
    publishDir "${params.outdir}/ion/target_species", mode: 'copy'

    input:
    path reports, stageAs: 'target_reports/report??.tsv'
    path metadata

    output:
    path 'target_species/target_species_wide.tsv', emit: table
    path 'target_species/target_species_raw_counts.tsv', emit: raw_counts

    script:
    // One report arrives as a single path (iterating it would walk its folder names), several as a list.
    def inputs = (reports instanceof List ? reports : [reports]).collect { "--input ${it}" }.join(' ')
    """
    mkdir -p target_species
    python3 ${projectDir}/bin/gmp_target_wide.py ${inputs} \
      --metadata ${metadata} \
      --output target_species/target_species_wide.tsv \
      --raw-output target_species/target_species_raw_counts.tsv
    """

    stub:
    """
    mkdir -p target_species
    touch target_species/target_species_wide.tsv target_species/target_species_raw_counts.tsv
    """
}
