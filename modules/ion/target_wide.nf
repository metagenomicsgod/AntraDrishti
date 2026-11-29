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
    def inputs = reports.collect { "--input ${it}" }.join(' ')
    """
    mkdir -p target_species
    python3 ${projectDir}/bin/gmp_target_wide.py ${inputs} \
      --metadata ${metadata} \
      --output target_species/target_species_wide.tsv \
      --raw-output target_species/target_species_raw_counts.tsv
    """
}
