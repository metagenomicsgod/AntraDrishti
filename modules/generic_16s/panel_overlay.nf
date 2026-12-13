process PANEL_SPECIES_OVERLAY {
    tag 'Ion panel overlay on broad 16S taxonomy'
    label 'process_low'
    publishDir "${params.outdir}/16s/panel_overlay", mode: 'copy'

    input:
    path taxonomy
    path feature_table

    output:
    path 'panel_overlay/panel_species_detection.tsv', emit: table
    path 'panel_overlay/panel_detection_summary.json', emit: summary

    script:
    """
    python3 ${projectDir}/bin/gmp_panel_overlay.py \
      --taxonomy ${taxonomy} \
      --feature-table ${feature_table} \
      --catalogue ${projectDir}/references/ion_target_species/panel_species.tsv \
      --output-dir panel_overlay
    """

    stub:
    """
    mkdir -p panel_overlay
    touch panel_overlay/panel_species_detection.tsv
    echo '{}' > panel_overlay/panel_detection_summary.json
    """
}
