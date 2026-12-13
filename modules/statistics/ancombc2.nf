process ANCOMBC2_DIFFERENTIAL_ABUNDANCE {
    tag 'ANCOM-BC2 differential abundance'
    label 'process_medium'
    publishDir "${params.outdir}/statistics/ancombc2", mode: 'copy'

    input:
    path feature_table
    path taxonomy
    path metadata

    output:
    path 'ancombc2/ancombc2_results.tsv', emit: results
    path 'ancombc2/ancombc2_summary.json', emit: summary
    path 'ancombc2/ancombc2_report.html', emit: report

    script:
    def referenceArg = params.ancombc2_reference_level ? "--reference-level '${params.ancombc2_reference_level}'" : ''
    def contrastsArg = params.ancombc2_contrasts ? "--contrasts '${params.ancombc2_contrasts}'" : ''
    """
    mkdir -p ancombc2
    Rscript ${projectDir}/bin/gmp_ancombc2.R \
      --feature-table ${feature_table} \
      --taxonomy ${taxonomy} \
      --metadata ${metadata} \
      --group-column '${params.statistics_group_column}' \
      --min-group-size ${params.ancombc2_min_group_size} \
      --prevalence-cutoff ${params.ancombc2_prevalence_cutoff} \
      --alpha ${params.ancombc2_alpha} \
      --threads ${task.cpus} \
      --seed ${params.statistics_seed} \
      ${referenceArg} \
      ${contrastsArg} \
      --output-dir ancombc2
    """

    stub:
    """
    mkdir -p ancombc2
    touch ancombc2/ancombc2_results.tsv ancombc2/ancombc2_report.html
    echo '{}' > ancombc2/ancombc2_summary.json
    """
}
