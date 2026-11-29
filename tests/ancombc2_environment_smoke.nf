nextflow.enable.dsl = 2

params.outdir = params.outdir ?: 'tests/smoke/ancombc2-environment'

process ANCOMBC2_ENVIRONMENT_CHECK {
    tag 'ANCOM-BC2 environment compatibility'
    label 'process_low'
    conda "${projectDir}/../envs/ancombc2.yml"
    publishDir params.outdir, mode: 'copy'

    output:
    path 'ancombc2_environment.txt'
    path 'ancombc2_report_smoke'

    script:
    """
    Rscript ${projectDir}/ancombc2_environment_check.R > ancombc2_environment.txt
    grep -Fxq 'ANCOMBC=2.12.0' ancombc2_environment.txt
    grep -Fxq 'MIA=1.18.0' ancombc2_environment.txt
    grep -Fxq 'PHYLOSEQ=1.54.0' ancombc2_environment.txt
    grep -Fxq 'MICROBIOME=1.32.0' ancombc2_environment.txt
    grep -Fxq 'RBIOM=2.2.1' ancombc2_environment.txt
    grep -Fxq 'RBIOM_UNIFRAC_EXPORT=PASS' ancombc2_environment.txt
    grep -Fxq 'ANCOMBC_DATA_SANITY_CHECK=PASS' ancombc2_environment.txt
    Rscript ${projectDir}/../bin/gmp_ancombc2.R \
      --report-self-test \
      --output-dir ancombc2_report_smoke
    test -s ancombc2_report_smoke/ancombc2_report.html
    test -s ancombc2_report_smoke/ancombc2_summary.json
    grep -Fq 'width:100%' ancombc2_report_smoke/ancombc2_report.html
    grep -Fq 'Test organism' ancombc2_report_smoke/ancombc2_report.html
    """
}

workflow {
    ANCOMBC2_ENVIRONMENT_CHECK()
}
