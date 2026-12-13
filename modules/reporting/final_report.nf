process FINAL_PROVENANCE_REPORT {
    tag 'final provenance report'
    label 'process_low'
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path result_files, stageAs: 'report_inputs/input??/*'

    output:
    path 'gut_microbiome_report.json', emit: report
    path 'gut_microbiome_report.html', emit: html

    script:
    """
    python3 ${projectDir}/bin/gmp_report.py \
      --results . \
      --output gut_microbiome_report.json \
      --html gut_microbiome_report.html
    """

    stub:
    """
    echo '{}' > gut_microbiome_report.json
    touch gut_microbiome_report.html
    """
}
