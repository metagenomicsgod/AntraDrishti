process MULTIQC {
    tag 'run-level QC'
    label 'process_low'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    // FastQC names reports after the read file, so libraries sharing a file name need separate folders.
    path qc_files, stageAs: 'qc_inputs/input*/*'

    output:
    path 'multiqc_report.html', emit: report
    path 'multiqc_report_data', emit: data
    path 'versions_multiqc.yml', emit: versions

    script:
    """
    multiqc --force --filename multiqc_report.html .
    cat > versions_multiqc.yml <<-VERSIONS
    "${task.process}":
      multiqc: "\$(multiqc --version | awk '{print \$NF}')"
    VERSIONS
    """

    stub:
    """
    mkdir -p multiqc_report_data
    touch multiqc_report.html
    echo 'stub: true' > versions_multiqc.yml
    """
}
