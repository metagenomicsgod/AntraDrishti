process MULTIQC {
    tag 'run-level QC'
    label 'process_low'
    publishDir "${params.outdir}/multiqc", mode: 'copy'

    input:
    path qc_files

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
}
