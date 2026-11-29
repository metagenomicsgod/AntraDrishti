process FASTQC {
    tag "${meta.library_id}"
    label 'process_low'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('fastqc/*_fastqc.zip'), emit: archives
    tuple val(meta), path('fastqc/*_fastqc.html'), emit: reports
    path 'versions_fastqc.yml', emit: versions

    script:
    def inputFiles = reads instanceof List ? reads.join(' ') : reads
    """
    mkdir -p fastqc
    fastqc --threads ${task.cpus} --outdir fastqc ${inputFiles}
    cat > versions_fastqc.yml <<-VERSIONS
    "${task.process}":
      fastqc: "\$(fastqc --version 2>&1 | sed 's/FastQC v//')"
    VERSIONS
    """
}
