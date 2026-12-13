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

    stub:
    def stubReads = reads instanceof List ? reads : [reads]
    def stubNames = stubReads.collect { it.name.replaceFirst(/\.(gz|bz2)\z/, '').replaceFirst(/\.(fastq|fq|txt|sam|bam)\z/, '') }.join(' ')
    """
    mkdir -p fastqc
    for n in ${stubNames}; do touch fastqc/\${n}_fastqc.zip fastqc/\${n}_fastqc.html; done
    echo 'stub: true' > versions_fastqc.yml
    """
}
