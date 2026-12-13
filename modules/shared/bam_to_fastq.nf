process BAM_TO_FASTQ {
    tag "${meta.library_id}"
    label 'process_medium'
    publishDir "${params.outdir}/normalized_reads", mode: 'copy', \
        saveAs: { filename -> "${meta.library_id}/${filename}" }

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path('normalized/*.fastq.gz'), emit: reads
    tuple val(meta), path('normalized/conversion_metrics.txt'), emit: metrics

    script:
    def prefix = meta.library_id
    if (meta.layout == 'paired') {
        """
        mkdir -p normalized
        samtools collate -@ ${task.cpus} -u -O ${bam} | \
          samtools fastq -@ ${task.cpus} -n \
            -1 normalized/${prefix}_R1.fastq.gz \
            -2 normalized/${prefix}_R2.fastq.gz \
            -0 /dev/null -s /dev/null -
        printf 'library_id\tlayout\tsource\n%s\tpaired\t%s\n' \
          '${prefix}' '${bam}' > normalized/conversion_metrics.txt
        """
    } else {
        """
        mkdir -p normalized
        samtools fastq -@ ${task.cpus} -n ${bam} | gzip -c > normalized/${prefix}.fastq.gz
        printf 'library_id\tlayout\tsource\n%s\tsingle\t%s\n' \
          '${prefix}' '${bam}' > normalized/conversion_metrics.txt
        """
    }

    stub:
    def stubOut = meta.layout == 'paired' \
        ? "normalized/${meta.library_id}_R1.fastq.gz normalized/${meta.library_id}_R2.fastq.gz" \
        : "normalized/${meta.library_id}.fastq.gz"
    """
    mkdir -p normalized
    for f in ${stubOut}; do printf '@r\nACGT\n+\nIIII\n' | gzip -c > \$f; done
    touch normalized/conversion_metrics.txt
    """
}
