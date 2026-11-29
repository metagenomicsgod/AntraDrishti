process CUTADAPT_16S {
    tag "${meta.library_id}"
    label 'process_low'
    publishDir "${params.outdir}/16s/primer_trim", mode: 'copy', \
        saveAs: { filename -> "${meta.library_id}/${filename}" }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path('trimmed/*.fastq.gz'), emit: reads
    tuple val(meta), path('trimmed/cutadapt.json'), emit: report

    script:
    def prefix = meta.library_id
    if (!params.primer_forward) {
        error "${prefix}: primer_status=present requires --primer_forward"
    }
    if (reads.size() > 1 && !params.primer_reverse) {
        error "${prefix}: paired 16S trimming requires --primer_reverse"
    }
    def common = "--error-rate ${params.cutadapt_error_rate} --minimum-length ${params.cutadapt_min_length} --json trimmed/cutadapt.json"
    if (reads.size() > 1) {
        """
        mkdir -p trimmed
        cutadapt ${common} -g '${params.primer_forward}' -G '${params.primer_reverse}' \
          -o trimmed/${prefix}_R1.fastq.gz -p trimmed/${prefix}_R2.fastq.gz \
          ${reads[0]} ${reads[1]}
        """
    } else {
        """
        mkdir -p trimmed
        cutadapt ${common} -g '${params.primer_forward}' \
          -o trimmed/${prefix}.fastq.gz ${reads[0]}
        """
    }
}
