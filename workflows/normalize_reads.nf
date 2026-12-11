include { BAM_TO_FASTQ } from '../modules/shared/bam_to_fastq'

workflow NORMALIZE_READS {
    take:
    libraries

    main:
    libraries.branch {
        bam: it[0].bam
        fastq: !it[0].bam
    }.set { input_type }

    bam_files = input_type.bam.map { meta, files -> tuple(meta, files[0]) }
    BAM_TO_FASTQ(bam_files)
    // A single-end BAM converts to one FASTQ, which Nextflow emits as a bare path.
    // Downstream steps expect a list of read files (as for FASTQ input), and
    // iterating a bare path walks its folder names instead, so always wrap it.
    converted = BAM_TO_FASTQ.out.reads
        .map { meta, reads -> tuple(meta, reads instanceof List ? reads : [reads]) }
    normalized = input_type.fastq.mix(converted)

    emit:
    libraries = normalized
    bam_conversion_metrics = BAM_TO_FASTQ.out.metrics
}
