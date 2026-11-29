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
    normalized = input_type.fastq.mix(BAM_TO_FASTQ.out.reads)

    emit:
    libraries = normalized
    bam_conversion_metrics = BAM_TO_FASTQ.out.metrics
}
