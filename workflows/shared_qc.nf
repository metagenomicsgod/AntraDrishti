include { FASTQC } from '../modules/shared/fastqc'
include { SAMTOOLS_QC } from '../modules/shared/samtools_qc'
include { MULTIQC } from '../modules/shared/multiqc'

workflow SHARED_QC {
    take:
    libraries

    main:
    libraries.branch {
        bam: it[0].bam
        fastq: !it[0].bam
    }.set { input_type }

    FASTQC(input_type.fastq)
    bam_files = input_type.bam.map { meta, files -> tuple(meta, files[0]) }
    SAMTOOLS_QC(bam_files)

    fastqc_files = FASTQC.out.archives.map { meta, files -> files }
        .mix(FASTQC.out.reports.map { meta, files -> files })
    samtools_files = SAMTOOLS_QC.out.reports.map { meta, files -> files }
    all_qc = fastqc_files.mix(samtools_files).collect()
    MULTIQC(all_qc)

    emit:
    report = MULTIQC.out.report
    data = MULTIQC.out.data
    fastqc = FASTQC.out.reports
    samtools = SAMTOOLS_QC.out.reports
}
