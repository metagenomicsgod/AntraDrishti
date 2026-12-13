include { QIIME2_16S_DENOISE } from '../modules/generic_16s/qiime2_denoise'
include { QIIME2_16S_TAXONOMY as SILVA_16S_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as GTDB_16S_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as GREENGENES2_16S_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as NCBI_16S_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { TAXONOMY_CONSENSUS } from '../modules/generic_16s/taxonomy_consensus'
include { QIIME2_TABLE_EXPORT as GENERIC_TABLE_EXPORT } from '../modules/generic_16s/table_export'
include { CUTADAPT_16S } from '../modules/generic_16s/cutadapt'

workflow GENERIC_16S_SHORT {
    take:
    libraries

    main:
    generic_libraries = libraries.filter { meta, files ->
        meta.analysis_mode == 'generic_16s' && meta.read_type == 'short'
    }
    generic_libraries.branch {
        trim: it[0].primer_status == 'present'
        ready: it[0].primer_status in ['already_trimmed', 'absent']
    }.set { primer_state }
    CUTADAPT_16S(primer_state.trim)
    // Single-end trimming emits one bare path; downstream steps expect a list of read files.
    trimmed_libraries = CUTADAPT_16S.out.reads
        .map { meta, reads -> tuple(meta, reads instanceof List ? reads : [reads]) }
    prepared_libraries = primer_state.ready.mix(trimmed_libraries)
    batch = prepared_libraries
        .map { meta, files ->
            def rows = [
                [library_id: meta.library_id, sample_id: meta.sample_id,
                 layout: meta.layout, r1: files[0].name,
                 r2: files.size() > 1 ? files[1].name : '',
                 bam: '', marker_type: meta.marker_type,
                 run_id: meta.run_id ?: '']
            ]
            tuple(rows[0], files)
        }
        .collect(flat: false)
        .map { entries ->
            tuple(entries.collect { it[0] }, entries.collectMany { it[1] as List })
        }

    QIIME2_16S_DENOISE(batch)
    GENERIC_TABLE_EXPORT(QIIME2_16S_DENOISE.out.table)

    SILVA_16S_TAXONOMY(
        QIIME2_16S_DENOISE.out.sequences,
        file(params.silva_classifier, checkIfExists: true)
    )
    taxonomy_tables = SILVA_16S_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('silva', table) }
    if (params.gtdb_ssu_classifier) {
        GTDB_16S_TAXONOMY(QIIME2_16S_DENOISE.out.sequences, file(params.gtdb_ssu_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(GTDB_16S_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('gtdb_ssu', table) })
    }
    if (params.greengenes2_classifier) {
        GREENGENES2_16S_TAXONOMY(QIIME2_16S_DENOISE.out.sequences, file(params.greengenes2_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(GREENGENES2_16S_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('greengenes2', table) })
    }
    if (params.ncbi_16s_classifier) {
        NCBI_16S_TAXONOMY(QIIME2_16S_DENOISE.out.sequences, file(params.ncbi_16s_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(NCBI_16S_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('ncbi_refseq_16s', table) })
    }
    consensus_input = taxonomy_tables.collect(flat: false).map { entries ->
        tuple(entries.collect { it[0] }, entries.collect { it[1] })
    }
    TAXONOMY_CONSENSUS(consensus_input)

    emit:
    asv_table = QIIME2_16S_DENOISE.out.table
    asv_table_tsv = GENERIC_TABLE_EXPORT.out.tsv
    rep_seqs = QIIME2_16S_DENOISE.out.sequences
    taxonomy = SILVA_16S_TAXONOMY.out.taxonomy
    consensus_taxonomy = TAXONOMY_CONSENSUS.out.consensus
    taxonomy_conflicts = TAXONOMY_CONSENSUS.out.conflicts
}
