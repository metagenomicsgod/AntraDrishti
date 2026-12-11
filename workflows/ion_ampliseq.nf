include { QIIME2_ION_16S } from '../modules/ion/qiime2_16s'
include { QIIME2_ION_ORIENT_ASVS } from '../modules/ion/orient_asvs'
include { ION_TARGET_IMPORT } from '../modules/ion/target_import'
include { ION_TARGET_MAPPING } from '../modules/ion/target_mapping'
include { ION_TARGET_REFERENCE_VALIDATE; ION_TARGET_REFERENCE_INDEX } from '../modules/ion/target_reference'
include { QIIME2_16S_TAXONOMY as ION_SILVA_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as ION_GTDB_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as ION_GREENGENES2_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { QIIME2_16S_TAXONOMY as ION_NCBI_TAXONOMY } from '../modules/generic_16s/taxonomy'
include { TAXONOMY_CONSENSUS as ION_TAXONOMY_CONSENSUS } from '../modules/generic_16s/taxonomy_consensus'
include { QIIME2_TABLE_EXPORT as ION_TABLE_EXPORT } from '../modules/generic_16s/table_export'

workflow ION_AMPLISEQ {
    take:
    libraries

    main:
    ion16s = libraries
        .filter { meta, files -> meta.analysis_mode == 'combined_16s_target_panel' && meta.marker_type == '16s' }
        .map { meta, files ->
            def rows = [[library_id: meta.library_id, sample_id: meta.sample_id,
                         layout: 'single', r1: files[0].name, r2: '', bam: '',
                         marker_type: meta.marker_type, run_id: meta.run_id ?: '']]
            tuple(rows[0], files)
        }
        .collect(flat: false)
        .map { entries ->
            tuple(entries.collect { it[0] }, entries.collectMany { it[1] as List })
        }
    QIIME2_ION_16S(ion16s)
    // Every downstream 16S step uses the oriented, de-duplicated ASVs.
    QIIME2_ION_ORIENT_ASVS(
        QIIME2_ION_16S.out.table,
        QIIME2_ION_16S.out.sequences,
        file(params.silva_classifier, checkIfExists: true)
    )
    oriented_table = QIIME2_ION_ORIENT_ASVS.out.table
    oriented_sequences = QIIME2_ION_ORIENT_ASVS.out.sequences
    ION_TABLE_EXPORT(oriented_table)

    ION_SILVA_TAXONOMY(oriented_sequences, file(params.silva_classifier, checkIfExists: true))
    taxonomy_tables = ION_SILVA_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('silva', table) }
    if (params.gtdb_ssu_classifier) {
        ION_GTDB_TAXONOMY(oriented_sequences, file(params.gtdb_ssu_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(ION_GTDB_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('gtdb_ssu', table) })
    }
    if (params.greengenes2_classifier) {
        ION_GREENGENES2_TAXONOMY(oriented_sequences, file(params.greengenes2_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(ION_GREENGENES2_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('greengenes2', table) })
    }
    if (params.ncbi_16s_classifier) {
        ION_NCBI_TAXONOMY(oriented_sequences, file(params.ncbi_16s_classifier, checkIfExists: true))
        taxonomy_tables = taxonomy_tables.mix(ION_NCBI_TAXONOMY.out.taxonomy_tsv.map { table -> tuple('ncbi_refseq_16s', table) })
    }
    consensus_input = taxonomy_tables.collect(flat: false).map { entries ->
        tuple(entries.collect { it[0] }, entries.collect { it[1] })
    }
    ION_TAXONOMY_CONSENSUS(consensus_input)

    target_species = channel.empty()
    target_report_summaries = channel.empty()
    if (params.ion_target_reference && params.ion_target_reference_metadata) {
        ION_TARGET_REFERENCE_VALIDATE(
            file(params.ion_target_reference, checkIfExists: true),
            file(params.ion_target_reference_metadata, checkIfExists: true)
        )
        ION_TARGET_REFERENCE_INDEX(ION_TARGET_REFERENCE_VALIDATE.out.reference)
        target_reference_index = ION_TARGET_REFERENCE_INDEX.out.index
        target_reference_metadata = ION_TARGET_REFERENCE_VALIDATE.out.metadata
        target_libraries = libraries.filter { meta, files ->
            meta.analysis_mode == 'combined_16s_target_panel' && meta.marker_type == 'target_species'
        }
        ION_TARGET_MAPPING(
            target_libraries,
            target_reference_index,
            target_reference_metadata
        )
        target_species = ION_TARGET_MAPPING.out.canonical.map { meta, report -> report }
        target_report_summaries = target_report_summaries
            .mix(ION_TARGET_REFERENCE_VALIDATE.out.summary)
            .mix(ION_TARGET_MAPPING.out.summary.map { meta, report -> report })
    }
    if (params.ion_target_results) {
        ION_TARGET_IMPORT(file(params.ion_target_results, checkIfExists: true))
        target_species = target_species.mix(ION_TARGET_IMPORT.out.canonical)
        target_report_summaries = target_report_summaries.mix(ION_TARGET_IMPORT.out.summary)
    }

    emit:
    ion_16s_table = oriented_table
    ion_16s_table_tsv = ION_TABLE_EXPORT.out.tsv
    ion_16s_sequences = oriented_sequences
    ion_16s_orientation_summary = QIIME2_ION_ORIENT_ASVS.out.summary
    ion_16s_taxonomy = ION_SILVA_TAXONOMY.out.taxonomy
    ion_16s_consensus_taxonomy = ION_TAXONOMY_CONSENSUS.out.consensus
    target_species = target_species
    target_report_summaries = target_report_summaries
}
