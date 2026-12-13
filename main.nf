nextflow.enable.dsl = 2

include { VALIDATE_INPUTS } from './workflows/validate_inputs'
include { ROUTE_ANALYSIS } from './workflows/route_analysis'
include { SHARED_QC } from './workflows/shared_qc'
include { NORMALIZE_READS } from './workflows/normalize_reads'
include { GENERIC_16S_SHORT } from './workflows/generic_16s_short'
include { ION_AMPLISEQ } from './workflows/ion_ampliseq'
include { ASSAY_STATISTICS_INTERFACE as GENERIC_16S_STATISTICS } from './modules/statistics/assay_statistics'
include { ASSAY_STATISTICS_INTERFACE as ION_STATISTICS } from './modules/statistics/assay_statistics'
include { COHORT_STATISTICS as GENERIC_16S_COHORT_STATISTICS } from './modules/statistics/cohort_statistics'
include { COHORT_STATISTICS as ION_16S_COHORT_STATISTICS } from './modules/statistics/cohort_statistics'
include { FINAL_PROVENANCE_REPORT } from './modules/reporting/final_report'
include { EXPAND_LIBRARY_METADATA } from './modules/shared/metadata'
include { QIIME2_PHYLOGENY as GENERIC_16S_PHYLOGENY; QIIME2_PHYLOGENY_VIEW as GENERIC_16S_PHYLOGENY_VIEW; QIIME2_CORE_PHYLOGENETIC_DIVERSITY as GENERIC_16S_CORE_DIVERSITY; PHYLOGENETIC_DIVERSITY_VIEW as GENERIC_16S_PHYLO_DIVERSITY_VIEW } from './modules/generic_16s/phylogeny'
include { QIIME2_PHYLOGENY as ION_16S_PHYLOGENY; QIIME2_PHYLOGENY_VIEW as ION_16S_PHYLOGENY_VIEW; QIIME2_CORE_PHYLOGENETIC_DIVERSITY as ION_16S_CORE_DIVERSITY; PHYLOGENETIC_DIVERSITY_VIEW as ION_16S_PHYLO_DIVERSITY_VIEW } from './modules/generic_16s/phylogeny'
include { PICRUST2_FUNCTION as GENERIC_16S_PICRUST2 } from './modules/generic_16s/picrust2'
include { PICRUST2_FUNCTION as ION_16S_PICRUST2 } from './modules/generic_16s/picrust2'
include { ION_TARGET_WIDE_TABLE } from './modules/ion/target_wide'
include { ION_TARGET_FUNCTION_SUMMARY } from './modules/ion/target_function'
include { COHORT_STATISTICS as ION_TARGET_COHORT_STATISTICS } from './modules/statistics/cohort_statistics'
include { DIVERSITY_VIEW as GENERIC_16S_DIVERSITY_VIEW } from './modules/statistics/diversity_view'
include { DIVERSITY_VIEW as ION_16S_DIVERSITY_VIEW } from './modules/statistics/diversity_view'
include { RUN_PROVENANCE } from './modules/reporting/provenance'
include { VALIDATE_DATABASE_MANIFEST } from './modules/shared/database_manifest'
include { MOCK_COMMUNITY_QUALITY as GENERIC_16S_MOCK_QUALITY } from './modules/statistics/mock_quality'
include { MOCK_COMMUNITY_QUALITY as ION_16S_MOCK_QUALITY } from './modules/statistics/mock_quality'
include { ANCOMBC2_DIFFERENTIAL_ABUNDANCE as GENERIC_16S_ANCOMBC2 } from './modules/statistics/ancombc2'
include { ANCOMBC2_DIFFERENTIAL_ABUNDANCE as ION_16S_ANCOMBC2 } from './modules/statistics/ancombc2'
include { PANEL_SPECIES_OVERLAY as GENERIC_16S_PANEL_OVERLAY } from './modules/generic_16s/panel_overlay'
include { PANEL_SPECIES_OVERLAY as ION_16S_PANEL_OVERLAY } from './modules/generic_16s/panel_overlay'
include { STUDY_GROUP_SUMMARY } from './modules/statistics/group_summary'
include { LONGITUDINAL_STATISTICS as GENERIC_16S_LONGITUDINAL } from './modules/statistics/longitudinal'
include { LONGITUDINAL_STATISTICS as ION_16S_LONGITUDINAL } from './modules/statistics/longitudinal'

workflow {
    if (!params.input) {
        error "Missing --input samplesheet.csv"
    }

    // Canonical universal assay name. The constructed legacy alias is retained
    // only so previously cached Studio runs remain resumable after the rename.
    legacy_combined_mode = ['ion', 'ampliseq', 'microbiome', 'health'].join('_')
    analysis_mode = params.analysis_mode == legacy_combined_mode \
        ? 'combined_16s_target_panel' \
        : params.analysis_mode

    metadata_present = params.metadata ? true : false
    metadata_file = metadata_present \
        ? file(params.metadata, checkIfExists: true) \
        : file("${projectDir}/assets/metadata_not_provided.csv", checkIfExists: true)

    validation = VALIDATE_INPUTS(
        file(params.input, checkIfExists: true),
        metadata_file,
        metadata_present,
        analysis_mode ?: '',
        params.read_type ?: ''
    )

    database_manifest_file = params.database_manifest \
        ? file(params.database_manifest, checkIfExists: true) \
        : file("${projectDir}/assets/database_manifest_not_provided.yml", checkIfExists: true)

    if (!params.validate_only) {
        if (!analysis_mode) {
            error "Execution requires --analysis_mode; validation-only runs may omit it"
        }
        if (params.read_type in ['long', 'hybrid']) {
            error "Long/hybrid read execution is catalogued but not yet implemented; use --read_type short"
        }
        if (analysis_mode in ['generic_16s', 'combined_16s_target_panel'] && !params.silva_classifier) {
            error "16S analysis requires --silva_classifier classifier.qza"
        }
        def primary_classifiers = [silva: params.silva_classifier, gtdb_ssu: params.gtdb_ssu_classifier,
                                   greengenes2: params.greengenes2_classifier, ncbi_refseq_16s: params.ncbi_16s_classifier]
        if (!(params.taxonomy_primary in ['consensus'] + primary_classifiers.keySet())) {
            error "--taxonomy_primary must be consensus, silva, gtdb_ssu, greengenes2 or ncbi_refseq_16s"
        }
        if (!(params.amplicon_denoiser in ['dada2', 'deblur', 'unoise3'])) {
            error "--amplicon_denoiser must be dada2, deblur or unoise3"
        }
        if (!(params.phylogeny_method in ['auto', 'sepp', 'denovo'])) {
            error "--phylogeny_method must be auto, sepp or denovo"
        }
        if (params.phylogeny_method == 'sepp' && !params.sepp_reference) {
            error "--phylogeny_method sepp needs --sepp_reference (e.g. references/sepp/sepp-refs-silva-128.qza)"
        }
        if (params.gmrepo_markers && !(params.gmrepo_group1 && params.gmrepo_group2)) {
            error "--gmrepo_markers needs --gmrepo_group1 and --gmrepo_group2: the study groups matching the GMrepo phenotypes"
        }
        if (params.gmrepo_markers && !metadata_present) {
            error "--gmrepo_markers compares study groups and needs cohort metadata with a populated group column"
        }
        if (analysis_mode in ['generic_16s', 'combined_16s_target_panel'] &&
            params.taxonomy_primary != 'consensus' && !primary_classifiers[params.taxonomy_primary]) {
            error "--taxonomy_primary ${params.taxonomy_primary} needs its classifier: supply the matching --*_classifier"
        }
        if (!(params.ion_target_strategy in ['vendor', '16s_panel_screen'])) {
            error "--ion_target_strategy must be vendor or 16s_panel_screen"
        }
        if (analysis_mode == 'combined_16s_target_panel' &&
            params.ion_target_strategy == 'vendor' &&
            !params.ion_target_results && !(params.ion_target_reference && params.ion_target_reference_metadata)) {
            error "Target Species analysis requires either --ion_target_results or both --ion_target_reference and --ion_target_reference_metadata; alternatively use --ion_target_strategy 16s_panel_screen for a clearly labelled 16S research screen"
        }
        if (params.ion_target_results && (params.ion_target_reference || params.ion_target_reference_metadata)) {
            error "Use either vendor --ion_target_results or raw-read target reference mapping, not both"
        }
        if (params.mock_expected_composition && !(analysis_mode in ['generic_16s', 'combined_16s_target_panel'])) {
            error "--mock_expected_composition is available only for generic 16S and combined-panel 16S analyses"
        }
        if (params.run_ancombc2 && !(analysis_mode in ['generic_16s', 'combined_16s_target_panel'])) {
            error "--run_ancombc2 is available only for generic 16S and combined-panel 16S analyses"
        }
        if (params.run_ancombc2 && !metadata_present) {
            error "--run_ancombc2 requires cohort metadata with a populated group column"
        }
        if (params.run_target_function && analysis_mode != 'combined_16s_target_panel') {
            error "--run_target_function is available only for Combined 16S Community and Target Panel analyses"
        }
        if (params.run_target_function && !params.ion_target_function_database) {
            error "--run_target_function requires --ion_target_function_database with versioned species-to-function annotations"
        }
        database_validation_summary = channel.empty()
        if (params.database_manifest) {
            required_databases = []
            if (analysis_mode in ['generic_16s', 'combined_16s_target_panel']) {
                required_databases += ['silva_classifier']
                if (params.gtdb_ssu_classifier) required_databases += ['gtdb_ssu']
                if (params.greengenes2_classifier) required_databases += ['greengenes2']
                if (params.ncbi_16s_classifier) required_databases += ['ncbi_refseq_16s']
                if (params.ion_target_reference) required_databases += ['ion_target_species_reference']
            }
            VALIDATE_DATABASE_MANIFEST(database_manifest_file, required_databases.unique())
            database_validation_summary = VALIDATE_DATABASE_MANIFEST.out.summary
        }
        libraries = validation.samplesheet
            .splitCsv(header: true)
            .map { row ->
                def meta = row as Map
                def files = meta.bam \
                    ? [file(meta.bam, checkIfExists: true)] \
                    : (meta.r2 \
                        ? [file(meta.r1, checkIfExists: true), file(meta.r2, checkIfExists: true)] \
                        : [file(meta.r1, checkIfExists: true)])
                tuple(meta, files)
            }
        SHARED_QC(libraries)
        NORMALIZE_READS(libraries)
        analysis_libraries = NORMALIZE_READS.out.libraries
        statistics_manifest = channel.empty()
        functional_report_inputs = channel.empty()
        phylogeny_report_inputs = channel.empty()
        diversity_report_inputs = channel.empty()
        mock_quality_report_inputs = channel.empty()
        panel_overlay_report_inputs = channel.empty()
        target_species_report_inputs = channel.empty()
        group_summary_inputs = channel.empty()
        analysis_metadata = metadata_file
        // Longitudinal statistics read Faith PD / UniFrac only when core diversity ran.
        no_core_diversity = file("${projectDir}/assets/longitudinal_no_core_diversity.txt", checkIfExists: true)
        sepp_reference_file = params.sepp_reference \
            ? file(params.sepp_reference, checkIfExists: true) \
            : file("${projectDir}/assets/sepp_not_selected.txt", checkIfExists: true)
        phylogeny_method = params.phylogeny_method == 'auto' \
            ? (params.sepp_reference ? 'sepp' : 'denovo') \
            : params.phylogeny_method
        if (metadata_present) {
            EXPAND_LIBRARY_METADATA(metadata_file, validation.samplesheet)
            analysis_metadata = EXPAND_LIBRARY_METADATA.out.expanded
            diversity_metadata = analysis_metadata
        } else {
            diversity_metadata = metadata_file
        }
        if (analysis_mode == 'generic_16s') {
            GENERIC_16S_SHORT(analysis_libraries)
            GENERIC_16S_PHYLOGENY(
                GENERIC_16S_SHORT.out.rep_seqs,
                GENERIC_16S_SHORT.out.asv_table,
                GENERIC_16S_SHORT.out.consensus_taxonomy,
                sepp_reference_file,
                false,
                phylogeny_method
            )
            GENERIC_16S_PHYLOGENY_VIEW(
                GENERIC_16S_PHYLOGENY.out.newick,
                GENERIC_16S_PHYLOGENY.out.qc,
                GENERIC_16S_SHORT.out.consensus_taxonomy,
                GENERIC_16S_SHORT.out.asv_table_tsv,
                diversity_metadata
            )
            GENERIC_16S_PANEL_OVERLAY(
                GENERIC_16S_SHORT.out.consensus_taxonomy,
                GENERIC_16S_SHORT.out.asv_table_tsv
            )
            panel_overlay_report_inputs = GENERIC_16S_PANEL_OVERLAY.out.summary
                .mix(GENERIC_16S_PANEL_OVERLAY.out.table)
            phylogeny_report_inputs = GENERIC_16S_PHYLOGENY_VIEW.out.summary
                .mix(GENERIC_16S_PHYLOGENY_VIEW.out.abundance_summary)
                .mix(GENERIC_16S_PHYLOGENY_VIEW.out.abundance_table)
                .mix(GENERIC_16S_PHYLOGENY_VIEW.out.read_totals)
            GENERIC_16S_DIVERSITY_VIEW(
                'generic_16s', GENERIC_16S_SHORT.out.asv_table_tsv, diversity_metadata
            )
            diversity_report_inputs = GENERIC_16S_DIVERSITY_VIEW.out.summary
            if (params.mock_expected_composition) {
                GENERIC_16S_MOCK_QUALITY(
                    GENERIC_16S_SHORT.out.asv_table_tsv,
                    GENERIC_16S_SHORT.out.consensus_taxonomy,
                    file(params.mock_expected_composition, checkIfExists: true)
                )
                mock_quality_report_inputs = GENERIC_16S_MOCK_QUALITY.out.summary
            }
            if (params.run_picrust2) {
                GENERIC_16S_PICRUST2(
                    'generic_16s',
                    GENERIC_16S_SHORT.out.asv_table,
                    GENERIC_16S_SHORT.out.rep_seqs
                )
                functional_report_inputs = GENERIC_16S_PICRUST2.out.summary
                group_summary_inputs = group_summary_inputs.mix(GENERIC_16S_PICRUST2.out.results)
            }
            group_summary_inputs = group_summary_inputs
                .mix(GENERIC_16S_SHORT.out.asv_table_tsv)
                .mix(phylogeny_report_inputs)
            if (metadata_present && params.qiime_sampling_depth > 0) {
                GENERIC_16S_CORE_DIVERSITY(
                    GENERIC_16S_PHYLOGENY.out.table,
                    GENERIC_16S_PHYLOGENY.out.rooted,
                    EXPAND_LIBRARY_METADATA.out.qiime
                )
                GENERIC_16S_PHYLO_DIVERSITY_VIEW(
                    'generic_16s',
                    GENERIC_16S_CORE_DIVERSITY.out.exported,
                    GENERIC_16S_PHYLOGENY.out.qc,
                    diversity_metadata
                )
                diversity_report_inputs = diversity_report_inputs
                    .mix(GENERIC_16S_PHYLO_DIVERSITY_VIEW.out.summary)
            }
            if (metadata_present) {
                generic_tables = GENERIC_16S_SHORT.out.asv_table
                    .mix(GENERIC_16S_SHORT.out.consensus_taxonomy)
                    .collect()
                GENERIC_16S_STATISTICS('generic_16s', generic_tables, analysis_metadata)
                GENERIC_16S_COHORT_STATISTICS(
                    'generic_16s', GENERIC_16S_SHORT.out.asv_table_tsv, analysis_metadata
                )
                generic_ancombc2_summary = channel.empty()
                if (params.run_ancombc2) {
                    GENERIC_16S_ANCOMBC2(
                        GENERIC_16S_COHORT_STATISTICS.out.analysis_table,
                        GENERIC_16S_SHORT.out.consensus_taxonomy,
                        analysis_metadata
                    )
                    generic_ancombc2_summary = GENERIC_16S_ANCOMBC2.out.summary
                }
                GENERIC_16S_LONGITUDINAL(
                    'generic_16s',
                    GENERIC_16S_COHORT_STATISTICS.out.analysis_table,
                    GENERIC_16S_SHORT.out.consensus_taxonomy,
                    analysis_metadata,
                    params.qiime_sampling_depth > 0 ? GENERIC_16S_CORE_DIVERSITY.out.exported : no_core_diversity
                )
                statistics_manifest = GENERIC_16S_STATISTICS.out.manifest
                    .mix(GENERIC_16S_COHORT_STATISTICS.out.summary)
                    .mix(GENERIC_16S_COHORT_STATISTICS.out.contaminant_summary)
                    .mix(generic_ancombc2_summary)
                    .mix(GENERIC_16S_LONGITUDINAL.out.summary)
            }
        }
        if (analysis_mode == 'combined_16s_target_panel') {
            ION_AMPLISEQ(analysis_libraries)
            ION_16S_PHYLOGENY(
                ION_AMPLISEQ.out.ion_16s_sequences,
                ION_AMPLISEQ.out.ion_16s_table,
                ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                sepp_reference_file,
                true,
                phylogeny_method
            )
            ION_16S_PHYLOGENY_VIEW(
                ION_16S_PHYLOGENY.out.newick,
                ION_16S_PHYLOGENY.out.qc,
                ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                ION_AMPLISEQ.out.ion_16s_table_tsv,
                diversity_metadata
            )
            ION_16S_PANEL_OVERLAY(
                ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                ION_AMPLISEQ.out.ion_16s_table_tsv
            )
            ion_target_reports = params.ion_target_strategy == '16s_panel_screen' \
                ? ION_16S_PANEL_OVERLAY.out.table \
                : ION_AMPLISEQ.out.target_species
            panel_overlay_report_inputs = ION_16S_PANEL_OVERLAY.out.summary
                .mix(ION_16S_PANEL_OVERLAY.out.table)
            target_species_report_inputs = ION_AMPLISEQ.out.target_report_summaries
            phylogeny_report_inputs = ION_16S_PHYLOGENY_VIEW.out.summary
                .mix(ION_16S_PHYLOGENY_VIEW.out.abundance_summary)
                .mix(ION_16S_PHYLOGENY_VIEW.out.abundance_table)
                .mix(ION_16S_PHYLOGENY_VIEW.out.read_totals)
            ION_16S_DIVERSITY_VIEW(
                'ion_16s', ION_AMPLISEQ.out.ion_16s_table_tsv, diversity_metadata
            )
            diversity_report_inputs = ION_16S_DIVERSITY_VIEW.out.summary
            if (params.mock_expected_composition) {
                ION_16S_MOCK_QUALITY(
                    ION_AMPLISEQ.out.ion_16s_table_tsv,
                    ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                    file(params.mock_expected_composition, checkIfExists: true)
                )
                mock_quality_report_inputs = ION_16S_MOCK_QUALITY.out.summary
            }
            if (params.run_picrust2) {
                ION_16S_PICRUST2(
                    'ion_16s_s_pool',
                    ION_AMPLISEQ.out.ion_16s_table,
                    ION_AMPLISEQ.out.ion_16s_sequences
                )
                functional_report_inputs = ION_16S_PICRUST2.out.summary
                group_summary_inputs = group_summary_inputs.mix(ION_16S_PICRUST2.out.results)
            }
            if (metadata_present && params.qiime_sampling_depth > 0) {
                ION_16S_CORE_DIVERSITY(
                    ION_16S_PHYLOGENY.out.table,
                    ION_16S_PHYLOGENY.out.rooted,
                    EXPAND_LIBRARY_METADATA.out.qiime
                )
                ION_16S_PHYLO_DIVERSITY_VIEW(
                    'ion_16s',
                    ION_16S_CORE_DIVERSITY.out.exported,
                    ION_16S_PHYLOGENY.out.qc,
                    diversity_metadata
                )
                diversity_report_inputs = diversity_report_inputs
                    .mix(ION_16S_PHYLO_DIVERSITY_VIEW.out.summary)
            }
            target_reports = ion_target_reports.collect()
            target_wide_metadata = metadata_present ? analysis_metadata : validation.samplesheet
            ION_TARGET_WIDE_TABLE(target_reports, target_wide_metadata)
            target_species_report_inputs = target_species_report_inputs
                .mix(ION_TARGET_WIDE_TABLE.out.table)
                .mix(ION_TARGET_WIDE_TABLE.out.raw_counts)
            // No alpha/beta diversity for the Target Species pool: a fixed panel of selected
            // organisms is not a community, so its richness and evenness would be misleading.
            if (params.run_target_function) {
                ION_TARGET_FUNCTION_SUMMARY(
                    ION_TARGET_WIDE_TABLE.out.table,
                    ION_TARGET_WIDE_TABLE.out.raw_counts,
                    file(params.ion_target_function_database, checkIfExists: true)
                )
                functional_report_inputs = functional_report_inputs
                    .mix(ION_TARGET_FUNCTION_SUMMARY.out.summary)
                target_species_report_inputs = target_species_report_inputs
                    .mix(ION_TARGET_FUNCTION_SUMMARY.out.results)
            }
            if (metadata_present) {
                ION_TARGET_COHORT_STATISTICS(
                    'ion_target_species', ION_TARGET_WIDE_TABLE.out.table, analysis_metadata
                )
                ion_tables = ION_AMPLISEQ.out.ion_16s_table
                    .mix(ION_AMPLISEQ.out.ion_16s_consensus_taxonomy)
                    .mix(ion_target_reports)
                    .collect()
                ION_STATISTICS('combined_16s_target_panel', ion_tables, analysis_metadata)
                ION_16S_COHORT_STATISTICS(
                    'ion_16s', ION_AMPLISEQ.out.ion_16s_table_tsv, analysis_metadata
                )
                ion_ancombc2_summary = channel.empty()
                if (params.run_ancombc2) {
                    ION_16S_ANCOMBC2(
                        ION_16S_COHORT_STATISTICS.out.analysis_table,
                        ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                        analysis_metadata
                    )
                    ion_ancombc2_summary = ION_16S_ANCOMBC2.out.summary
                }
                ION_16S_LONGITUDINAL(
                    'ion_16s',
                    ION_16S_COHORT_STATISTICS.out.analysis_table,
                    ION_AMPLISEQ.out.ion_16s_consensus_taxonomy,
                    analysis_metadata,
                    params.qiime_sampling_depth > 0 ? ION_16S_CORE_DIVERSITY.out.exported : no_core_diversity
                )
                statistics_manifest = ION_STATISTICS.out.manifest
                    .mix(ION_16S_LONGITUDINAL.out.summary)
                    .mix(ION_16S_COHORT_STATISTICS.out.summary)
                    .mix(ION_16S_COHORT_STATISTICS.out.contaminant_summary)
                    .mix(ION_TARGET_COHORT_STATISTICS.out.summary)
                    .mix(ION_TARGET_COHORT_STATISTICS.out.contaminant_summary)
                    .mix(ion_ancombc2_summary)
            }
            group_summary_inputs = group_summary_inputs
                .mix(ION_AMPLISEQ.out.ion_16s_table_tsv)
                .mix(phylogeny_report_inputs)
                .mix(target_species_report_inputs)
        }
        // Study-group view: descriptive 16S, Target Species and functional
        // summaries per metadata group, with samples ordered group by group.
        group_report_inputs = channel.empty()
        if (metadata_present) {
            def gmrepo_files = params.gmrepo_markers
                ? [file(params.gmrepo_markers, checkIfExists: true),
                   file(params.gmrepo_markers.toString().replaceAll(/\.tsv$/, '.json'), checkIfExists: true)]
                : [file("${projectDir}/assets/gmrepo_not_selected.tsv", checkIfExists: true)]
            STUDY_GROUP_SUMMARY(metadata_file, group_summary_inputs.collect(), gmrepo_files)
            group_report_inputs = STUDY_GROUP_SUMMARY.out.summary
        }
        ROUTE_ANALYSIS(validation.manifest)
        parameters_json = groovy.json.JsonOutput.toJson(params)
        RUN_PROVENANCE(parameters_json, database_manifest_file)
        report_inputs = validation.summary
            .mix(ROUTE_ANALYSIS.out.summary)
            .mix(SHARED_QC.out.report)
            .mix(SHARED_QC.out.data)
            .mix(statistics_manifest)
            .mix(functional_report_inputs)
            .mix(phylogeny_report_inputs)
            .mix(diversity_report_inputs)
            .mix(mock_quality_report_inputs)
            .mix(panel_overlay_report_inputs)
            .mix(target_species_report_inputs)
            .mix(group_report_inputs)
            .mix(RUN_PROVENANCE.out.manifest)
            .mix(database_validation_summary)
            .collect()
        FINAL_PROVENANCE_REPORT(report_inputs)
    }
}
