process STUDY_GROUP_SUMMARY {
    tag 'study-group summary'
    label 'process_low'
    publishDir "${params.outdir}/statistics", mode: 'copy'

    input:
    path metadata
    path result_files, stageAs: 'group_inputs/input??/*'
    // GMrepo snapshot TSV plus its provenance JSON, or the empty placeholder when not selected.
    path gmrepo_files, stageAs: 'gmrepo/*'

    output:
    path 'group_summary/group_summary.json', emit: summary
    path 'group_summary/*.html', emit: html
    path 'group_summary/*.tsv', emit: tables
    path 'group_summary/group_summary.xlsx', emit: workbook

    script:
    def order = params.statistics_group_order ? "--group-order '${params.statistics_group_order}'" : ''
    def gmrepo_tsv = params.gmrepo_markers ? file(params.gmrepo_markers).name : ''
    def gmrepo = gmrepo_tsv
        ? "--gmrepo-markers 'gmrepo/${gmrepo_tsv}' --gmrepo-group1 '${params.gmrepo_group1}' --gmrepo-group2 '${params.gmrepo_group2}'"
        : ''
    """
    python3 ${projectDir}/bin/gmp_group_summary.py \
      --results group_inputs \
      --metadata ${metadata} \
      --group-column '${params.statistics_group_column}' \
      ${order} \
      --min-16s-reads ${params.group_summary_min_16s_reads} \
      --min-target-reads ${params.group_summary_min_target_reads} \
      --seed ${params.statistics_seed} \
      --permutations ${params.statistics_permutations} \
      ${gmrepo} \
      --output-dir group_summary
    """

    stub:
    """
    mkdir -p group_summary
    echo '{}' > group_summary/group_summary.json
    touch group_summary/group_summary.html group_summary/group_summary.tsv group_summary/group_summary.xlsx
    """
}
