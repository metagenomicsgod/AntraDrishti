process TAXONOMY_CONSENSUS {
    tag 'multi-database 16S taxonomy consensus'
    label 'process_low'
    publishDir "${params.outdir}/16s/taxonomy_consensus", mode: 'copy'

    input:
    tuple val(database_names), path(taxonomy_tables)

    output:
    path 'taxonomy_consensus/consensus_taxonomy.tsv', emit: consensus
    path 'taxonomy_consensus/taxonomy_conflicts.tsv', emit: conflicts
    path 'taxonomy_consensus/taxonomy_consensus_summary.json', emit: summary

    script:
    def inputs = (0..<database_names.size()).collect { i ->
        "--input '${database_names[i]}=${taxonomy_tables[i]}'"
    }.join(' ')
    """
    python3 ${projectDir}/bin/gmp_taxonomy_consensus.py \\
      ${inputs} \\
      --min-confidence ${params.taxonomy_min_confidence} \\
      --primary ${params.taxonomy_primary} \\
      --output-dir taxonomy_consensus
    """
}
