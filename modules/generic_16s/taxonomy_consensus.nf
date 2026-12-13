process TAXONOMY_CONSENSUS {
    tag 'multi-database 16S taxonomy consensus'
    label 'process_low'
    publishDir "${params.outdir}/16s/taxonomy_consensus", mode: 'copy'

    input:
    // Every classifier writes taxonomy.tsv; stage each one in its own folder.
    tuple val(database_names), path(taxonomy_tables, stageAs: 'taxonomy_input_?/taxonomy.tsv')

    output:
    path 'taxonomy_consensus/consensus_taxonomy.tsv', emit: consensus
    path 'taxonomy_consensus/taxonomy_conflicts.tsv', emit: conflicts
    path 'taxonomy_consensus/taxonomy_consensus_summary.json', emit: summary

    script:
    // A single classifier arrives as one path, not a list.
    def tables = taxonomy_tables instanceof List ? taxonomy_tables : [taxonomy_tables]
    def inputs = (0..<database_names.size()).collect { i ->
        "--input '${database_names[i]}=${tables[i]}'"
    }.join(' ')
    """
    python3 ${projectDir}/bin/gmp_taxonomy_consensus.py \\
      ${inputs} \\
      --min-confidence ${params.taxonomy_min_confidence} \\
      --primary ${params.taxonomy_primary} \\
      --output-dir taxonomy_consensus
    """

    stub:
    def stubTables = taxonomy_tables instanceof List ? taxonomy_tables : [taxonomy_tables]
    if (stubTables.size() != database_names.size()) {
        error "taxonomy consensus: ${database_names.size()} databases but ${stubTables.size()} tables"
    }
    """
    for f in ${stubTables.join(' ')}; do test -e "\$f" || { echo "missing \$f"; exit 1; }; done
    mkdir -p taxonomy_consensus
    touch taxonomy_consensus/consensus_taxonomy.tsv taxonomy_consensus/taxonomy_conflicts.tsv
    echo '{}' > taxonomy_consensus/taxonomy_consensus_summary.json
    """
}
