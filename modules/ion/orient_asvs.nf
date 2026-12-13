process QIIME2_ION_ORIENT_ASVS {
    tag 'Combined-panel 16S ASV orientation'
    label 'process_medium'
    publishDir "${params.outdir}/ion/16s/orientation", mode: 'copy'

    input:
    path table
    path rep_seqs
    path classifier

    output:
    path 'oriented/asv_table.qza', emit: table
    path 'oriented/rep_seqs.qza', emit: sequences
    path 'oriented/orientation_summary.json', emit: summary
    path 'oriented/orientation_decisions.tsv', emit: decisions

    script:
    // Ion reads come from both strands, so DADA2 ASVs arrive in mixed orientation.
    // Orient them with the run's SILVA classifier and merge reverse-complement
    // duplicates before taxonomy, phylogeny, diversity and PICRUSt2.
    """
    python3 ${projectDir}/bin/gmp_orient_asvs.py \\
      --table ${table} \\
      --sequences ${rep_seqs} \\
      --classifier ${classifier} \\
      --out-dir oriented \\
      --jobs ${task.cpus}
    """

    stub:
    """
    mkdir -p oriented
    touch oriented/asv_table.qza oriented/rep_seqs.qza oriented/orientation_decisions.tsv
    echo '{}' > oriented/orientation_summary.json
    """
}
