process QIIME2_PHYLOGENY {
    tag '16S phylogenetic tree'
    label 'process_medium'
    publishDir "${params.outdir}/16s/phylogeny", mode: 'copy'

    input:
    path sequences

    output:
    path 'phylogeny/aligned_rep_seqs.qza', emit: aligned
    path 'phylogeny/masked_aligned_rep_seqs.qza', emit: masked
    path 'phylogeny/unrooted_tree.qza', emit: unrooted
    path 'phylogeny/rooted_tree.qza', emit: rooted

    script:
    """
    mkdir -p phylogeny
    qiime phylogeny align-to-tree-mafft-fasttree \
      --i-sequences ${sequences} \
      --o-alignment phylogeny/aligned_rep_seqs.qza \
      --o-masked-alignment phylogeny/masked_aligned_rep_seqs.qza \
      --o-tree phylogeny/unrooted_tree.qza \
      --o-rooted-tree phylogeny/rooted_tree.qza
    """
}

process QIIME2_PHYLOGENY_VIEW {
    tag '16S HTML phylogeny viewer'
    label 'process_low'
    publishDir "${params.outdir}/16s/phylogeny_view", mode: 'copy'

    input:
    path rooted_tree
    path taxonomy
    path feature_table

    output:
    path 'phylogeny_tree.html', emit: html
    path 'taxonomy_profile.html', emit: taxonomy_html
    path 'rooted_tree.nwk', emit: newick
    path 'phylogeny_view_summary.json', emit: summary
    path 'taxonomy_abundance/taxonomy_rank_abundance.tsv', emit: abundance_table
    path 'taxonomy_abundance/sample_read_totals.tsv', emit: read_totals
    path 'taxonomy_abundance/taxonomy_abundance_summary.json', emit: abundance_summary

    script:
    """
    qiime tools export --input-path ${rooted_tree} --output-path exported_tree
    cp exported_tree/tree.nwk rooted_tree.nwk
    python3 ${projectDir}/bin/gmp_tree_view.py \
      --newick rooted_tree.nwk \
      --taxonomy ${taxonomy} \
      --feature-table ${feature_table} \
      --output phylogeny_tree.html \
      --summary phylogeny_view_summary.json
    python3 ${projectDir}/bin/gmp_taxonomy_profile.py \
      --taxonomy ${taxonomy} \
      --feature-table ${feature_table} \
      --output taxonomy_profile.html \
      --abundance-output-dir taxonomy_abundance
    """
}

process QIIME2_CORE_PHYLOGENETIC_DIVERSITY {
    tag '16S core phylogenetic diversity'
    label 'process_medium'
    publishDir "${params.outdir}/16s/core_diversity", mode: 'copy'

    input:
    path table
    path rooted_tree
    path metadata

    output:
    path 'core_diversity', emit: results

    script:
    """
    qiime diversity core-metrics-phylogenetic \
      --i-phylogeny ${rooted_tree} \
      --i-table ${table} \
      --p-sampling-depth ${params.qiime_sampling_depth} \
      --m-metadata-file ${metadata} \
      --output-dir core_diversity
    """
}
