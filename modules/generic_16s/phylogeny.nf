// 16S phylogeny.
//  1. Off-target ASVs (mitochondria, chloroplast, eukaryotes, phylum-unassigned) are left out
//     of the tree and of tree-based diversity (taxonomy tables keep them; counts are reported).
//  2. Tree: SEPP fragment insertion into a full-length reference tree when a SEPP reference is
//     given (required for multi-region Ion AmpliSeq data, where ASVs from different variable
//     regions share no alignable positions), otherwise de novo MAFFT + FastTree.
//  3. QC: placed/unplaced ASVs and reads, long terminal branches, ASVs placed in a clade of
//     another phylum than their taxonomy, reference checksum, and a plain statement of whether
//     the tree is suitable for publication.
process QIIME2_PHYLOGENY {
    tag "16S phylogeny (${method})"
    label 'process_high'
    publishDir "${params.outdir}/16s/phylogeny", mode: 'copy'

    input:
    path sequences
    path table
    path taxonomy
    path sepp_reference
    val multi_region
    val method

    output:
    path 'phylogeny/rooted_tree.qza', emit: rooted
    path 'phylogeny/phylogeny_table.qza', emit: table
    path 'phylogeny/asv_tree.nwk', emit: newick
    path 'phylogeny/phylogeny_qc.json', emit: qc
    path 'phylogeny/offtarget_features.tsv', emit: offtarget
    path 'phylogeny/long_branch_asvs.tsv', emit: long_branches
    path 'phylogeny/taxonomy_tree_conflicts.tsv', emit: taxonomy_conflicts
    path 'phylogeny/placements.qza', optional: true, emit: placements

    script:
    def keep = params.phylogeny_exclude_offtarget ? '' : '--keep-offtarget'
    def region_flag = multi_region ? '--multi-region' : ''
    """
    mkdir -p phylogeny
    python3 ${projectDir}/bin/gmp_phylogeny.py offtarget --taxonomy ${taxonomy} \\
      --ids-out phylogeny/offtarget_features.tsv --summary phylogeny/offtarget_summary.json ${keep}
    if [ \$(tail -n +2 phylogeny/offtarget_features.tsv | wc -l) -gt 0 ]; then
      qiime feature-table filter-seqs --i-data ${sequences} \\
        --m-metadata-file phylogeny/offtarget_features.tsv --p-exclude-ids \\
        --o-filtered-data phylogeny/tree_input_sequences.qza
      qiime feature-table filter-features --i-table ${table} \\
        --m-metadata-file phylogeny/offtarget_features.tsv --p-exclude-ids \\
        --o-filtered-table phylogeny/tree_input_table.qza
    else
      cp ${sequences} phylogeny/tree_input_sequences.qza
      cp ${table} phylogeny/tree_input_table.qza
    fi

    if [ "${method}" = "sepp" ]; then
      # SEPP places fragments with pplacer. Its static binary crashes on kernels without the
      # vsyscall page (e.g. recent WSL2 kernels); stop with a clear message instead of a silent
      # SEPP failure, and never fall back to an invalid de novo tree.
      if ! pplacer --version > /dev/null 2>&1; then
        echo "ERROR: pplacer (used by SEPP) does not run on this system (exit \$(pplacer --version > /dev/null 2>&1; echo \$?))." >&2
        echo "On WSL2 add 'kernelCommandLine = vsyscall=emulate' under [wsl2] in %UserProfile%\\.wslconfig and run 'wsl --shutdown'." >&2
        exit 1
      fi
      qiime fragment-insertion sepp \\
        --i-representative-sequences phylogeny/tree_input_sequences.qza \\
        --i-reference-database ${sepp_reference} \\
        --p-threads ${task.cpus} \\
        --o-tree phylogeny/rooted_tree.qza \\
        --o-placements phylogeny/placements.qza
      qiime fragment-insertion filter-features \\
        --i-table phylogeny/tree_input_table.qza \\
        --i-tree phylogeny/rooted_tree.qza \\
        --o-filtered-table phylogeny/phylogeny_table.qza \\
        --o-removed-table phylogeny/unplaced_table.qza
    else
      qiime phylogeny align-to-tree-mafft-fasttree \\
        --i-sequences phylogeny/tree_input_sequences.qza \\
        --p-n-threads ${task.cpus} \\
        --o-alignment phylogeny/aligned_rep_seqs.qza \\
        --o-masked-alignment phylogeny/masked_aligned_rep_seqs.qza \\
        --o-tree phylogeny/unrooted_tree.qza \\
        --o-rooted-tree phylogeny/rooted_tree.qza
      cp phylogeny/tree_input_table.qza phylogeny/phylogeny_table.qza
    fi

    qiime tools export --input-path phylogeny/rooted_tree.qza --output-path exported_tree
    qiime tools export --input-path ${table} --output-path exported_full
    biom convert -i exported_full/feature-table.biom -o full_table.tsv --to-tsv
    qiime tools export --input-path phylogeny/phylogeny_table.qza --output-path exported_tree_table
    biom convert -i exported_tree_table/feature-table.biom -o tree_table.tsv --to-tsv
    python3 ${projectDir}/bin/gmp_phylogeny.py summarise \\
      --tree exported_tree/tree.nwk --full-table full_table.tsv --tree-table tree_table.tsv \\
      --offtarget-ids phylogeny/offtarget_features.tsv --offtarget-summary phylogeny/offtarget_summary.json \\
      --method ${method} --reference ${sepp_reference} ${region_flag} \\
      --asv-newick phylogeny/asv_tree.nwk --long-branches phylogeny/long_branch_asvs.tsv \\
      --qc phylogeny/phylogeny_qc.json \\
      --taxonomy ${taxonomy} --conflicts phylogeny/taxonomy_tree_conflicts.tsv
    """

    stub:
    """
    mkdir -p phylogeny
    touch phylogeny/rooted_tree.qza phylogeny/phylogeny_table.qza phylogeny/asv_tree.nwk
    echo '{}' > phylogeny/phylogeny_qc.json
    touch phylogeny/offtarget_features.tsv phylogeny/long_branch_asvs.tsv phylogeny/taxonomy_tree_conflicts.tsv
    """
}

process QIIME2_PHYLOGENY_VIEW {
    tag '16S tree figure and taxonomy hierarchy'
    label 'process_low'
    publishDir "${params.outdir}/16s/phylogeny_view", mode: 'copy'

    input:
    path asv_tree
    path tree_qc
    path taxonomy
    path feature_table
    path metadata

    output:
    path 'phylogeny_figure.html', emit: figure
    path 'phylogeny_tree.html', emit: html
    path 'taxonomy_profile.html', emit: taxonomy_html
    path 'phylogeny_genus_table.tsv', emit: genus_table
    path 'itol/*', emit: itol
    path 'phylogeny_view_summary.json', emit: summary
    path 'taxonomy_abundance/taxonomy_rank_abundance.tsv', emit: abundance_table
    path 'taxonomy_abundance/sample_read_totals.tsv', emit: read_totals
    path 'taxonomy_abundance/taxonomy_abundance_summary.json', emit: abundance_summary

    script:
    def group_order = params.statistics_group_order ? "--group-order '${params.statistics_group_order}'" : ''
    """
    python3 ${projectDir}/bin/gmp_tree_view.py \\
      --newick ${asv_tree} \\
      --taxonomy ${taxonomy} \\
      --feature-table ${feature_table} \\
      --output phylogeny_tree.html \\
      --summary phylogeny_view_summary.json
    python3 ${projectDir}/bin/gmp_phylogeny.py figure \\
      --newick ${asv_tree} --taxonomy ${taxonomy} --feature-table ${feature_table} \\
      --metadata ${metadata} --group-column ${params.statistics_group_column} --qc ${tree_qc} \\
      --output phylogeny_figure.html --genus-table phylogeny_genus_table.tsv --itol-dir itol \\
      --top ${params.phylogeny_figure_genera} --merge-summary phylogeny_view_summary.json ${group_order}
    python3 ${projectDir}/bin/gmp_taxonomy_profile.py \\
      --taxonomy ${taxonomy} \\
      --feature-table ${feature_table} \\
      --output taxonomy_profile.html \\
      --abundance-output-dir taxonomy_abundance \\
      --metadata ${metadata} --group-column '${params.statistics_group_column}' ${group_order}
    """

    stub:
    """
    mkdir -p itol taxonomy_abundance
    touch phylogeny_figure.html phylogeny_tree.html taxonomy_profile.html phylogeny_genus_table.tsv itol/tree.txt
    echo '{}' > phylogeny_view_summary.json
    touch taxonomy_abundance/taxonomy_rank_abundance.tsv taxonomy_abundance/sample_read_totals.tsv
    echo '{}' > taxonomy_abundance/taxonomy_abundance_summary.json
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
    path 'core_diversity/exported/*.tsv', emit: exported

    script:
    // Plain-text copies of Faith PD, both UniFrac matrices and the rarefied table for the
    // phylogenetic diversity view (QIIME artifacts stay alongside for QIIME users).
    """
    qiime diversity core-metrics-phylogenetic \\
      --i-phylogeny ${rooted_tree} \\
      --i-table ${table} \\
      --p-sampling-depth ${params.qiime_sampling_depth} \\
      --m-metadata-file ${metadata} \\
      --output-dir core_diversity
    mkdir -p core_diversity/exported
    for metric in faith_pd_vector weighted_unifrac_distance_matrix unweighted_unifrac_distance_matrix; do
      qiime tools export --input-path core_diversity/\${metric}.qza --output-path exported_\${metric}
      cp exported_\${metric}/*.tsv core_diversity/exported/\${metric}.tsv
    done
    qiime tools export --input-path core_diversity/rarefied_table.qza --output-path exported_rarefied
    biom convert -i exported_rarefied/feature-table.biom -o core_diversity/exported/rarefied_table.tsv --to-tsv
    """

    stub:
    """
    mkdir -p core_diversity/exported
    touch core_diversity/exported/faith_pd.tsv
    """
}

process PHYLOGENETIC_DIVERSITY_VIEW {
    tag "${analysis_mode} Faith PD and UniFrac"
    label 'process_low'
    publishDir "${params.outdir}/statistics", mode: 'copy', \
        saveAs: { filename -> "${analysis_mode}/${filename}" }

    input:
    val analysis_mode
    path exported
    path tree_qc
    path metadata

    output:
    path 'phylogenetic_diversity/phylogenetic_diversity.html', emit: html
    path "phylogenetic_diversity/${analysis_mode}.phylogenetic_diversity_summary.json", emit: summary

    script:
    def group_order = params.statistics_group_order ? "--group-order '${params.statistics_group_order}'" : ''
    """
    mkdir -p phylogenetic_diversity
    python3 ${projectDir}/bin/gmp_phylo_diversity.py \\
      --faith-pd faith_pd_vector.tsv \\
      --weighted-unifrac weighted_unifrac_distance_matrix.tsv \\
      --unweighted-unifrac unweighted_unifrac_distance_matrix.tsv \\
      --tree-qc ${tree_qc} --metadata ${metadata} \\
      --group-column '${params.statistics_group_column}' ${group_order} \\
      --sampling-depth ${params.qiime_sampling_depth} \\
      --permutations ${params.statistics_permutations} --seed ${params.statistics_seed} \\
      --min-group-size ${params.statistics_min_group_size} \\
      --output phylogenetic_diversity/phylogenetic_diversity.html \\
      --summary phylogenetic_diversity/${analysis_mode}.phylogenetic_diversity_summary.json
    """

    stub:
    """
    mkdir -p phylogenetic_diversity
    touch phylogenetic_diversity/phylogenetic_diversity.html
    echo '{}' > phylogenetic_diversity/${analysis_mode}.phylogenetic_diversity_summary.json
    """
}
