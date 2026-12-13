process QIIME2_16S_TAXONOMY {
    tag '16S taxonomy'
    label 'process_medium'
    publishDir "${params.outdir}/16s/taxonomy", mode: 'copy', \
        saveAs: { filename -> "${classifier.simpleName}/${filename}" }

    input:
    path rep_seqs
    path classifier

    output:
    path 'taxonomy/taxonomy.qza', emit: taxonomy
    path 'taxonomy/taxonomy.tsv', emit: taxonomy_tsv
    path 'versions_taxonomy.yml', emit: versions

    script:
    """
    mkdir -p taxonomy
    qiime feature-classifier classify-sklearn \\
      --i-classifier ${classifier} \\
      --i-reads ${rep_seqs} \\
      --o-classification taxonomy/taxonomy.qza
    qiime tools export \\
      --input-path taxonomy/taxonomy.qza \\
      --output-path taxonomy/exported
    cp taxonomy/exported/taxonomy.tsv taxonomy/taxonomy.tsv
    cat > versions_taxonomy.yml <<-VERSIONS
    "${task.process}":
      qiime2: "\$(qiime --version | head -n 1)"
    VERSIONS
    """

    stub:
    """
    mkdir -p taxonomy
    touch taxonomy/taxonomy.qza
    printf 'Feature ID\tTaxon\tConfidence\n' > taxonomy/taxonomy.tsv
    echo 'stub: true' > versions_taxonomy.yml
    """
}
