process QIIME2_TABLE_EXPORT {
    tag 'QIIME 2 feature-table export'
    label 'process_low'
    publishDir "${params.outdir}/16s/feature_table", mode: 'copy'

    input:
    path table

    output:
    path 'feature_table/feature_table.tsv', emit: tsv

    script:
    """
    mkdir -p feature_table/exported
    qiime tools export --input-path ${table} --output-path feature_table/exported
    biom convert -i feature_table/exported/feature-table.biom \
      -o feature_table/feature_table.tsv --to-tsv
    """

    stub:
    """
    mkdir -p feature_table
    touch feature_table/feature_table.tsv
    """
}
