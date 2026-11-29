process EXPAND_LIBRARY_METADATA {
    tag 'library-level metadata bridge'
    label 'process_low'
    publishDir "${params.outdir}/metadata", mode: 'copy'

    input:
    path metadata
    path samplesheet

    output:
    path 'metadata/library_metadata.csv', emit: expanded
    path 'metadata/qiime_metadata.tsv', emit: qiime

    script:
    """
    mkdir -p metadata
    python3 ${projectDir}/bin/gmp_expand_metadata.py \
      --metadata ${metadata} --samplesheet ${samplesheet} \
      --output metadata/library_metadata.csv \
      --qiime-output metadata/qiime_metadata.tsv
    """
}
