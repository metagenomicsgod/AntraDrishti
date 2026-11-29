nextflow.enable.dsl = 2

params.classifier = null
params.outdir = 'tests/smoke/qiime2-environment'
params.qiime2_environment = 'https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.1/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml'

process AMPLICON_ENVIRONMENT_CHECK {
    tag 'QIIME 2 environment and classifier compatibility'
    label 'process_low'
    conda params.qiime2_environment
    publishDir params.outdir, mode: 'copy'

    input:
    path classifier

    output:
    path 'qiime2_environment_check.txt'

    script:
    """
    {
      echo '=== qiime info ==='
      qiime info
      echo '=== classifier ==='
      qiime tools peek ${classifier}
      echo '=== required actions ==='
      qiime dada2 denoise-single --help >/dev/null
      qiime dada2 denoise-paired --help >/dev/null
      qiime dada2 denoise-pyro --help >/dev/null
      qiime feature-classifier classify-sklearn --help >/dev/null
      qiime phylogeny align-to-tree-mafft-fasttree --help >/dev/null
      qiime diversity core-metrics-phylogenetic --help >/dev/null
      biom --version
      echo 'QIIME2_ENVIRONMENT_SMOKE=PASS'
    } > qiime2_environment_check.txt 2>&1
    """
}

workflow {
    if (!params.classifier) {
        error 'Provide --classifier references/silva_classifier.qza'
    }
    AMPLICON_ENVIRONMENT_CHECK(file(params.classifier, checkIfExists: true))
}
