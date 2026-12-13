process SAMTOOLS_QC {
    tag "${meta.library_id}"
    label 'process_low'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path('samtools/*.txt'), emit: reports
    path 'versions_samtools.yml', emit: versions

    script:
    """
    mkdir -p samtools
    samtools quickcheck -v ${bam} > samtools/${meta.library_id}.quickcheck.txt
    samtools flagstat --threads ${task.cpus} ${bam} > samtools/${meta.library_id}.flagstat.txt
    samtools stats --threads ${task.cpus} ${bam} > samtools/${meta.library_id}.stats.txt
    cat > versions_samtools.yml <<-VERSIONS
    "${task.process}":
      samtools: "\$(samtools --version | head -n 1 | awk '{print \$2}')"
    VERSIONS
    """

    stub:
    """
    mkdir -p samtools
    touch samtools/${meta.library_id}.quickcheck.txt samtools/${meta.library_id}.flagstat.txt samtools/${meta.library_id}.stats.txt
    echo 'stub: true' > versions_samtools.yml
    """
}
