process ION_TARGET_MAPPING {
    tag "${meta.library_id}"
    label 'process_medium'
    publishDir "${params.outdir}/ion/target_species", mode: 'copy', \
        saveAs: { filename -> "${meta.library_id}/${filename}" }

    input:
    tuple val(meta), path(reads)
    path reference_index
    path reference_metadata

    output:
    tuple val(meta), path('target_species/target_species_report.tsv'), emit: canonical
    tuple val(meta), path('target_species/target_species.bam'), emit: bam
    tuple val(meta), path('target_species/target_species.idxstats.tsv'), emit: idxstats
    tuple val(meta), path('target_species/target_species_mapping_summary.json'), emit: summary

    script:
    def inputs = reads.join(' ')
    """
    mkdir -p target_species
    minimap2 -ax sr -t ${task.cpus} ${reference_index} ${inputs} | \
      samtools view -@ ${task.cpus} -b -q ${params.ion_target_min_mapq} | \
      samtools sort -@ ${task.cpus} -o target_species/target_species.bam
    samtools index target_species/target_species.bam
    samtools idxstats target_species/target_species.bam > target_species/target_species.idxstats.tsv
    python3 ${projectDir}/bin/gmp_target_mapping.py \
      --idxstats target_species/target_species.idxstats.tsv \
      --metadata ${reference_metadata} \
      --catalogue ${projectDir}/references/ion_target_species/panel_species.tsv \
      --library-id '${meta.library_id}' \
      --sample-id '${meta.sample_id}' \
      --min-reads ${params.ion_target_min_reads} \
      --min-fraction ${params.ion_target_min_fraction} \
      --summary target_species/target_species_mapping_summary.json \
      --output target_species/target_species_report.tsv
    """

    stub:
    """
    mkdir -p target_species
    touch target_species/target_species_report.tsv target_species/target_species.bam target_species/target_species.idxstats.tsv
    echo '{}' > target_species/target_species_mapping_summary.json
    """
}
