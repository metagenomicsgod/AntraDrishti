process QIIME2_ION_16S {
    tag 'Combined-panel 16S community'
    label 'process_medium'
    publishDir "${params.outdir}/ion/16s", mode: 'copy'

    input:
    tuple val(records), path(reads)

    output:
    path 'ion_16s/demux.qza', emit: demux
    path 'ion_16s/asv_table.qza', emit: table
    path 'ion_16s/rep_seqs.qza', emit: sequences
    path 'ion_16s/denoise_stats.qza', emit: stats
    path 'ion_16s/base_transition_stats.qza', emit: base_transition_stats
    path 'ion_16s/qiime_manifest_summary.json', emit: manifest_summary

    script:
    // Nextflow collect() emits an ArrayBag whose internal graph is not safe for
    // Groovy JsonOutput. Copy only the scalar manifest fields into plain maps.
    def cleanRecords = []
    records.each { row ->
        cleanRecords.add([
            library_id: row.library_id?.toString() ?: '',
            sample_id: row.sample_id?.toString() ?: '',
            layout: row.layout?.toString() ?: '',
            r1: row.r1?.toString() ?: '',
            r2: row.r2?.toString() ?: '',
            bam: row.bam?.toString() ?: '',
            marker_type: row.marker_type?.toString() ?: '',
            run_id: row.run_id?.toString() ?: ''
        ])
    }
    def recordsJson = groovy.json.JsonOutput.toJson(cleanRecords)
    def recordsBase64 = recordsJson.getBytes('UTF-8').encodeBase64().toString()
    def trim = params.ion_trim_left ?: 0
    def trunc = params.ion_trunc_len ?: 0
    """
    mkdir -p ion_16s
    printf '%s' '${recordsBase64}' | base64 --decode > ion_16s/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py \\
      --manifest ion_16s/rows.json --staged \\
      --output-dir ion_16s
    qiime tools import \\
      --type 'SampleData[SequencesWithQuality]' \\
      --input-path ion_16s/single_end_manifest.tsv \\
      --input-format SingleEndFastqManifestPhred33V2 \\
      --output-path ion_16s/demux.qza
    qiime dada2 denoise-pyro \\
      --i-demultiplexed-seqs ion_16s/demux.qza \\
      --p-trim-left ${trim} --p-trunc-len ${trunc} \\
      --p-n-threads ${task.cpus} \\
      --o-table ion_16s/asv_table.qza \\
      --o-representative-sequences ion_16s/rep_seqs.qza \\
      --o-denoising-stats ion_16s/denoise_stats.qza \\
      --o-base-transition-stats ion_16s/base_transition_stats.qza
    """
}
