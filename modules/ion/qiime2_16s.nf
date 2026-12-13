process QIIME2_ION_16S {
    tag 'Combined-panel 16S community'
    label 'process_medium'
    publishDir "${params.outdir}/ion/16s", mode: 'copy'

    input:
    // Each read file gets its own folder: libraries from different chips often share file names.
    tuple val(records), path(reads, stageAs: 'reads/input???/*')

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
    // Reads arrive in record order, so each record takes its staged path in turn.
    def stagedReads = (reads instanceof List ? reads : [reads]).collect { it.toString() }
    def fileCounts = records.collect { row -> (row.r1 ? 1 : 0) + (row.r2 ? 1 : 0) }
    def firstRead = fileCounts.inject([0]) { starts, n -> starts + [starts.last() + n] }
    def nextRead = firstRead.last()
    def cleanRecords = []
    records.eachWithIndex { row, i ->
        def r1 = row.r1 ? stagedReads[firstRead[i]] : ''
        def r2 = row.r2 ? stagedReads[firstRead[i] + (row.r1 ? 1 : 0)] : ''
        cleanRecords.add([
            library_id: row.library_id?.toString() ?: '',
            sample_id: row.sample_id?.toString() ?: '',
            layout: row.layout?.toString() ?: '',
            r1: r1 ?: '',
            r2: r2 ?: '',
            bam: row.bam?.toString() ?: '',
            marker_type: row.marker_type?.toString() ?: '',
            run_id: row.run_id?.toString() ?: ''
        ])
    }
    if (nextRead != stagedReads.size()) {
        error "QIIME 2 import: ${stagedReads.size()} read files staged but the records name ${nextRead}"
    }
    def recordsJson = groovy.json.JsonOutput.toJson(cleanRecords)
    def recordsBase64 = recordsJson.getBytes('UTF-8').encodeBase64().toString()
    def trim = params.ion_trim_left ?: 0
    def trunc = params.ion_trunc_len ?: 0
    """
    mkdir -p ion_16s
    printf '%s' '${recordsBase64}' | base64 --decode > ion_16s/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py \\
      --manifest ion_16s/rows.json \\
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

    stub:
    def stubReads = (reads instanceof List ? reads : [reads]).collect { it.toString() }
    def stubCounts = records.collect { row -> (row.r1 ? 1 : 0) + (row.r2 ? 1 : 0) }
    def stubFirst = stubCounts.inject([0]) { starts, n -> starts + [starts.last() + n] }
    if (stubFirst.last() != stubReads.size()) {
        error "QIIME 2 import: ${stubReads.size()} read files staged but the records name ${stubFirst.last()}"
    }
    def stubRows = []
    records.eachWithIndex { row, i ->
        stubRows.add([library_id: row.library_id?.toString() ?: '', sample_id: row.sample_id?.toString() ?: '',
                      layout: row.layout?.toString() ?: '',
                      r1: row.r1 ? stubReads[stubFirst[i]] : '',
                      r2: row.r2 ? stubReads[stubFirst[i] + (row.r1 ? 1 : 0)] : '',
                      bam: '', marker_type: row.marker_type?.toString() ?: '', run_id: row.run_id?.toString() ?: ''])
    }
    def stubJson = groovy.json.JsonOutput.toJson(stubRows).getBytes('UTF-8').encodeBase64().toString()
    """
    mkdir -p ion_16s
    printf '%s' '${stubJson}' | base64 --decode > ion_16s/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py --manifest ion_16s/rows.json --output-dir ion_16s > /dev/null
    tail -n +2 ion_16s/single_end_manifest.tsv | tr -d '\r' | cut -f2 | while read -r f; do test -s "\$f" || { echo "missing read file \$f"; exit 1; }; done
    touch ion_16s/demux.qza ion_16s/asv_table.qza ion_16s/rep_seqs.qza ion_16s/denoise_stats.qza ion_16s/base_transition_stats.qza
    """
}
