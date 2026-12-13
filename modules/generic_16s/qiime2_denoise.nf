process QIIME2_16S_DENOISE {
    tag 'generic short-read 16S batch'
    label 'process_medium'
    publishDir "${params.outdir}/16s/denoise", mode: 'copy'

    input:
    // Each read file gets its own folder: libraries from different runs often share file names.
    tuple val(records), path(reads, stageAs: 'reads/input???/*')

    output:
    path 'qiime2/demux.qza', emit: demux
    path 'qiime2/asv_table.qza', emit: table
    path 'qiime2/rep_seqs.qza', emit: sequences
    // DADA2 and Deblur write QIIME 2 stats; UNOISE3 writes a per-sample read-count table instead.
    path 'qiime2/denoise_stats.qza', emit: stats, optional: true
    path 'qiime2/unoise_stats.tsv', emit: unoise_stats, optional: true
    path 'qiime2/unoise_summary.json', emit: unoise_summary, optional: true
    path 'qiime2/base_transition_stats.qza', emit: base_transition_stats, optional: true
    path 'qiime2/qiime_manifest_summary.json', emit: manifest_summary
    path 'versions_qiime2.yml', emit: versions

    script:
    // Convert Nextflow's collected ArrayBag into scalar-only maps before JSON
    // serialization; serializing ArrayBag directly can recurse indefinitely.
    // Reads arrive in record order (r1, then r2 when present), so each record
    // takes its staged paths from the list in turn.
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
    def truncF = params.qiime_trunc_len_f ?: 0
    def truncR = params.qiime_trunc_len_r ?: 0
    def trimF = params.qiime_trim_left_f ?: 0
    def trimR = params.qiime_trim_left_r ?: 0
    def denoiser = params.amplicon_denoiser ?: 'dada2'
    def deblurLength = params.deblur_trim_length ?: 400
    def deblurIdFlag = denoiser == 'deblur' ? '--deblur-safe-ids' : ''
    def unoiseMaxee = params.unoise_maxee ?: 1.0
    def unoiseMinsize = params.unoise_minsize ?: 8
    def unoiseAlpha = params.unoise_alpha ?: 2.0
    """
    mkdir -p qiime2
    printf '%s' '${recordsBase64}' | base64 --decode > qiime2/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py \
      --manifest qiime2/rows.json \
      ${deblurIdFlag} \
      --output-dir qiime2

    if [[ '${denoiser}' == 'unoise3' ]]; then
      if [ -s qiime2/paired_end_manifest.tsv ]; then
        qiime tools import \
          --type 'SampleData[PairedEndSequencesWithQuality]' \
          --input-path qiime2/paired_end_manifest.tsv \
          --input-format PairedEndFastqManifestPhred33V2 \
          --output-path qiime2/demux.qza
      else
        qiime tools import \
          --type 'SampleData[SequencesWithQuality]' \
          --input-path qiime2/single_end_manifest.tsv \
          --input-format SingleEndFastqManifestPhred33V2 \
          --output-path qiime2/demux.qza
      fi
      # UNOISE3 via vsearch: merge, filter by expected errors, denoise, remove chimeras, map reads.
      python3 ${projectDir}/bin/gmp_unoise.py \
        --qiime-dir qiime2 --output-dir qiime2/unoise \
        --threads ${task.cpus} --maxee ${unoiseMaxee} \
        --minsize ${unoiseMinsize} --alpha ${unoiseAlpha}
      biom convert \
        -i qiime2/unoise/feature_table.tsv -o qiime2/unoise/feature_table.biom \
        --table-type="OTU table" --to-hdf5
      qiime tools import \
        --type 'FeatureTable[Frequency]' --input-format BIOMV210Format \
        --input-path qiime2/unoise/feature_table.biom \
        --output-path qiime2/asv_table.qza
      qiime tools import \
        --type 'FeatureData[Sequence]' \
        --input-path qiime2/unoise/rep_seqs.fasta \
        --output-path qiime2/rep_seqs.qza
      cp qiime2/unoise/unoise_stats.tsv qiime2/unoise/unoise_summary.json qiime2/
    elif [ -s qiime2/paired_end_manifest.tsv ]; then
      qiime tools import \
        --type 'SampleData[PairedEndSequencesWithQuality]' \
        --input-path qiime2/paired_end_manifest.tsv \
        --input-format PairedEndFastqManifestPhred33V2 \
        --output-path qiime2/demux.qza
      if [[ '${denoiser}' == 'deblur' ]]; then
        qiime vsearch merge-pairs \
          --i-demultiplexed-seqs qiime2/demux.qza \
          --p-threads ${task.cpus} \
          --o-merged-sequences qiime2/joined.qza \
          --o-unmerged-sequences qiime2/unjoined.qza
        qiime quality-filter q-score \
          --i-demux qiime2/joined.qza \
          --o-filtered-sequences qiime2/joined_filtered.qza \
          --o-filter-stats qiime2/join_filter_stats.qza
        qiime deblur denoise-16S \
          --i-demultiplexed-seqs qiime2/joined_filtered.qza \
          --p-trim-length ${deblurLength} --p-sample-stats \
          --p-jobs-to-start ${task.cpus} \
          --o-table qiime2/asv_table_deblur.qza \
          --o-representative-sequences qiime2/rep_seqs.qza \
          --o-stats qiime2/denoise_stats.qza
        qiime feature-table rename-ids \
          --i-table qiime2/asv_table_deblur.qza \
          --m-metadata-file qiime2/qiime_sample_mapping.tsv \
          --m-metadata-column library-id \
          --p-axis sample --p-strict \
          --o-renamed-table qiime2/asv_table.qza
      else
        qiime dada2 denoise-paired \
          --i-demultiplexed-seqs qiime2/demux.qza \
          --p-trim-left-f ${trimF} --p-trim-left-r ${trimR} \
          --p-trunc-len-f ${truncF} --p-trunc-len-r ${truncR} \
          --p-n-threads ${task.cpus} \
          --o-table qiime2/asv_table.qza \
          --o-representative-sequences qiime2/rep_seqs.qza \
          --o-denoising-stats qiime2/denoise_stats.qza \
          --o-base-transition-stats qiime2/base_transition_stats.qza
      fi
    else
      qiime tools import \
        --type 'SampleData[SequencesWithQuality]' \
        --input-path qiime2/single_end_manifest.tsv \
        --input-format SingleEndFastqManifestPhred33V2 \
        --output-path qiime2/demux.qza
      if [[ '${denoiser}' == 'deblur' ]]; then
        qiime quality-filter q-score \
          --i-demux qiime2/demux.qza \
          --o-filtered-sequences qiime2/single_filtered.qza \
          --o-filter-stats qiime2/single_filter_stats.qza
        qiime deblur denoise-16S \
          --i-demultiplexed-seqs qiime2/single_filtered.qza \
          --p-trim-length ${deblurLength} --p-sample-stats \
          --p-jobs-to-start ${task.cpus} \
          --o-table qiime2/asv_table_deblur.qza \
          --o-representative-sequences qiime2/rep_seqs.qza \
          --o-stats qiime2/denoise_stats.qza
        qiime feature-table rename-ids \
          --i-table qiime2/asv_table_deblur.qza \
          --m-metadata-file qiime2/qiime_sample_mapping.tsv \
          --m-metadata-column library-id \
          --p-axis sample --p-strict \
          --o-renamed-table qiime2/asv_table.qza
      else
        qiime dada2 denoise-single \
          --i-demultiplexed-seqs qiime2/demux.qza \
          --p-trim-left ${trimF} --p-trunc-len ${truncF} \
          --p-n-threads ${task.cpus} \
          --o-table qiime2/asv_table.qza \
          --o-representative-sequences qiime2/rep_seqs.qza \
          --o-denoising-stats qiime2/denoise_stats.qza \
          --o-base-transition-stats qiime2/base_transition_stats.qza
      fi
    fi

    cat > versions_qiime2.yml <<-VERSIONS
    "${task.process}":
      qiime2: "\$(qiime --version | head -n 1)"
      denoiser: "${denoiser}"
      vsearch: "\$(vsearch --version 2>&1 | head -n 1 | awk '{print \$2}' | tr -d ',')"
    VERSIONS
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
    mkdir -p qiime2
    printf '%s' '${stubJson}' | base64 --decode > qiime2/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py --manifest qiime2/rows.json --output-dir qiime2 > /dev/null
    for m in qiime2/*_manifest.tsv; do
      tail -n +2 "\$m" | tr -d '\r' | tr '\t' '\n' | grep '^/' | while read -r f; do test -s "\$f" || { echo "missing read file \$f"; exit 1; }; done
    done
    touch qiime2/demux.qza qiime2/asv_table.qza qiime2/rep_seqs.qza qiime2/denoise_stats.qza
    echo 'stub: true' > versions_qiime2.yml
    """
}
