process QIIME2_16S_DENOISE {
    tag 'generic short-read 16S batch'
    label 'process_medium'
    publishDir "${params.outdir}/16s/denoise", mode: 'copy'

    input:
    tuple val(records), path(reads)

    output:
    path 'qiime2/demux.qza', emit: demux
    path 'qiime2/asv_table.qza', emit: table
    path 'qiime2/rep_seqs.qza', emit: sequences
    path 'qiime2/denoise_stats.qza', emit: stats
    path 'qiime2/base_transition_stats.qza', emit: base_transition_stats, optional: true
    path 'qiime2/qiime_manifest_summary.json', emit: manifest_summary
    path 'versions_qiime2.yml', emit: versions

    script:
    // Convert Nextflow's collected ArrayBag into scalar-only maps before JSON
    // serialization; serializing ArrayBag directly can recurse indefinitely.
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
    def truncF = params.qiime_trunc_len_f ?: 0
    def truncR = params.qiime_trunc_len_r ?: 0
    def trimF = params.qiime_trim_left_f ?: 0
    def trimR = params.qiime_trim_left_r ?: 0
    def denoiser = params.amplicon_denoiser ?: 'dada2'
    def deblurLength = params.deblur_trim_length ?: 400
    def deblurIdFlag = denoiser == 'deblur' ? '--deblur-safe-ids' : ''
    """
    mkdir -p qiime2
    printf '%s' '${recordsBase64}' | base64 --decode > qiime2/rows.json
    python3 ${projectDir}/bin/gmp_qiime_manifest.py \
      --manifest qiime2/rows.json \
      --staged \
      ${deblurIdFlag} \
      --output-dir qiime2

    if [ -s qiime2/paired_end_manifest.tsv ]; then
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
    VERSIONS
    """
}
