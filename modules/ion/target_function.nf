process ION_TARGET_FUNCTION_SUMMARY {
    tag 'Target Species reference-functional potential'
    label 'process_low'
    publishDir "${params.outdir}/ion/target_function", mode: 'copy'

    input:
    path abundance
    path raw_counts
    path functional_database

    output:
    path 'target_function', emit: results
    path 'target_function.functional_summary.json', emit: summary

    script:
    """
    python3 ${projectDir}/bin/gmp_target_function.py \
      --abundance ${abundance} \
      --raw-counts ${raw_counts} \
      --database ${functional_database} \
      --output-dir target_function
    table_args=()
    for table in target_function/*_potential.tsv; do
      [[ -f "\$table" ]] || continue
      label=\$(basename "\$table" _potential.tsv)
      table_args+=(--table "\${label}_potential=\$table")
    done
    if [[ \${#table_args[@]} -gt 0 ]]; then
      python3 ${projectDir}/bin/gmp_function_view.py \
        --method 'Target Species reference-functional potential' \
        --evidence predicted \
        "\${table_args[@]}" \
        --output target_function/target_functional_profile.html
    fi
    cp target_function/target_functional_summary.json target_function.functional_summary.json
    """

    stub:
    """
    mkdir -p target_function
    echo '{}' > target_function.functional_summary.json
    """
}
