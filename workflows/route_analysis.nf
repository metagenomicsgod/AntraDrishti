process ROUTE_VALIDATED_MANIFEST {
    tag 'deterministic assay routing'
    publishDir "${params.outdir}/routing", mode: 'copy'

    input:
    path manifest

    output:
    path 'routing/routing_plan.tsv', emit: plan
    path 'routing/routing_summary.json', emit: summary
    path 'routing/manifests/*.json', emit: manifests
    path 'routing/plans/*.plan.json', emit: plans

    script:
    """
    python3 ${projectDir}/bin/gmp_route.py \\
      --manifest ${manifest} \\
      --catalog ${projectDir}/config/process_catalog.json \\
      --output-dir routing
    """
}

workflow ROUTE_ANALYSIS {
    take:
    manifest
    main:
    ROUTE_VALIDATED_MANIFEST(manifest)

    emit:
    plan = ROUTE_VALIDATED_MANIFEST.out.plan
    summary = ROUTE_VALIDATED_MANIFEST.out.summary
    manifests = ROUTE_VALIDATED_MANIFEST.out.manifests
    plans = ROUTE_VALIDATED_MANIFEST.out.plans
}
