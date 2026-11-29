#!/usr/bin/env python3
"""Create deterministic assay manifests and QC plans from a validated manifest."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from gmp_plan import build as build_process_plan
from gmp_modes import COMBINED_PANEL_MODE, canonical_analysis_mode


BRANCHES = {
    ("generic_16s", "16s", "short"): "generic_16s_short",
    ("generic_16s", "16s", "long"): "generic_16s_long",
    (COMBINED_PANEL_MODE, "16s", "short"): "ion_16s_pool",
    (COMBINED_PANEL_MODE, "target_species", "short"): "ion_target_species_pool",
}


def qc_steps(row: dict) -> list[str]:
    steps = ["file_integrity", "read_statistics"]
    if row.get("bam"):
        steps += ["samtools_quickcheck", "samtools_stats"]
    else:
        steps += ["fastqc"]
    if canonical_analysis_mode(row["analysis_mode"]) == COMBINED_PANEL_MODE:
        steps += ["barcode_validation", "ion_pool_qc"]
    elif row["analysis_mode"] == "generic_16s":
        steps += ["primer_status_check", "amplicon_length_qc"]
    return steps


def route(manifest_path: Path, output_dir: Path, catalog_path: Path | None = None,
          options: dict | None = None) -> dict:
    rows = json.loads(manifest_path.read_text(encoding="utf-8"))
    output_dir.mkdir(parents=True, exist_ok=True)
    branch_rows: dict[str, list[dict]] = defaultdict(list)
    routing_rows = []

    for row in rows:
        row["analysis_mode"] = canonical_analysis_mode(row["analysis_mode"])
        key = (row["analysis_mode"], row["marker_type"], row["read_type"])
        branch = BRANCHES.get(key)
        if not branch:
            raise ValueError(f"unsupported routing combination for {row['library_id']}: {key}")
        planned_qc = qc_steps(row)
        routed = {**row, "branch": branch, "qc_steps": planned_qc}
        branch_rows[branch].append(routed)
        routing_rows.append({
            "sample_id": row["sample_id"],
            "library_id": row["library_id"],
            "analysis_mode": row["analysis_mode"],
            "marker_type": row["marker_type"],
            "read_type": row["read_type"],
            "branch": branch,
            "qc_steps": ";".join(planned_qc),
        })

    manifest_dir = output_dir / "manifests"
    manifest_dir.mkdir(exist_ok=True)
    for branch, branch_manifest in branch_rows.items():
        (manifest_dir / f"{branch}.json").write_text(
            json.dumps(branch_manifest, indent=2), encoding="utf-8"
        )
    if catalog_path:
        catalog = json.loads(catalog_path.read_text(encoding="utf-8"))
        plan_dir = output_dir / "plans"
        plan_dir.mkdir(exist_ok=True)
        for branch in branch_rows:
            branch_options = {}
            steps = build_process_plan(catalog, branch, branch_options)
            (plan_dir / f"{branch}.plan.json").write_text(
                json.dumps({"branch": branch, "options": branch_options, "steps": steps}, indent=2),
                encoding="utf-8",
            )
    with (output_dir / "routing_plan.tsv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["sample_id", "library_id", "analysis_mode", "marker_type", "read_type", "branch", "qc_steps"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader(); writer.writerows(routing_rows)

    sample_modes: dict[str, set[str]] = defaultdict(set)
    for row in rows:
        sample_modes[row["sample_id"]].add(row["analysis_mode"])
    cohort_warnings = [
        {"sample_id": sample, "warning": "sample contains multiple analysis modes; compare outputs separately"}
        for sample, modes in sample_modes.items() if len(modes) > 1
    ]
    summary = {
        "libraries": len(rows),
        "samples": len(sample_modes),
        "branches": dict(sorted(Counter(r["branch"] for r in routing_rows).items())),
        "cohort_warnings": cohort_warnings,
    }
    (output_dir / "routing_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--catalog")
    args = parser.parse_args()
    route(Path(args.manifest), Path(args.output_dir),
          Path(args.catalog) if args.catalog else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
