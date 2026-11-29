#!/usr/bin/env python3
"""Flag prevalence/abundance-enriched features in negative controls."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from gmp_statistics import load_metadata, load_wide_table


NEGATIVE_CONTROLS = {"no_template_control", "extraction_blank", "library_blank"}


def run(table: Path, metadata_path: Path, output: Path, prevalence_ratio: float,
        abundance_ratio: float, min_control_prevalence: float, remove: bool) -> dict:
    samples, features = load_wide_table(table)
    metadata = load_metadata(metadata_path)
    negative = [i for i, sample in enumerate(samples)
                if metadata.get(sample, {}).get("control_type") in NEGATIVE_CONTROLS]
    biological = [i for i, sample in enumerate(samples)
                  if metadata.get(sample, {}).get("control_type") == "sample"]
    output.mkdir(parents=True, exist_ok=True)
    rows = []; flagged = set()
    for feature, values in features.items():
        control_prev = sum(values[i] > 0 for i in negative) / len(negative) if negative else 0.0
        sample_prev = sum(values[i] > 0 for i in biological) / len(biological) if biological else 0.0
        control_mean = sum(values[i] for i in negative) / len(negative) if negative else 0.0
        sample_mean = sum(values[i] for i in biological) / len(biological) if biological else 0.0
        prevalence_flag = bool(negative and biological and control_prev >= min_control_prevalence
                               and control_prev >= prevalence_ratio * max(sample_prev, 1 / len(biological)))
        abundance_flag = bool(negative and biological and control_mean > 0
                              and control_mean >= abundance_ratio * max(sample_mean, 1e-12))
        is_flagged = prevalence_flag or abundance_flag
        if is_flagged:
            flagged.add(feature)
        rows.append({"feature_id": feature, "control_prevalence": control_prev,
                     "sample_prevalence": sample_prev, "control_mean": control_mean,
                     "sample_mean": sample_mean, "prevalence_flag": str(prevalence_flag).lower(),
                     "abundance_flag": str(abundance_flag).lower(), "suspected_contaminant": str(is_flagged).lower()})
    fields = ["feature_id", "control_prevalence", "sample_prevalence", "control_mean",
              "sample_mean", "prevalence_flag", "abundance_flag", "suspected_contaminant"]
    with (output / "contaminant_flags.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t"); writer.writeheader(); writer.writerows(rows)
    with (output / "analysis_feature_table.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t"); writer.writerow(["feature_id", *samples])
        for feature, values in features.items():
            if not remove or feature not in flagged:
                writer.writerow([feature, *values])
    warnings = []
    if not negative:
        warnings.append("no negative controls were available; contaminant flagging was not possible")
    if not biological:
        warnings.append("no biological samples were available for contaminant comparison")
    summary = {"negative_controls": len(negative), "biological_samples": len(biological),
               "features": len(features), "suspected_contaminants": len(flagged),
               "removal_enabled": remove, "warnings": warnings}
    (output / "contaminant_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-table", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--prevalence-ratio", type=float, default=2.0)
    parser.add_argument("--abundance-ratio", type=float, default=10.0)
    parser.add_argument("--min-control-prevalence", type=float, default=0.5)
    parser.add_argument("--remove", action="store_true")
    args = parser.parse_args()
    run(Path(args.feature_table), Path(args.metadata), Path(args.output_dir),
        args.prevalence_ratio, args.abundance_ratio, args.min_control_prevalence, args.remove)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
