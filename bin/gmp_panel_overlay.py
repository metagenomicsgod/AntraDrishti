#!/usr/bin/env python3
"""Overlay the verified Ion target catalogue on broad 16S taxonomy results."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

from gmp_ion_reference import read_catalogue
from gmp_taxonomy_profile import read_table
from gmp_tree_view import load_taxonomy


def _key(value: str) -> str:
    return " ".join(value.strip().lower().replace("_", " ").split())


def _species_name(lineage: dict[str, str]) -> str:
    genus = lineage.get("genus", "").strip()
    species = lineage.get("species", "").strip()
    if not genus or not species or species.lower() in {"sp.", "uncultured", "unclassified"}:
        return ""
    if _key(species).startswith(_key(genus) + " "):
        return species
    return f"{genus} {species}"


def run(taxonomy_path: Path, feature_table: Path, catalogue_path: Path,
        output_dir: Path) -> dict:
    catalogue, aliases = read_catalogue(catalogue_path)
    samples, features = read_table(feature_table)
    taxonomy = load_taxonomy(taxonomy_path)
    catalogue_by_vendor = {row["vendor_species_name"]: row for row in catalogue}
    totals = [sum(values[index] for values in features.values()) for index in range(len(samples))]
    evidence: dict[str, dict[str, object]] = {}
    species_level_features = 0

    for feature_id, values in features.items():
        species = _species_name(taxonomy.get(feature_id, {}))
        if not species:
            continue
        species_level_features += 1
        vendor = aliases.get(_key(species))
        if not vendor:
            continue
        record = evidence.setdefault(vendor, {"features": set(), "counts": [0.0] * len(samples)})
        record["features"].add(feature_id)
        for index, value in enumerate(values):
            record["counts"][index] += value

    output_dir.mkdir(parents=True, exist_ok=True)
    output = output_dir / "panel_species_detection.tsv"
    fields = [
        "sample_id", "vendor_species_name", "accepted_species_name", "panel_order",
        "supporting_features", "read_count", "relative_abundance_percent", "detected",
        "species", "raw_count", "normalized_count", "present",
        "evidence_method", "interpretation",
    ]
    detected_labels: set[str] = set()
    detected_sample_pairs = 0
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for row in catalogue:
            vendor = row["vendor_species_name"]
            record = evidence.get(vendor, {"features": set(), "counts": [0.0] * len(samples)})
            for index, sample in enumerate(samples):
                count = float(record["counts"][index])
                detected = count > 0
                if detected:
                    detected_labels.add(vendor)
                    detected_sample_pairs += 1
                writer.writerow({
                    "sample_id": sample,
                    "vendor_species_name": vendor,
                    "accepted_species_name": catalogue_by_vendor[vendor]["accepted_species_name"],
                    "panel_order": row["panel_order"],
                    "supporting_features": len(record["features"]),
                    "read_count": f"{count:.8g}",
                    "relative_abundance_percent": f"{(count / totals[index] * 100) if totals[index] else 0:.8f}",
                    "detected": str(detected).lower(),
                    "species": vendor,
                    "raw_count": f"{count:.8g}",
                    "normalized_count": f"{(count / totals[index]) if totals[index] else 0:.8f}",
                    "present": str(detected).lower(),
                    "evidence_method": "16s_taxonomy_overlay",
                    "interpretation": "Panel organism supported by species-level 16S taxonomy; not a Target Species Pool confirmation" if detected else "No species-level 16S support",
                })

    summary = {
        "status": "PASS",
        "method": "16S taxonomy panel overlay",
        "vendor_advertised_targets": 73,
        "verified_public_catalogue_labels": len(catalogue),
        "samples": len(samples),
        "features": len(features),
        "species_level_features": species_level_features,
        "panel_labels_supported_in_cohort": len(detected_labels),
        "sample_panel_detections": detected_sample_pairs,
        "all_other_taxa_retained": True,
        "output": output.name,
        "warnings": [
            "The public Thermo Fisher Table 1 displays 72 labels although the assay is advertised as 73 targets.",
            "A 16S species-level assignment is supportive evidence and is not equivalent to confirmation by the Target Species Pool.",
        ],
    }
    (output_dir / "panel_detection_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--taxonomy", type=Path, required=True)
    parser.add_argument("--feature-table", type=Path, required=True)
    parser.add_argument("--catalogue", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    summary = run(args.taxonomy, args.feature_table, args.catalogue, args.output_dir)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
