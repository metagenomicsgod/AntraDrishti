#!/usr/bin/env python3
"""Pivot canonical Target Species reports into a library-by-species table."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


def run(inputs: list[Path], metadata_path: Path, output: Path,
        raw_output: Path | None = None) -> None:
    with metadata_path.open(newline="", encoding="utf-8-sig") as handle:
        metadata = list(csv.DictReader(handle))
    library_ids = {row["library_id"] for row in metadata if row.get("library_id")}
    biological_to_target = {(row.get("biological_sample_id") or row.get("sample_id", "")): row["library_id"] for row in metadata
                            if row.get("marker_type") == "target_species"}
    values = defaultdict(lambda: defaultdict(float))
    raw_values = defaultdict(lambda: defaultdict(float))
    samples = set(); species_set = set()
    for path in inputs:
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter="\t")
            fields = set(reader.fieldnames or [])
            species_field = "species_name" if "species_name" in fields else "species"
            value_field = next((name for name in ("normalized_abundance", "normalized_count", "mapped_reads", "raw_count") if name in fields), None)
            raw_field = next((name for name in ("mapped_reads", "raw_count", "read_count") if name in fields), None)
            if species_field not in fields or not value_field:
                raise ValueError(f"{path}: canonical species/value columns not found")
            for row in reader:
                identifier = row.get("library_id") or row.get("sample_id", "")
                library_id = identifier if identifier in library_ids else biological_to_target.get(identifier)
                if not library_id:
                    continue
                raw = row.get(value_field, "")
                if raw == "":
                    raw = row.get("raw_count", "0")
                value = float(raw or 0)
                species = row[species_field]
                samples.add(library_id); species_set.add(species)
                values[species][library_id] += value
                if raw_field:
                    raw_values[species][library_id] += float(row.get(raw_field, "0") or 0)
    ordered_samples = sorted(samples)
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["feature_id", *ordered_samples])
        for species in sorted(species_set):
            writer.writerow([species, *[values[species].get(sample, 0.0) for sample in ordered_samples]])
    if raw_output is not None:
        raw_output.parent.mkdir(parents=True, exist_ok=True)
        with raw_output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["feature_id", *ordered_samples])
            for species in sorted(species_set):
                writer.writerow([species, *[raw_values[species].get(sample, 0.0) for sample in ordered_samples]])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--raw-output")
    args = parser.parse_args()
    run([Path(path) for path in args.input], Path(args.metadata), Path(args.output),
        Path(args.raw_output) if args.raw_output else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
