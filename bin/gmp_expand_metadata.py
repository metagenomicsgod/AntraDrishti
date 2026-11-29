#!/usr/bin/env python3
"""Expand biological-sample metadata to library IDs used in assay feature tables."""

from __future__ import annotations

import argparse
import csv
from pathlib import Path


def run(metadata: Path, samplesheet: Path, output: Path, qiime_output: Path | None = None) -> None:
    with metadata.open(newline="", encoding="utf-8-sig") as handle:
        meta_rows = list(csv.DictReader(handle))
    with samplesheet.open(newline="", encoding="utf-8-sig") as handle:
        libraries = list(csv.DictReader(handle))
    by_sample = {row["sample_id"]: row for row in meta_rows}
    fields = ["sample_id", "biological_sample_id", "library_id", "marker_type", *[
        field for field in (meta_rows[0].keys() if meta_rows else []) if field != "sample_id"
    ]]
    output.parent.mkdir(parents=True, exist_ok=True)
    expanded = []
    for library in libraries:
        biological_id = library["sample_id"]
        if biological_id not in by_sample:
            continue
        metadata_row = by_sample[biological_id]
        expanded.append({"sample_id": library["library_id"],
                         "biological_sample_id": biological_id,
                         "library_id": library["library_id"],
                         "marker_type": library.get("marker_type", ""),
                         **{key: value for key, value in metadata_row.items() if key != "sample_id"}})
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(expanded)
    if qiime_output:
        qiime_output.parent.mkdir(parents=True, exist_ok=True)
        qiime_fields = ["sample-id", *fields[1:]]
        with qiime_output.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(handle, fieldnames=qiime_fields, delimiter="\t")
            writer.writeheader()
            for row in expanded:
                writer.writerow({"sample-id": row["sample_id"], **{key: row[key] for key in fields[1:]}})


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--samplesheet", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--qiime-output")
    args = parser.parse_args()
    run(Path(args.metadata), Path(args.samplesheet), Path(args.output),
        Path(args.qiime_output) if args.qiime_output else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
