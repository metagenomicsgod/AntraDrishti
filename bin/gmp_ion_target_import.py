#!/usr/bin/env python3
"""Validate and canonicalize Target Species result tables."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path


ALIASES = {
    "sample_id": {"sample_id", "sample", "sample name"},
    "species": {"species", "species name", "taxon"},
    "raw_count": {"raw_count", "read count", "raw read count"},
    "normalized_count": {"normalized_count", "normalized read count", "normalized abundance"},
    "present": {"present", "detection", "detected"},
}


def resolve(fields: list[str]) -> dict[str, str | None]:
    lower = {field.strip().lower(): field for field in fields}
    return {name: next((lower[a] for a in aliases if a in lower), None) for name, aliases in ALIASES.items()}


def import_tables(inputs: list[Path], output_dir: Path) -> dict:
    rows, issues = [], []
    for path in inputs:
        delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            mapping = resolve(reader.fieldnames or [])
            if not mapping["species"] or not mapping["raw_count"]:
                raise ValueError(f"{path}: species and raw-count columns are required")
            for index, row in enumerate(reader, 2):
                sample_id = row.get(mapping["sample_id"] or "", "") or path.stem
                species = row[mapping["species"]].strip()
                try:
                    raw_count = float(row[mapping["raw_count"]])
                except ValueError:
                    issues.append({"file": str(path), "row": index, "issue": "invalid raw count"}); continue
                normalized = row.get(mapping["normalized_count"] or "", "")
                try:
                    normalized_value = float(normalized) if normalized != "" else ""
                except ValueError:
                    normalized_value = ""; issues.append({"file": str(path), "row": index, "issue": "invalid normalized count"})
                detected_text = row.get(mapping["present"] or "", "").strip().lower()
                present = detected_text in {"present", "detected", "yes", "true", "1"} if detected_text else ""
                cross = ""
                if species.lower() in {"escherichia coli", "shigella"}:
                    cross = "E. coli/Shigella cross-reactivity"
                elif species.lower() in {"streptococcus infantarius", "streptococcus equinus"}:
                    cross = "S. infantarius/S. equinus cross-reactivity"
                rows.append({"sample_id": sample_id, "species": species, "raw_count": raw_count,
                             "normalized_count": normalized_value, "present": present,
                             "cross_reactivity_warning": cross, "source_file": str(path)})
    output_dir.mkdir(parents=True, exist_ok=True)
    fields = ["sample_id", "species", "raw_count", "normalized_count", "present",
              "cross_reactivity_warning", "source_file"]
    with (output_dir / "target_species_canonical.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t"); writer.writeheader(); writer.writerows(rows)
    with (output_dir / "target_species_import_issues.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["file", "row", "issue"], delimiter="\t"); writer.writeheader(); writer.writerows(issues)
    summary = {"records": len(rows), "samples": len({r['sample_id'] for r in rows}), "issues": len(issues)}
    (output_dir / "target_species_import_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    print(json.dumps(import_tables([Path(p) for p in args.input], Path(args.output_dir)), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
