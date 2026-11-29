#!/usr/bin/env python3
"""Validate a combined Target Species panel FASTA and its AntraDrishti metadata."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path


def _key(value: str) -> str:
    return " ".join(value.strip().lower().replace("_", " ").split())


def _as_bool(value: str | None, default: bool = True) -> bool:
    if value is None or not value.strip():
        return default
    normalized = value.strip().lower()
    if normalized in {"true", "1", "yes", "y"}:
        return True
    if normalized in {"false", "0", "no", "n"}:
        return False
    raise ValueError(f"invalid boolean value: {value}")


def read_catalogue(path: Path) -> tuple[list[dict], dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required = {"panel_order", "vendor_species_name", "accepted_species_name"}
    if not rows or not required.issubset(rows[0]):
        raise ValueError("panel catalogue requires panel_order, vendor_species_name and accepted_species_name")
    aliases: dict[str, str] = {}
    for row in rows:
        vendor = row["vendor_species_name"].strip()
        accepted = row["accepted_species_name"].strip()
        if not vendor:
            raise ValueError("panel catalogue contains an empty vendor species name")
        names = {vendor, accepted}
        if vendor == "Propionibacterium acnes" and accepted == "Cutibacterium acnes":
            names.add("Propionibacterium acnes (Cutibacterium acnes)")
        for name in names:
            if name:
                previous = aliases.setdefault(_key(name), vendor)
                if previous != vendor:
                    raise ValueError(f"ambiguous catalogue alias: {name}")
    if len({_key(row['vendor_species_name']) for row in rows}) != len(rows):
        raise ValueError("panel catalogue contains duplicate vendor species names")
    return rows, aliases


def read_fasta_ids(path: Path) -> list[str]:
    identifiers: list[str] = []
    with path.open(encoding="utf-8-sig") as handle:
        for number, raw in enumerate(handle, 1):
            if not raw.startswith(">"):
                continue
            identifier = raw[1:].strip().split()[0] if raw[1:].strip() else ""
            if not identifier:
                raise ValueError(f"empty FASTA identifier at line {number}")
            identifiers.append(identifier)
    if not identifiers:
        raise ValueError("reference FASTA contains no records")
    if len(set(identifiers)) != len(identifiers):
        raise ValueError("reference FASTA contains duplicate record identifiers")
    return identifiers


def read_metadata(path: Path) -> list[dict]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"reference_id", "species_name", "amplicon_count"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("target metadata requires reference_id, species_name and amplicon_count")
        rows = list(reader)
    if not rows:
        raise ValueError("target metadata contains no records")
    return rows


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def validate(reference: Path, metadata: Path, catalogue: Path, output_dir: Path) -> dict:
    catalogue_rows, aliases = read_catalogue(catalogue)
    fasta_ids = read_fasta_ids(reference)
    metadata_rows = read_metadata(metadata)
    issues: list[dict[str, str]] = []
    metadata_ids: list[str] = []
    represented: set[str] = set()
    reportable_records = 0
    decoy_records = 0

    for row_number, row in enumerate(metadata_rows, 2):
        reference_id = row["reference_id"].strip()
        species = row["species_name"].strip()
        metadata_ids.append(reference_id)
        vendor = aliases.get(_key(species))
        try:
            reportable = _as_bool(row.get("reportable"), default=True)
        except ValueError as error:
            issues.append({"level": "ERROR", "record": reference_id or str(row_number),
                           "message": str(error)})
            reportable = True
        if reportable and not vendor:
            issues.append({"level": "ERROR", "record": reference_id or str(row_number),
                           "message": f"species is not in the verified panel catalogue: {species}"})
        elif reportable:
            represented.add(vendor)
            reportable_records += 1
        else:
            decoy_records += 1
        try:
            if float(row["amplicon_count"]) <= 0:
                raise ValueError
        except ValueError:
            issues.append({"level": "ERROR", "record": reference_id or str(row_number),
                           "message": "amplicon_count must be a positive number"})

    duplicate_ids = sorted({item for item in metadata_ids if metadata_ids.count(item) > 1})
    for reference_id in duplicate_ids:
        issues.append({"level": "ERROR", "record": reference_id,
                       "message": "duplicate reference_id in metadata"})
    for reference_id in sorted(set(fasta_ids) - set(metadata_ids)):
        issues.append({"level": "ERROR", "record": reference_id,
                       "message": "FASTA record has no metadata row"})
    for reference_id in sorted(set(metadata_ids) - set(fasta_ids)):
        issues.append({"level": "ERROR", "record": reference_id,
                       "message": "metadata reference_id is absent from FASTA"})

    missing_species = [row["vendor_species_name"] for row in catalogue_rows
                       if row["vendor_species_name"] not in represented]
    for species in missing_species:
        issues.append({"level": "WARNING", "record": species,
                       "message": "panel organism is absent from this partial reference and will be reported as unavailable"})

    output_dir.mkdir(parents=True, exist_ok=True)
    with (output_dir / "ion_target_reference_issues.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["level", "record", "message"], delimiter="\t")
        writer.writeheader()
        writer.writerows(issues)
    errors = sum(issue["level"] == "ERROR" for issue in issues)
    warnings = sum(issue["level"] == "WARNING" for issue in issues)
    summary = {
        "status": "FAIL" if errors else ("WARN" if warnings else "PASS"),
        "catalogue_labels": len(catalogue_rows),
        "fasta_records": len(fasta_ids),
        "metadata_records": len(metadata_rows),
        "reportable_records": reportable_records,
        "competitive_decoy_records": decoy_records,
        "represented_panel_labels": len(represented),
        "missing_panel_labels": missing_species,
        "errors": errors,
        "warnings": warnings,
        "reference_sha256": sha256(reference),
        "catalogue": str(catalogue.resolve()),
    }
    (output_dir / "ion_target_reference_validation.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    subparsers = parser.add_subparsers(dest="command", required=True)
    command = subparsers.add_parser("validate")
    command.add_argument("--reference", required=True)
    command.add_argument("--metadata", required=True)
    command.add_argument("--catalogue", required=True)
    command.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    summary = validate(Path(args.reference), Path(args.metadata), Path(args.catalogue), Path(args.output_dir))
    print(json.dumps(summary, indent=2))
    return 1 if summary["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
