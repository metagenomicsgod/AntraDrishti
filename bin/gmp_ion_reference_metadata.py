#!/usr/bin/env python3
"""Build scaffold-level AntraDrishti metadata for a Target Species reference FASTA."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

from gmp_ion_reference import _key, read_catalogue


HEADER_ALIASES = {
    "chlamydophila pneumoniae": "Chlamydia pneumoniae",
    "ruminococcus obeum": "Blautia obeum",
    "[ruminococcus] gnavus": "Ruminococcus gnavus",
    "propionibacterium acnes": "Propionibacterium acnes",
}


def _bool(value: bool) -> str:
    return "true" if value else "false"


def _sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _header_species(description: str) -> str:
    text = description.strip()
    match = re.search(r"(?:^|\s)(\[[^\]]+\]|[A-Z][A-Za-z.-]+)\s+([a-z][a-z.-]+)(?:\s|$)", text)
    if not match:
        return "Unclassified reference"
    return f"{match.group(1)} {match.group(2)}"


def fasta_records(path: Path):
    identifier = None
    description = ""
    length = 0
    with path.open(encoding="utf-8-sig", errors="replace") as handle:
        for raw in handle:
            if raw.startswith(">"):
                if identifier is not None:
                    yield identifier, description, length
                description = raw[1:].strip()
                identifier = description.split()[0] if description else ""
                if not identifier:
                    raise ValueError("reference FASTA contains an empty identifier")
                length = 0
            else:
                length += len(raw.strip())
    if identifier is not None:
        yield identifier, description, length


def build(reference: Path, catalogue: Path, output: Path, summary_path: Path) -> dict:
    catalogue_rows, aliases = read_catalogue(catalogue)
    panel_order = {row["vendor_species_name"]: row for row in catalogue_rows}
    records = []
    represented = set()
    seen = set()
    total_bp = 0
    target_records = 0
    decoy_records = 0

    for reference_id, description, length in fasta_records(reference):
        if reference_id in seen:
            raise ValueError(f"duplicate FASTA identifier: {reference_id}")
        seen.add(reference_id)
        raw_species = _header_species(description)
        canonical_hint = HEADER_ALIASES.get(_key(raw_species), raw_species)
        vendor = aliases.get(_key(canonical_hint))
        reportable = vendor is not None
        species = vendor or raw_species
        catalogue_row = panel_order.get(species, {})
        accession = reference_id.split(":", 1)[0]
        records.append({
            "reference_id": reference_id,
            "species_name": species,
            "taxid": "",
            "amplicon_count": "1",
            "ambiguity_group": catalogue_row.get("ambiguity_group", ""),
            "reportable": _bool(reportable),
            "reference_role": "target" if reportable else "competitive_decoy",
            "assembly_accession": accession,
            "header_species": raw_species,
            "reference_length": str(length),
        })
        total_bp += length
        if reportable:
            represented.add(species)
            target_records += 1
        else:
            decoy_records += 1

    if not records:
        raise ValueError("reference FASTA contains no records")
    missing = [row["vendor_species_name"] for row in catalogue_rows
               if row["vendor_species_name"] not in represented]
    output.parent.mkdir(parents=True, exist_ok=True)
    fields = ["reference_id", "species_name", "taxid", "amplicon_count",
              "ambiguity_group", "reportable", "reference_role",
              "assembly_accession", "header_species", "reference_length"]
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    summary = {
        "status": "PASS" if not missing else "WARN",
        "reference_type": "whole_genome_competitive",
        "fasta_records": len(records),
        "total_reference_bp": total_bp,
        "target_records": target_records,
        "competitive_decoy_records": decoy_records,
        "catalogue_labels": len(catalogue_rows),
        "represented_panel_labels": len(represented),
        "missing_panel_labels": missing,
        "reference_sha256": _sha256(reference),
        "normalization_note": "amplicon_count is set to 1 because assay target-copy counts were not supplied",
    }
    summary_path.parent.mkdir(parents=True, exist_ok=True)
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--catalogue", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary", required=True)
    args = parser.parse_args()
    summary = build(Path(args.reference), Path(args.catalogue), Path(args.output), Path(args.summary))
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
