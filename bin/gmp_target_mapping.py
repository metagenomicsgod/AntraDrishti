#!/usr/bin/env python3
"""Aggregate competitive reference mapping into a complete panel-species table."""

from __future__ import annotations

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path

from gmp_ion_reference import _as_bool, _key, read_catalogue


def run(idxstats: Path, metadata: Path, library_id: str, sample_id: str,
        output: Path, min_reads: int, min_fraction: float,
        catalogue: Path | None = None, summary: Path | None = None) -> None:
    counts: dict[str, int] = {}
    with idxstats.open(encoding="utf-8") as handle:
        for line in handle:
            reference_id, _length, mapped, _unmapped = line.rstrip("\n").split("\t")[:4]
            if reference_id != "*":
                counts[reference_id] = int(mapped)

    with metadata.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"reference_id", "species_name"}
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("target reference metadata requires reference_id and species_name columns")
        records = list(reader)

    catalogue_rows = []
    aliases = {}
    if catalogue is not None:
        catalogue_rows, aliases = read_catalogue(catalogue)

    species_counts: dict[str, int] = defaultdict(int)
    species_amplicons: dict[str, float] = {}
    species_taxid: dict[str, str] = {}
    species_group: dict[str, str] = {}
    decoy_mapped = 0
    target_mapped = 0
    represented: set[str] = set()
    unknown_reportable = set()

    for row in records:
        reference_id = row["reference_id"].strip()
        species = row["species_name"].strip()
        reportable = _as_bool(row.get("reportable"), default=True)
        vendor = aliases.get(_key(species), species if not aliases else None)
        mapped = counts.get(reference_id, 0)
        if not reportable:
            decoy_mapped += mapped
            continue
        if not vendor:
            unknown_reportable.add(species)
            continue
        represented.add(vendor)
        target_mapped += mapped
        species_counts[vendor] += mapped
        try:
            amplicons = max(float(row.get("amplicon_count") or 1), 1.0)
        except ValueError as error:
            raise ValueError(f"invalid amplicon_count for {reference_id}") from error
        previous = species_amplicons.setdefault(vendor, amplicons)
        if previous != amplicons:
            raise ValueError(f"inconsistent amplicon_count values for {vendor}")
        species_taxid.setdefault(vendor, row.get("taxid", ""))
        species_group.setdefault(vendor, row.get("ambiguity_group", ""))

    if unknown_reportable:
        raise ValueError("target metadata contains species outside the verified panel catalogue: "
                         + ", ".join(sorted(unknown_reportable)))

    if catalogue_rows:
        species_order = [row["vendor_species_name"] for row in catalogue_rows]
        for row in catalogue_rows:
            species_group.setdefault(row["vendor_species_name"], row.get("ambiguity_group", ""))
    else:
        species_order = sorted(represented)

    competitive_mapped = target_mapped + decoy_mapped
    normalized = {species: species_counts[species] / species_amplicons.get(species, 1.0)
                  for species in species_order}
    total_normalized = sum(normalized.values())

    fields = ["sample_id", "library_id", "reference_id", "species_name", "taxid",
              "mapped_reads", "mapped_fraction", "amplicon_count", "normalized_abundance",
              "detected", "ambiguity_group", "warning"]
    output.parent.mkdir(parents=True, exist_ok=True)
    detected_count = 0
    with output.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader()
        for species in species_order:
            mapped = species_counts[species]
            fraction = mapped / competitive_mapped if competitive_mapped else 0.0
            abundance = normalized[species] / total_normalized if total_normalized else 0.0
            available = species in represented
            detected = available and mapped >= min_reads and fraction >= min_fraction
            detected_count += int(detected)
            warning = ""
            lower = species.lower()
            if not available:
                warning = "Target unavailable: organism is absent from the installed partial reference"
            elif "shigella" in lower or "escherichia coli" in lower:
                warning = "E. coli/Shigella targets may be difficult to distinguish"
            elif "streptococcus infantarius" in lower or "streptococcus equinus" in lower:
                warning = "S. infantarius/S. equinus targets may cross-react"
            writer.writerow({
                "sample_id": sample_id,
                "library_id": library_id,
                "reference_id": f"species:{_key(species).replace(' ', '_')}",
                "species_name": species,
                "taxid": species_taxid.get(species, ""),
                "mapped_reads": mapped,
                "mapped_fraction": f"{fraction:.8f}",
                "amplicon_count": f"{species_amplicons.get(species, 1.0):g}",
                "normalized_abundance": f"{abundance:.8f}",
                "detected": str(detected).lower(),
                "ambiguity_group": species_group.get(species, ""),
                "warning": warning,
            })

    if summary is not None:
        missing = [species for species in species_order if species not in represented]
        payload = {
            "status": "PASS" if not missing else "WARN",
            "sample_id": sample_id,
            "library_id": library_id,
            "reference_type": "whole_genome_competitive",
            "catalogue_labels": len(species_order),
            "represented_panel_labels": len(represented),
            "missing_panel_labels": missing,
            "detected_panel_labels": detected_count,
            "panel_mapped_reads": target_mapped,
            "competitive_decoy_mapped_reads": decoy_mapped,
            "total_competitive_mapped_reads": competitive_mapped,
            "panel_mapping_specificity": target_mapped / competitive_mapped if competitive_mapped else 0.0,
            "normalization_note": "Species abundance is normalized within reportable panel mappings; detection fraction uses all competitive mappings",
        }
        summary.parent.mkdir(parents=True, exist_ok=True)
        summary.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--idxstats", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--library-id", required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--summary")
    parser.add_argument("--min-reads", type=int, default=10)
    parser.add_argument("--min-fraction", type=float, default=0.0001)
    parser.add_argument("--catalogue")
    args = parser.parse_args()
    run(Path(args.idxstats), Path(args.metadata), args.library_id, args.sample_id,
        Path(args.output), args.min_reads, args.min_fraction,
        Path(args.catalogue) if args.catalogue else None,
        Path(args.summary) if args.summary else None)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
