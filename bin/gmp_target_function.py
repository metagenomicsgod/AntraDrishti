#!/usr/bin/env python3
"""Infer detection-weighted functional potential for a Target Species panel.

This module deliberately does not call the result measured function.  It combines
sample-level target-species abundance with a versioned, species-to-function
reference table.  The resulting values are reference-derived genomic/metabolic
potential scores and must not be interpreted as gene, pathway, flux, or
metabolite abundance.
"""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path


REQUIRED_DATABASE_COLUMNS = {"species", "feature_type", "feature_id"}
TYPE_NAMES = {
    "KO": "KEGG Ortholog potential",
    "EC": "Enzyme Commission potential",
    "METACYC": "MetaCyc pathway potential",
    "AGORA_REACTION": "AGORA2 reaction potential",
    "METABOLITE": "Metabolite production/consumption potential",
    "TRAIT": "Curated organism trait potential",
}


def canonical_species(value: str) -> str:
    value = re.sub(r"\([^)]*\)", " ", value or "")
    value = re.sub(r"^(?:s__|species[:=_ -]*)", "", value.strip(), flags=re.I)
    value = re.sub(r"\s+", " ", value).strip().lower()
    return value


def read_matrix(path: Path) -> tuple[list[str], dict[str, dict[str, float]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not reader.fieldnames or reader.fieldnames[0] != "feature_id":
            raise ValueError(f"{path}: first column must be feature_id")
        samples = list(reader.fieldnames[1:])
        rows: dict[str, dict[str, float]] = {}
        for source in reader:
            species = str(source.get("feature_id", "")).strip()
            if not species:
                continue
            rows[species] = {sample: float(source.get(sample, 0) or 0) for sample in samples}
    if not samples:
        raise ValueError(f"{path}: no sample columns found")
    return samples, rows


def read_database(path: Path) -> tuple[list[dict], dict]:
    delimiter = "," if path.suffix.lower() == ".csv" else "\t"
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        missing = REQUIRED_DATABASE_COLUMNS - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing required columns: {', '.join(sorted(missing))}")
        records = []
        for line, source in enumerate(reader, start=2):
            species = str(source.get("species", "")).strip()
            feature_type = str(source.get("feature_type", "")).strip().upper()
            feature_id = str(source.get("feature_id", "")).strip()
            if not species or not feature_type or not feature_id:
                continue
            try:
                weight = float(source.get("weight", 1) or 1)
            except ValueError as exc:
                raise ValueError(f"{path}:{line}: weight must be numeric") from exc
            if weight < 0:
                raise ValueError(f"{path}:{line}: weight cannot be negative")
            records.append({
                "species": species,
                "canonical_species": canonical_species(species),
                "feature_type": feature_type,
                "feature_id": feature_id,
                "feature_name": str(source.get("feature_name", "")).strip(),
                "weight": weight,
                "direction": str(source.get("direction", "potential")).strip() or "potential",
                "source": str(source.get("source", "")).strip(),
                "source_version": str(source.get("source_version", "")).strip(),
                "evidence_level": str(source.get("evidence_level", "reference-derived")).strip(),
                "reference_id": str(source.get("reference_id", "")).strip(),
            })
    provenance = {
        "database_file": str(path.resolve()),
        "records": len(records),
        "sources": sorted({row["source"] for row in records if row["source"]}),
        "source_versions": sorted({row["source_version"] for row in records if row["source_version"]}),
        "evidence_levels": sorted({row["evidence_level"] for row in records if row["evidence_level"]}),
    }
    return records, provenance


def write_matrix(path: Path, samples: list[str], records: dict[tuple[str, str], dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["feature_id", *samples, "description"])
        for (feature_id, direction), data in sorted(records.items()):
            output_id = feature_id if direction.lower() == "potential" else f"{feature_id}|{direction}"
            description = data["name"] or feature_id
            if direction.lower() != "potential":
                description = f"{description} ({direction} potential)"
            writer.writerow([output_id, *[f"{data['values'][sample]:.10g}" for sample in samples], description])


def run(abundance_path: Path, raw_path: Path, database_path: Path, output_dir: Path) -> dict:
    samples, abundance = read_matrix(abundance_path)
    raw_samples, raw = read_matrix(raw_path)
    if raw_samples != samples:
        raise ValueError("normalized and raw target matrices have different sample columns")
    database, provenance = read_database(database_path)
    db_by_species: dict[str, list[dict]] = defaultdict(list)
    for record in database:
        db_by_species[record["canonical_species"]].append(record)

    output_dir.mkdir(parents=True, exist_ok=True)
    matrices: dict[str, dict[tuple[str, str], dict]] = defaultdict(dict)
    contributions = []
    coverage_rows = []
    matched_species = set()
    supported_species = {species for species, values in raw.items() if any(value > 0 for value in values.values())}

    for species, values in abundance.items():
        matches = db_by_species.get(canonical_species(species), [])
        raw_values = raw.get(species, {})
        if matches:
            matched_species.add(species)
        coverage_rows.append({
            "species": species,
            "has_read_support": any(value > 0 for value in raw_values.values()),
            "database_match": bool(matches),
            "function_records": len(matches),
        })
        for record in matches:
            key = (record["feature_id"], record["direction"])
            bucket = matrices[record["feature_type"]].setdefault(key, {
                "name": record["feature_name"], "values": {sample: 0.0 for sample in samples}
            })
            for sample in samples:
                contribution = values.get(sample, 0.0) * record["weight"]
                bucket["values"][sample] += contribution
                if contribution > 0:
                    contributions.append({
                        "sample_id": sample, "species": species,
                        "feature_type": record["feature_type"], "feature_id": record["feature_id"],
                        "feature_name": record["feature_name"], "direction": record["direction"],
                        "species_abundance": values.get(sample, 0.0), "reference_weight": record["weight"],
                        "potential_score": contribution, "source": record["source"],
                        "source_version": record["source_version"], "evidence_level": record["evidence_level"],
                    })

    tables = {}
    for feature_type, records in sorted(matrices.items()):
        filename = f"{feature_type.lower()}_potential.tsv"
        write_matrix(output_dir / filename, samples, records)
        tables[f"target_{feature_type.lower()}"] = {
            "file": filename, "samples": len(samples), "features": len(records),
            "label": TYPE_NAMES.get(feature_type, f"{feature_type} potential"),
        }

    contribution_path = output_dir / "target_functional_contributions.tsv"
    contribution_fields = [
        "sample_id", "species", "feature_type", "feature_id", "feature_name", "direction",
        "species_abundance", "reference_weight", "potential_score", "source", "source_version", "evidence_level",
    ]
    with contribution_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=contribution_fields, delimiter="\t")
        writer.writeheader(); writer.writerows(contributions)

    coverage_path = output_dir / "target_functional_species_coverage.tsv"
    with coverage_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["species", "has_read_support", "database_match", "function_records"], delimiter="\t")
        writer.writeheader(); writer.writerows(coverage_rows)

    supported_with_match = supported_species & matched_species
    summary = {
        "method": "Target Species reference-functional potential",
        "version": "1.0",
        "evidence": "reference_inferred",
        "source_branch": "ion_target_species_t_pool",
        "status": "PASS" if tables and supported_with_match else "NOT_AVAILABLE",
        "interpretation": (
            "Detection-weighted functional potential inferred by combining Target Species abundance with "
            "versioned reference-genome or genome-scale metabolic-model annotations. These scores are not "
            "direct measurements of genes, pathways, fluxes, or metabolites."
        ),
        "tables": tables,
        "samples": len(samples),
        "panel_species": len(abundance),
        "species_with_read_support": len(supported_species),
        "species_with_database_match": len(matched_species),
        "supported_species_with_database_match": len(supported_with_match),
        "database_coverage_percent": round(100 * len(supported_with_match) / max(len(supported_species), 1), 2),
        "database": provenance,
        "warnings": [
            "Target Species scores are reference-derived potential, not sample-measured function.",
            "Metabolite entries indicate model- or reference-associated production/consumption potential, not metabolite concentration.",
        ],
    }
    if not database:
        summary["warnings"].append("The functional reference database contained no usable records.")
    elif not supported_with_match:
        summary["warnings"].append("No read-supported target species matched the functional reference database.")
    (output_dir / "target_functional_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--abundance", type=Path, required=True)
    parser.add_argument("--raw-counts", type=Path, required=True)
    parser.add_argument("--database", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run(args.abundance, args.raw_counts, args.database, args.output_dir), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
