#!/usr/bin/env python3
"""Harmonize multiple 16S taxonomy tables without hiding disagreements."""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path


def ranks(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


def load_table(path: Path) -> dict[str, tuple[str, float]]:
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = {f.lower(): f for f in (reader.fieldnames or [])}
        fid = fields.get("feature id") or fields.get("feature-id") or fields.get("feature_id")
        tax = fields.get("taxon") or fields.get("taxonomy")
        conf = fields.get("confidence")
        if not fid or not tax:
            raise ValueError(f"{path}: expected feature ID and Taxon/taxonomy columns")
        result = {}
        for row in reader:
            try:
                score = float(row[conf]) if conf and row.get(conf) not in {"", None} else 1.0
            except ValueError:
                score = 0.0
            result[row[fid]] = (row[tax], score)
        return result


def consensus(assignments: dict[str, tuple[str, float]], min_confidence: float) -> tuple[str, int, str]:
    accepted = {db: ranks(tax) for db, (tax, score) in assignments.items() if score >= min_confidence and tax}
    if not accepted:
        return "Unassigned", 0, "no_supported_assignment"
    if len(accepted) == 1:
        lineage = next(iter(accepted.values()))
        return "; ".join(lineage), 1, "single_database"
    prefixes = []
    max_depth = max(map(len, accepted.values()))
    for depth in range(max_depth):
        values = [lineage[depth] for lineage in accepted.values() if len(lineage) > depth]
        if len(values) < 2:
            break
        label, count = Counter(values).most_common(1)[0]
        if count < 2:
            break
        prefixes.append(label)
    if prefixes:
        deepest = prefixes[-1]
        agreement = sum(len(lineage) >= len(prefixes) and lineage[len(prefixes)-1] == deepest for lineage in accepted.values())
        status = "agreement" if len({tuple(v[:len(prefixes)]) for v in accepted.values() if len(v) >= len(prefixes)}) == 1 else "partial_agreement"
        return "; ".join(prefixes), agreement, status
    primary = next(iter(accepted.values()))
    return "; ".join(primary[:-1] or primary), 1, "database_conflict"


def run(inputs: list[str], output_dir: Path, min_confidence: float) -> None:
    tables = {}
    for item in inputs:
        if "=" not in item:
            raise ValueError("--input values must use database=path")
        name, raw_path = item.split("=", 1)
        tables[name] = load_table(Path(raw_path))
    features = sorted(set().union(*(table.keys() for table in tables.values())))
    output_dir.mkdir(parents=True, exist_ok=True)
    columns = ["feature_id", "consensus_taxonomy", "agreement_count", "status"]
    for name in tables:
        columns += [f"{name}_taxonomy", f"{name}_confidence"]
    conflicts = []
    with (output_dir / "consensus_taxonomy.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for feature in features:
            assignments = {name: table[feature] for name, table in tables.items() if feature in table}
            tax, agreement, status = consensus(assignments, min_confidence)
            row = {"feature_id": feature, "consensus_taxonomy": tax,
                   "agreement_count": agreement, "status": status}
            for name, (label, score) in assignments.items():
                row[f"{name}_taxonomy"] = label; row[f"{name}_confidence"] = score
            writer.writerow(row)
            if "conflict" in status:
                conflicts.append(row)
    with (output_dir / "taxonomy_conflicts.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader(); writer.writerows(conflicts)
    (output_dir / "taxonomy_consensus_summary.json").write_text(
        json.dumps({"features": len(features), "conflicts": len(conflicts), "databases": list(tables)}, indent=2),
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True, help="database=taxonomy.tsv")
    parser.add_argument("--min-confidence", type=float, default=0.7)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    run(args.input, Path(args.output_dir), args.min_confidence)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
