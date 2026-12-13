#!/usr/bin/env python3
"""Harmonize multiple 16S taxonomy tables without hiding disagreements."""

from __future__ import annotations

import argparse
import csv
import json
import re
from collections import Counter, defaultdict
from pathlib import Path


def ranks(value: str) -> list[str]:
    return [part.strip() for part in value.split(";") if part.strip()]


# The databases name the same higher taxa differently: SILVA 138 keeps older phylum names
# (Firmicutes, Proteobacteria), GTDB uses the 2021 names (Bacillota, Pseudomonadota) and splits
# some phyla with letter suffixes (Bacillota_A), and Greengenes2 adds numeric tags
# (Bacillota_A_368345). Agreement is judged on a normalised key so these count as one taxon;
# the label written out is the original one from the highest-priority agreeing database.
SYNONYMS = {
    "bacillota": "firmicutes",
    "pseudomonadota": "proteobacteria",
    "actinomycetota": "actinobacteriota", "actinobacteria": "actinobacteriota",
    "bacteroidetes": "bacteroidota",
    "verrucomicrobia": "verrucomicrobiota",
    "fusobacteria": "fusobacteriota",
    "spirochaetes": "spirochaetota",
    "synergistetes": "synergistota",
    "cyanobacteriota": "cyanobacteria",
    "campylobacterota": "campilobacterota",
    "mycoplasmatota": "tenericutes",
    "lentisphaerae": "lentisphaerota",
    "planctomycetes": "planctomycetota",
    "chloroflexota": "chloroflexi",
    "elusimicrobia": "elusimicrobiota",
    "methanobacteriota": "euryarchaeota",
    "thermodesulfobacteriota": "desulfobacterota",
}
# Class names that differ between databases for the same group.
CLASS_SYNONYMS = {"actinomycetia": "actinobacteria"}
GG2_TAG = re.compile(r"_\d{4,}$")
GTDB_SPLIT = re.compile(r"_[A-Z]{1,2}$")
SENSU_STRICTO = re.compile(r"[ _]sensu[ _]stricto([ _]\d+)?$", re.IGNORECASE)
# Ranks above genus where GTDB/Greengenes2 split suffixes are compared with the unsplit name:
# SILVA's Pseudomonadales and Greengenes2's Pseudomonadales_A_660879 hold the same strains
# (benchmarks/README.md, mock communities). Genus suffixes still mark distinct genera.
SPLIT_RANKS = {"d", "k", "p", "c", "o", "f"}
# A single database may extend the lineage where the others have stopped (low confidence), but
# not to species: V4 rarely resolves species, so a species call needs two databases.
SINGLE_DATABASE_MAX_RANK = "g"


def rank_key(label: str) -> str:
    """Comparison key for one rank label such as 'p__Bacillota_A_368345'."""
    prefix, sep, name = label.partition("__")
    if not sep:
        prefix, name = "", label
    name = GG2_TAG.sub("", name.strip())
    if prefix in SPLIT_RANKS:
        name = GTDB_SPLIT.sub("", name)
    if prefix == "g":
        name = SENSU_STRICTO.sub("", name)  # SILVA: Clostridium_sensu_stricto_1 is Clostridium
    low = name.lower()
    if prefix == "p":
        low = SYNONYMS.get(low, low)
    elif prefix == "c":
        low = CLASS_SYNONYMS.get(low, low)
    return f"{prefix}__{low}"


RANK_ORDER = ["d", "k", "p", "c", "o", "f", "g", "s"]


def informative(label: str) -> bool:
    _, sep, name = label.partition("__")
    name = (name if sep else label).strip().lower()
    return bool(name) and name not in {"unassigned", "unclassified", "uncultured", "unknown"}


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


# Deterministic tie-break order when databases disagree and no primary is chosen.
PRIORITY = ["silva", "gtdb_ssu", "greengenes2", "ncbi_refseq_16s"]


def ordered(names, primary: str = "consensus") -> list[str]:
    preferred = ([primary] if primary not in {"", "consensus"} else []) + PRIORITY
    rank = {name: index for index, name in enumerate(dict.fromkeys(preferred))}
    return sorted(names, key=lambda name: (rank.get(name, len(rank)), name))


def consensus(assignments: dict[str, tuple[str, float]], min_confidence: float,
              primary: str = "consensus") -> tuple[str, int, str]:
    accepted = {db: ranks(assignments[db][0]) for db in ordered(assignments, primary)
                if assignments[db][1] >= min_confidence and assignments[db][0]}
    if not accepted:
        return "Unassigned", 0, "no_supported_assignment"
    if len(accepted) == 1:
        lineage = next(iter(accepted.values()))
        return "; ".join(lineage), 1, "single_database"
    prefixes = []
    keys: list[str] = []
    outvoted = single = False
    max_depth = max(map(len, accepted.values()))
    for depth in range(max_depth):
        # Only databases that agreed on every rank above stay in the running. A database with no
        # informative label at this rank (it stopped, below its confidence) abstains: it neither
        # supports nor blocks the others.
        values = [(rank_key(lineage[depth]), lineage[depth]) for lineage in accepted.values()
                  if len(lineage) > depth and [rank_key(x) for x in lineage[:depth]] == keys
                  and informative(lineage[depth])]
        if not values:
            break
        counts = Counter(k for k, _ in values)
        key, count = counts.most_common(1)[0]
        if len(counts) > 1:
            if count < 2:
                break  # databases disagree and no two agree: stop at the rank above
            outvoted = True
        elif count == 1:
            if key.partition("__")[0] not in RANK_ORDER[:RANK_ORDER.index(SINGLE_DATABASE_MAX_RANK) + 1]:
                break
            single = True
        keys.append(key)
        prefixes.append(next(label for k, label in values if k == key))  # priority order
    if prefixes:
        depth = len(prefixes)
        agreement = sum(len(v) >= depth and [rank_key(x) for x in v[:depth]] == keys for v in accepted.values())
        if agreement == len(accepted):
            status = "agreement"
        elif outvoted:
            status = "partial_agreement"
        elif single:
            status = "uncontested"  # deepest ranks from one database; the others stopped higher up
        else:
            status = "partial_agreement"
        return "; ".join(prefixes), agreement, status
    primary = next(iter(accepted.values()))
    return "; ".join(primary[:-1] or primary), 1, "database_conflict"


def primary_lineage(assignments: dict[str, tuple[str, float]], primary: str, min_confidence: float) -> str:
    label, score = assignments.get(primary, ("", 0.0))
    return "; ".join(ranks(label)) if label and score >= min_confidence and ranks(label) else "Unassigned"


def run(inputs: list[str], output_dir: Path, min_confidence: float, primary: str = "consensus") -> None:
    loaded = {}
    for item in inputs:
        if "=" not in item:
            raise ValueError("--input values must use database=path")
        name, raw_path = item.split("=", 1)
        loaded[name] = load_table(Path(raw_path))
    if primary not in {"", "consensus"} and primary not in loaded:
        raise ValueError(f"--primary {primary} was not among the classified databases: {', '.join(loaded)}")
    # Fixed column order regardless of the order Nextflow delivers the tables in.
    tables = {name: loaded[name] for name in ordered(loaded, primary)}
    features = sorted(set().union(*(table.keys() for table in tables.values())))
    output_dir.mkdir(parents=True, exist_ok=True)
    source = primary if primary not in {"", "consensus"} else "consensus"
    columns = ["feature_id", "consensus_taxonomy", "agreement_count", "status", "taxonomy_source"]
    for name in tables:
        columns += [f"{name}_taxonomy", f"{name}_confidence"]
    conflicts = []
    with (output_dir / "consensus_taxonomy.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader()
        for feature in features:
            assignments = {name: table[feature] for name, table in tables.items() if feature in table}
            tax, agreement, status = consensus(assignments, min_confidence, primary)
            if source != "consensus":
                tax = primary_lineage(assignments, primary, min_confidence)
            row = {"feature_id": feature, "consensus_taxonomy": tax,
                   "agreement_count": agreement, "status": status, "taxonomy_source": source}
            for name, (label, score) in assignments.items():
                row[f"{name}_taxonomy"] = label; row[f"{name}_confidence"] = score
            writer.writerow(row)
            if "conflict" in status:
                conflicts.append(row)
    with (output_dir / "taxonomy_conflicts.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t")
        writer.writeheader(); writer.writerows(conflicts)
    (output_dir / "taxonomy_consensus_summary.json").write_text(
        json.dumps({
            "features": len(features), "conflicts": len(conflicts), "databases": list(tables),
            "taxonomy_source": source,
            "method": ("lineage from the selected main database; other databases shown for comparison"
                       if source != "consensus" else
                       "deepest lineage no database contradicts: a rank is kept when two or more "
                       "databases agree on it, or when one database names it (down to genus) and "
                       "the others stopped at a higher rank; species needs two databases; "
                       "single database used as is"),
        }, indent=2),
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", action="append", required=True, help="database=taxonomy.tsv")
    parser.add_argument("--min-confidence", type=float, default=0.7)
    parser.add_argument("--primary", default="consensus",
                        help="database whose lineage is used (silva, gtdb_ssu, greengenes2, ncbi_refseq_16s) "
                             "or 'consensus' for cross-database agreement")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    run(args.input, Path(args.output_dir), args.min_confidence, args.primary)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
