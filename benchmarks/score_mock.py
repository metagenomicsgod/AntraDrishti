#!/usr/bin/env python3
"""Score a 16S result against a mock community of known composition.

Inputs are a feature table (biom-exported TSV), a taxonomy table (one taxonomy column chosen
by name), optionally the representative sequences (FASTA or a QIIME 2 .qza), and the
mockrobiota expected taxonomy (and expected sequences). Output is one JSON with taxon-level
precision/recall/F1 at genus and species rank, Bray-Curtis dissimilarity to the expected
composition, and sequence-level recovery. See benchmarks/README.md for the scoring rules.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import re
import sys
import zipfile
from pathlib import Path

RANKS = {"genus": ("g__", "D_5__", 5), "species": ("s__", "D_6__", 6)}
UNASSIGNED = "unassigned"


# ---------------------------------------------------------------- names

def load_synonyms(path: Path | None) -> dict[str, str]:
    groups: dict[str, str] = {}
    if not path:
        return groups
    with path.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            for member in row["members"].split("|"):
                groups[normalise(member)] = normalise(row["group"])
    return groups


def normalise(name: str) -> str:
    """Lower-case genus or species name with database decorations removed."""
    text = name.strip().strip("[]'\"").lower()
    words = []
    for word in text.split():
        word = re.sub(r"_\d+$", "", word)            # Greengenes2: Bacillota_A_368345
        word = re.sub(r"_[a-z]{1,2}\d*$", "", word)  # GTDB: Clostridium_P
        words.append(word)
    text = " ".join(words).replace("_", " ")         # SILVA 138: Clostridium_sensu_stricto_1
    text = re.sub(r"\s+sensu stricto(\s+\d+)?", "", text)
    return re.sub(r"\s+\d+$", "", text).strip()


def rank_name(taxon: str, rank: str, synonyms: dict[str, str]) -> str:
    """Genus or species name from a taxonomy string; UNASSIGNED when the rank is missing."""
    prefix, silva_prefix, index = RANKS[rank]
    parts = [p.strip() for p in re.split(r";", taxon or "") if p.strip()]
    value = ""
    prefixed = False
    for part in parts:
        for pre in (prefix, silva_prefix):
            if part.startswith(pre):
                value, prefixed = part[len(pre):], True
    if not prefixed and len(parts) > index and "__" not in parts[index]:
        value = parts[index]
    value = normalise(value)
    placeholder = value.split()[-1] if value else ""
    if not value or value.startswith(("ambiguous", "uncultured", "unidentified", "metagenome", "unknown")) \
            or placeholder in {"sp.", "sp", "bacterium", "uncultured"}:
        return UNASSIGNED
    if rank == "genus":
        return synonyms.get(value, value)
    words = value.split()
    if len(words) < 2:
        return UNASSIGNED
    genus = synonyms.get(words[0], words[0])
    return f"{genus} {words[1]}"


# ---------------------------------------------------------------- inputs

def read_table(path: Path, sample: str) -> dict[str, float]:
    with path.open(encoding="utf-8") as handle:
        lines = [line.rstrip("\n") for line in handle if line.strip()]
    header_index = next(i for i, line in enumerate(lines) if line.startswith("#OTU ID") or not line.startswith("#"))
    header = lines[header_index].lstrip("#").split("\t")
    if sample not in header:
        raise SystemExit(f"sample {sample!r} not in feature table columns {header[1:]}")
    column = header.index(sample)
    counts = {}
    for line in lines[header_index + 1:]:
        fields = line.split("\t")
        value = float(fields[column])
        if value > 0:
            counts[fields[0]] = value
    return counts


def read_taxonomy(path: Path, column: str) -> dict[str, str]:
    with path.open(encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        id_column = next(c for c in reader.fieldnames if c.lower() in {"feature_id", "feature id", "#otu id", "featureid"})
        if column not in reader.fieldnames:
            raise SystemExit(f"taxonomy column {column!r} not in {reader.fieldnames}")
        return {row[id_column]: row[column] or "" for row in reader if not row[id_column].startswith("#")}


def read_fasta(path: Path) -> dict[str, str]:
    if path.suffix == ".qza":
        with zipfile.ZipFile(path) as archive:
            name = next(n for n in archive.namelist() if n.endswith("/data/dna-sequences.fasta"))
            text = archive.read(name).decode("utf-8")
    else:
        text = path.read_text(encoding="utf-8")
    records, current, chunks = {}, None, []
    for line in io.StringIO(text):
        line = line.strip()
        if line.startswith(">"):
            if current is not None:
                records[current] = "".join(chunks).upper()
            current, chunks = line[1:].split()[0], []
        elif line:
            chunks.append(line)
    if current is not None:
        records[current] = "".join(chunks).upper()
    return records


def read_expected(path: Path, sample: str | None) -> dict[str, float]:
    with path.open(encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        column = header.index(sample) if sample else 1
        expected: dict[str, float] = {}
        for row in reader:
            if row and float(row[column]) > 0:
                expected[row[0]] = expected.get(row[0], 0.0) + float(row[column])
    total = sum(expected.values())
    return {taxon: value / total for taxon, value in expected.items()}


# ---------------------------------------------------------------- scores

def aggregate(abundance: dict[str, float], taxonomy: dict[str, str], rank: str, synonyms: dict[str, str]) -> dict[str, float]:
    total = sum(abundance.values())
    grouped: dict[str, float] = {}
    for feature, value in abundance.items():
        name = rank_name(taxonomy.get(feature, ""), rank, synonyms)
        grouped[name] = grouped.get(name, 0.0) + value / total
    return grouped


def bray_curtis(a: dict[str, float], b: dict[str, float]) -> float:
    keys = set(a) | set(b)
    shared = sum(min(a.get(k, 0.0), b.get(k, 0.0)) for k in keys)
    total = sum(a.values()) + sum(b.values())
    return 1 - 2 * shared / total if total else 0.0


def detection(observed: dict[str, float], expected: dict[str, float], threshold: float) -> dict:
    seen = {k for k, v in observed.items() if v > threshold and k != UNASSIGNED}
    truth = {k for k in expected if k != UNASSIGNED}
    tp, fp, fn = seen & truth, seen - truth, truth - seen
    precision = len(tp) / len(seen) if seen else 0.0
    recall = len(tp) / len(truth) if truth else 0.0
    f1 = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    return {"threshold": threshold, "tp": len(tp), "fp": len(fp), "fn": len(fn),
            "precision": round(precision, 4), "recall": round(recall, 4), "f1": round(f1, 4),
            "false_positives": sorted(fp), "missed": sorted(fn)}


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTN", "TGCAN"))[::-1]


def best_mismatch(query: str, references: list[str], limit: int = 1) -> int | None:
    """Smallest mismatch count (<= limit) of query placed ungapped inside any reference."""
    best = None
    half = len(query) // 2
    for ref in references:
        for target in (ref, revcomp(ref)):
            if query in target:
                return 0
            if limit < 1:
                continue
            for seed, offset in ((query[:half], 0), (query[half:], half)):
                start = target.find(seed)
                while start != -1:
                    begin = start - offset
                    if begin >= 0 and begin + len(query) <= len(target):
                        window = target[begin:begin + len(query)]
                        mismatches = sum(1 for x, y in zip(query, window) if x != y)
                        if mismatches <= limit and (best is None or mismatches < best):
                            best = mismatches
                    start = target.find(seed, start + 1)
    return best


def sequence_scores(abundance: dict[str, float], sequences: dict[str, str], expected: dict[str, str]) -> dict:
    references = list(expected.values())
    total = sum(abundance.values())
    exact_reads = near_reads = 0.0
    spurious = 0
    recovered = set()
    for feature, value in abundance.items():
        seq = sequences.get(feature)
        if not seq:
            continue
        hit = best_mismatch(seq, references)
        if hit == 0:
            exact_reads += value
            for name, ref in expected.items():
                if seq in ref or seq in revcomp(ref):
                    recovered.add(name)
        elif hit == 1:
            near_reads += value
        else:
            spurious += 1
    return {
        "expected_sequences": len(expected),
        "expected_recovered_exactly": len(recovered),
        "reads_in_exact_asvs": round(exact_reads / total, 4) if total else 0.0,
        "reads_in_one_mismatch_asvs": round(near_reads / total, 4) if total else 0.0,
        "asvs": len(abundance),
        "spurious_asvs": spurious,
    }


def score(args: argparse.Namespace) -> dict:
    synonyms = load_synonyms(Path(args.synonyms) if args.synonyms else None)
    abundance = read_table(Path(args.table), args.sample)
    taxonomy = read_taxonomy(Path(args.taxonomy), args.taxonomy_column)
    expected_raw = read_expected(Path(args.expected_taxonomy), args.expected_sample)
    result = {"pipeline": args.label, "sample": args.sample, "taxonomy_column": args.taxonomy_column,
              "reads": int(sum(abundance.values())), "ranks": {}}
    for rank in ("genus", "species"):
        observed = aggregate(abundance, taxonomy, rank, synonyms)
        expected: dict[str, float] = {}
        for taxon, value in expected_raw.items():
            name = rank_name(taxon, rank, synonyms)
            expected[name] = expected.get(name, 0.0) + value
        result["ranks"][rank] = {
            "unassigned_fraction": round(observed.get(UNASSIGNED, 0.0), 4),
            "bray_curtis": round(bray_curtis(observed, expected), 4),
            "detection": [detection(observed, expected, t) for t in args.thresholds],
        }
    if args.rep_seqs and args.expected_sequences:
        result["sequences"] = sequence_scores(abundance, read_fasta(Path(args.rep_seqs)),
                                              read_fasta(Path(args.expected_sequences)))
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--label", required=True, help="pipeline name for the results table")
    parser.add_argument("--table", required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--taxonomy-column", default="consensus_taxonomy")
    parser.add_argument("--expected-taxonomy", required=True)
    parser.add_argument("--expected-sample")
    parser.add_argument("--rep-seqs")
    parser.add_argument("--expected-sequences")
    parser.add_argument("--synonyms", default=str(Path(__file__).with_name("genus_synonyms.tsv")))
    parser.add_argument("--thresholds", type=float, nargs="+", default=[0.0, 0.001])
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    result = score(args)
    Path(args.output).write_text(json.dumps(result, indent=2), encoding="utf-8")
    genus = result["ranks"]["genus"]["detection"][0]
    print(f"{args.label}: genus F1 {genus['f1']} (P {genus['precision']}, R {genus['recall']}), "
          f"Bray-Curtis {result['ranks']['genus']['bray_curtis']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
