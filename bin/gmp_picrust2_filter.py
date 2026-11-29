#!/usr/bin/env python3
"""Filter extremely rare ASVs from the copy used for PICRUSt2 placement."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def fasta_records(path: Path):
    header = None
    sequence = []
    with path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\r\n")
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(sequence)
                header = line[1:]
                sequence = []
            elif header is not None:
                sequence.append(line.strip())
    if header is not None:
        yield header, "".join(sequence)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--table", required=True, type=Path)
    parser.add_argument("--sequences", required=True, type=Path)
    parser.add_argument("--output-table", required=True, type=Path)
    parser.add_argument("--output-sequences", required=True, type=Path)
    parser.add_argument("--summary", required=True, type=Path)
    parser.add_argument("--min-total-count", type=int, default=10)
    parser.add_argument("--min-prevalence", type=int, default=2)
    parser.add_argument(
        "--max-features",
        type=int,
        default=2000,
        help=(
            "Maximum ASVs sent to phylogenetic placement after count/prevalence "
            "filtering. Set to 0 for no cap. Highest-abundance ASVs are retained."
        ),
    )
    args = parser.parse_args()

    if args.min_total_count < 1:
        parser.error("--min-total-count must be at least 1")
    if args.min_prevalence < 1:
        parser.error("--min-prevalence must be at least 1")
    if args.max_features < 0:
        parser.error("--max-features cannot be negative")

    from biom import load_table
    from biom.util import biom_open

    table = load_table(str(args.table))
    observation_ids = list(table.ids(axis="observation"))
    candidates = []
    reads_before = float(table.sum())
    for observation_id in observation_ids:
        values = table.data(observation_id, axis="observation", dense=True)
        total_count = float(values.sum())
        prevalence = sum(float(value) > 0 for value in values)
        if (
            total_count >= args.min_total_count
            and prevalence >= args.min_prevalence
        ):
            candidates.append((observation_id, total_count, prevalence))
    candidates.sort(key=lambda item: (-item[1], -item[2], item[0]))
    eligible_features = len(candidates)
    if args.max_features:
        candidates = candidates[: args.max_features]
    retained = {item[0] for item in candidates}
    if not retained:
        raise SystemExit(
            "PICRUSt2 filtering removed every ASV; lower "
            "picrust2_min_feature_count or picrust2_min_prevalence."
        )

    filtered = table.filter(retained, axis="observation", inplace=False)
    reads_after = float(filtered.sum())
    args.output_table.parent.mkdir(parents=True, exist_ok=True)
    with biom_open(str(args.output_table), "w") as handle:
        filtered.to_hdf5(handle, "AntraDrishti PICRUSt2 rare-feature filter")

    written = 0
    args.output_sequences.parent.mkdir(parents=True, exist_ok=True)
    with args.output_sequences.open("w", encoding="utf-8", newline="\n") as handle:
        for header, sequence in fasta_records(args.sequences):
            sequence_id = header.split(None, 1)[0]
            if sequence_id not in retained:
                continue
            handle.write(f">{header}\n{sequence}\n")
            written += 1

    missing_sequences = len(retained) - written
    if written == 0 or missing_sequences:
        raise SystemExit(
            f"Filtered BIOM/FASTA mismatch: retained={len(retained)}, "
            f"written={written}, missing={missing_sequences}."
        )

    summary = {
        "minimum_total_count": args.min_total_count,
        "minimum_sample_prevalence": args.min_prevalence,
        "maximum_features": args.max_features or None,
        "features_before": len(observation_ids),
        "features_eligible": eligible_features,
        "features_after": len(retained),
        "features_removed": len(observation_ids) - len(retained),
        "feature_cap_applied": bool(args.max_features and eligible_features > args.max_features),
        "reads_before": int(reads_before),
        "reads_after": int(reads_after),
        "retained_read_fraction": reads_after / reads_before if reads_before else 0.0,
        "selection": "minimum count/prevalence, then highest total abundance",
        "scope": "PICRUSt2 input only; taxonomy and diversity tables are unchanged",
    }
    args.summary.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(summary, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
