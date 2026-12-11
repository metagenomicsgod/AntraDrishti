#!/usr/bin/env python3
"""Put Ion 16S ASVs into one orientation and merge reverse-complement duplicates.

Ion Torrent amplicon libraries are sequenced from both strands, so DADA2
returns a mix of forward and reverse-complement ASVs, and the same amplicon
often appears twice (once per strand). Left as is:

* ``classify-sklearn`` with its default ``auto`` orientation picks a single
  orientation for the whole set and leaves the other half Unassigned;
* the same organism is counted as two features, inflating richness and
  distorting diversity;
* the phylogenetic alignment and PICRUSt2 placement receive sequences in
  mixed orientation.

Each ASV is classified in both orientations with the run's SILVA classifier
and kept in the orientation that gives the better call: an assigned taxon
beats Unassigned, a deeper assignment beats a shallower one, and confidence
breaks remaining ties (``Unassigned`` confidence is not comparable, because
the classifier reports it as 1 - p). ASVs whose oriented sequences are
identical are then merged by summing their counts, and features are renamed
with the MD5 of the oriented sequence, as DADA2 does.

Orientation is inferred from the reference classifier; it does not change any
read count and does not alter sequences other than reverse-complementing.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import OrderedDict
from pathlib import Path

CONFIDENCE = 0.7


def _rank_count(taxon: str) -> int:
    return len([part for part in str(taxon).split(";") if part.strip()])


def call_score(taxon: str, confidence: float) -> tuple:
    """Sort key for one orientation's classification (larger is better)."""
    assigned = str(taxon).strip() not in {"", "Unassigned", "Unclassified"}
    if not assigned:
        return (0, 0, 0.0)
    return (1, _rank_count(taxon), float(confidence))


def choose_orientation(forward: tuple[str, float], reverse: tuple[str, float]) -> str:
    """Return "reverse" only when the reverse complement is clearly the better call."""
    return "reverse" if call_score(*reverse) > call_score(*forward) else "forward"


def reverse_complement(sequence: str) -> str:
    table = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")
    return sequence.translate(table)[::-1]


def feature_id(sequence: str) -> str:
    return hashlib.md5(sequence.upper().encode("ascii")).hexdigest()


def orient(sequences: "OrderedDict[str, str]", forward_calls: dict, reverse_calls: dict) -> tuple[dict, list[dict]]:
    """Decide orientation per ASV and group ASVs that become identical.

    Returns ``groups`` (new feature id -> {"sequence", "members"}) and one
    decision record per original ASV.
    """
    groups: "OrderedDict[str, dict]" = OrderedDict()
    decisions = []
    for asv, sequence in sequences.items():
        forward = forward_calls.get(asv, ("Unassigned", 0.0))
        reverse = reverse_calls.get(asv, ("Unassigned", 0.0))
        direction = choose_orientation(forward, reverse)
        oriented = sequence if direction == "forward" else reverse_complement(sequence)
        new_id = feature_id(oriented)
        groups.setdefault(new_id, {"sequence": oriented.upper(), "members": []})["members"].append(asv)
        decisions.append({
            "feature_id": asv, "oriented_feature_id": new_id, "orientation": direction,
            "forward_taxon": forward[0], "forward_confidence": round(float(forward[1]), 4),
            "reverse_taxon": reverse[0], "reverse_confidence": round(float(reverse[1]), 4),
        })
    return groups, decisions


def summarize(decisions: list[dict], groups: dict, counts: dict[str, float]) -> dict:
    total_reads = sum(counts.values()) or 0.0
    reversed_ids = [item["feature_id"] for item in decisions if item["orientation"] == "reverse"]
    merged = {new_id: group for new_id, group in groups.items() if len(group["members"]) > 1}
    unassigned_both = [
        item for item in decisions
        if call_score(item["forward_taxon"], item["forward_confidence"])[0] == 0
        and call_score(item["reverse_taxon"], item["reverse_confidence"])[0] == 0
    ]
    return {
        "input_features": len(decisions),
        "output_features": len(groups),
        "reverse_complemented_features": len(reversed_ids),
        "reverse_complemented_read_fraction": round(sum(counts.get(i, 0) for i in reversed_ids) / total_reads, 4) if total_reads else 0.0,
        "merged_feature_groups": len(merged),
        "features_merged_away": sum(len(group["members"]) - 1 for group in merged.values()),
        "unassigned_in_both_orientations": len(unassigned_both),
        "unassigned_in_both_orientations_read_fraction": round(
            sum(counts.get(item["feature_id"], 0) for item in unassigned_both) / total_reads, 4) if total_reads else 0.0,
        "rule": "assigned > deeper assignment > higher confidence; ties keep the DADA2 orientation",
        "classifier_confidence": CONFIDENCE,
    }


def classify_both(sequences: "OrderedDict[str, str]", pipeline, jobs: int) -> tuple[dict, dict]:
    import skbio
    from q2_feature_classifier._skl import predict

    def records(reverse: bool):
        for asv, sequence in sequences.items():
            dna = skbio.DNA(reverse_complement(sequence) if reverse else sequence, metadata={"id": asv})
            yield dna

    calls = []
    for reverse in (False, True):
        result = predict(records(reverse), pipeline, chunk_size=20000, n_jobs=jobs, confidence=CONFIDENCE)
        calls.append({asv: (taxon, float(conf)) for asv, taxon, conf in result})
    return calls[0], calls[1]


def run(table_path: Path, sequences_path: Path, classifier_path: Path, out_dir: Path, jobs: int) -> dict:
    import biom
    import numpy as np
    import pandas as pd
    import skbio
    from qiime2 import Artifact
    from sklearn.pipeline import Pipeline

    out_dir.mkdir(parents=True, exist_ok=True)
    table: biom.Table = Artifact.load(str(table_path)).view(biom.Table)
    series = Artifact.load(str(sequences_path)).view(pd.Series)
    sequences = OrderedDict((str(asv), str(dna)) for asv, dna in series.items())
    pipeline = Artifact.load(str(classifier_path)).view(Pipeline)
    forward_calls, reverse_calls = classify_both(sequences, pipeline, jobs)
    groups, decisions = orient(sequences, forward_calls, reverse_calls)

    observation_ids = list(table.ids(axis="observation"))
    sample_ids = list(table.ids(axis="sample"))
    matrix = table.matrix_data.toarray()
    row_of = {asv: index for index, asv in enumerate(observation_ids)}
    counts = {asv: float(matrix[row_of[asv]].sum()) for asv in observation_ids}
    new_ids, rows = [], []
    for new_id, group in groups.items():
        present = [row_of[asv] for asv in group["members"] if asv in row_of]
        if not present:
            continue
        new_ids.append(new_id)
        rows.append(matrix[present].sum(axis=0))
    merged = biom.Table(np.vstack(rows) if rows else np.zeros((0, len(sample_ids))), new_ids, sample_ids)
    if abs(merged.sum() - table.sum()) > 1e-6:
        raise RuntimeError("Read totals changed during orientation; refusing to write output.")

    oriented = pd.Series(
        [skbio.DNA(groups[new_id]["sequence"], metadata={"id": new_id}) for new_id in new_ids], index=new_ids
    )
    oriented.index.name = "Feature ID"
    Artifact.import_data("FeatureTable[Frequency]", merged).save(str(out_dir / "asv_table.qza"))
    Artifact.import_data("FeatureData[Sequence]", oriented).save(str(out_dir / "rep_seqs.qza"))

    with (out_dir / "orientation_decisions.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(decisions[0]) if decisions else ["feature_id"], delimiter="\t")
        writer.writeheader()
        writer.writerows(decisions)
    summary = summarize(decisions, groups, counts)
    summary.update({"total_reads": float(table.sum()), "samples": len(sample_ids)})
    (out_dir / "orientation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--table", type=Path, required=True)
    parser.add_argument("--sequences", type=Path, required=True)
    parser.add_argument("--classifier", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    print(json.dumps(run(args.table, args.sequences, args.classifier, args.out_dir, args.jobs), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
