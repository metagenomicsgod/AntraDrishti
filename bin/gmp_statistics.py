#!/usr/bin/env python3
"""Dependency-light exploratory microbiome cohort statistics with safety gates."""

from __future__ import annotations

import argparse
import csv
import json
import math
import random
from collections import Counter, defaultdict
from pathlib import Path

from gmp_diversity_metrics import ALPHA_DEFINITIONS, alpha_group_tests, alpha_metrics, anosim, is_counts


def load_wide_table(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        header = next(csv.reader([first], delimiter=delimiter))
        samples = [x.strip() for x in header[1:]]
        features = {}
        reader = csv.reader(handle, delimiter=delimiter)
        for row in reader:
            if not row or not row[0].strip() or row[0].startswith("#"):
                continue
            values = row[1:1 + len(samples)]
            try:
                features[row[0].strip()] = [float(x or 0) for x in values]
            except ValueError:
                continue
    if not samples or not features:
        raise ValueError(f"{path}: no numeric feature table found")
    return samples, features


def load_metadata(path: Path) -> dict[str, dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.DictReader(handle))
    if not rows or "sample_id" not in rows[0]:
        raise ValueError("metadata requires sample_id")
    return {row["sample_id"]: row for row in rows}


def relative(values: list[float]) -> list[float]:
    total = sum(values)
    return [x / total for x in values] if total else [0.0 for x in values]


def bray(a: list[float], b: list[float]) -> float:
    denominator = sum(a) + sum(b)
    return sum(abs(x - y) for x, y in zip(a, b)) / denominator if denominator else 0.0


def pseudo_f(dist: list[list[float]], labels: list[str]) -> float:
    n = len(labels); groups = sorted(set(labels)); k = len(groups)
    if n <= k or k < 2:
        return 0.0
    total = sum(dist[i][j] ** 2 for i in range(n) for j in range(i)) / n
    within = 0.0
    for group in groups:
        ids = [i for i, label in enumerate(labels) if label == group]
        within += sum(dist[i][j] ** 2 for pos, i in enumerate(ids) for j in ids[:pos]) / len(ids)
    among = max(total - within, 0.0)
    return (among / (k - 1)) / (within / (n - k)) if within else 0.0


def one_way_f(values: list[float], labels: list[str]) -> float:
    groups = sorted(set(labels)); n = len(values); k = len(groups)
    if n <= k or k < 2:
        return 0.0
    overall = sum(values) / n
    between = 0.0; within = 0.0
    for group in groups:
        selected = [v for v, label in zip(values, labels) if label == group]
        mean = sum(selected) / len(selected)
        between += len(selected) * (mean - overall) ** 2
        within += sum((v - mean) ** 2 for v in selected)
    return (between / (k - 1)) / (within / (n - k)) if within else 0.0


def permutation_p(observed: float, statistic, labels: list[str], permutations: int, rng: random.Random) -> float:
    exceed = 0
    shuffled = list(labels)
    for _ in range(permutations):
        rng.shuffle(shuffled)
        if statistic(shuffled) >= observed - 1e-12:
            exceed += 1
    return (exceed + 1) / (permutations + 1)


def bh_adjust(rows: list[dict]) -> None:
    ordered = sorted(enumerate(rows), key=lambda item: item[1]["p_value"])
    running = 1.0; total = len(rows)
    for rank in range(total, 0, -1):
        index, row = ordered[rank - 1]
        running = min(running, row["p_value"] * total / rank)
        rows[index]["q_value"] = running


def confounding(metadata: list[dict], group_column: str) -> list[str]:
    warnings = []
    for batch in ("extraction_batch", "library_batch", "sequencing_run"):
        pairs = [(row.get(group_column, ""), row.get(batch, "")) for row in metadata if row.get(batch)]
        if not pairs:
            continue
        batch_groups = defaultdict(set); group_batches = defaultdict(set)
        for group, value in pairs:
            batch_groups[value].add(group); group_batches[group].add(value)
        if all(len(v) == 1 for v in batch_groups.values()) and all(len(v) == 1 for v in group_batches.values()):
            warnings.append(f"{group_column} is completely confounded with {batch}")
    return warnings


def run(table: Path, metadata_path: Path, output: Path, group_column: str,
        permutations: int, seed: int, min_group_size: int) -> dict:
    table_samples, features = load_wide_table(table)
    metadata_map = load_metadata(metadata_path)
    samples = [s for s in table_samples if s in metadata_map and metadata_map[s].get(group_column)]
    positions = [table_samples.index(s) for s in samples]
    metadata = [metadata_map[s] for s in samples]
    labels = [row[group_column] for row in metadata]
    group_sizes = Counter(labels)
    warnings = confounding(metadata, group_column)
    if len(group_sizes) < 2:
        warnings.append("fewer than two non-empty groups")
    if group_sizes and min(group_sizes.values()) < min_group_size:
        warnings.append(f"at least one group has fewer than {min_group_size} samples")

    matrix = [[features[f][pos] for f in features] for pos in positions]
    output.mkdir(parents=True, exist_ok=True)
    counts = all(is_counts(values) for values in matrix if sum(values) > 0)
    alpha_keys = [d[0] for d in ALPHA_DEFINITIONS if counts or not d[4]]
    alpha_rows = []
    for sample, values, label in zip(samples, matrix, labels):
        metrics = alpha_metrics(values)
        row = {"sample_id": sample, group_column: label}
        for key in alpha_keys:
            row["observed_features" if key == "observed" else key] = metrics[key]
        alpha_rows.append(row)
    alpha_columns = ["observed_features" if key == "observed" else key for key in alpha_keys]
    with (output / "alpha_diversity.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample_id", group_column, *alpha_columns], delimiter="\t")
        writer.writeheader(); writer.writerows(alpha_rows)

    n = len(samples)
    distances = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            distances[i][j] = distances[j][i] = bray(matrix[i], matrix[j])
    with (output / "bray_curtis.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t"); writer.writerow(["sample_id", *samples])
        for sample, row in zip(samples, distances): writer.writerow([sample, *[f"{x:.8f}" for x in row]])

    rng = random.Random(seed)
    permanova_f = pseudo_f(distances, labels)
    permanova_p = permutation_p(permanova_f, lambda x: pseudo_f(distances, x), labels, permutations, rng) if n else 1.0

    dispersions = [0.0] * n
    for group in group_sizes:
        ids = [i for i, label in enumerate(labels) if label == group]
        medoid = min(ids, key=lambda candidate: sum(distances[candidate][other] for other in ids))
        for index in ids:
            dispersions[index] = distances[index][medoid]
    dispersion_f = one_way_f(dispersions, labels)
    dispersion_p = permutation_p(dispersion_f, lambda x: one_way_f(dispersions, x), labels, permutations, rng) if n else 1.0
    with (output / "dispersion.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", group_column, "distance_to_group_medoid"])
        for sample, label, value in zip(samples, labels, dispersions):
            writer.writerow([sample, label, f"{value:.8f}"])

    feature_rows = []
    inferential_allowed = len(group_sizes) >= 2 and min(group_sizes.values(), default=0) >= min_group_size and not warnings
    for feature, all_values in features.items():
        values = [math.log1p(all_values[pos]) for pos in positions]
        means = {g: sum(v for v, label in zip(values, labels) if label == g) / group_sizes[g] for g in group_sizes}
        observed = max(means.values(), default=0) - min(means.values(), default=0)
        def effect(permuted):
            local = {g: sum(v for v, label in zip(values, permuted) if label == g) / group_sizes[g] for g in group_sizes}
            return max(local.values(), default=0) - min(local.values(), default=0)
        p_value = permutation_p(observed, effect, labels, permutations, rng) if inferential_allowed else 1.0
        feature_rows.append({"feature_id": feature, "log1p_mean_range": observed,
                             "prevalence": sum(all_values[pos] > 0 for pos in positions) / max(len(positions), 1), "p_value": p_value})
    bh_adjust(feature_rows)
    with (output / "feature_permutation_tests.tsv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["feature_id", "log1p_mean_range", "prevalence", "p_value", "q_value"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t"); writer.writeheader(); writer.writerows(feature_rows)

    # Separate random stream, so adding ANOSIM leaves the earlier permutation p-values unchanged.
    anosim_result = anosim(distances, labels, permutations, random.Random(seed)) if len(group_sizes) >= 2 else None
    group_tests_allowed = len(group_sizes) >= 2 and min(group_sizes.values(), default=0) >= min_group_size
    alpha_tests = alpha_group_tests(alpha_rows, group_column, alpha_columns, list(group_sizes)) if group_tests_allowed else []
    with (output / "alpha_group_tests.tsv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["metric", "comparison", "test", "statistic", "n", "p_value", "q_value"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t"); writer.writeheader(); writer.writerows(alpha_tests)

    summary = {"samples": n, "features": len(features), "group_column": group_column,
               "group_sizes": dict(group_sizes), "permutations": permutations,
               "permanova": {"pseudo_f": permanova_f, "p_value": permanova_p},
               "dispersion_test": {"f": dispersion_f, "p_value": dispersion_p},
               "anosim": anosim_result,
               "repeated_subjects": sum(1 for size in Counter(
                   row.get("subject_id", "").strip() for row in metadata if row.get("subject_id", "").strip()
               ).values() if size > 1),
               "alpha_metrics": alpha_columns,
               "alpha_group_tests": [row for row in alpha_tests if row["comparison"] == "all groups"],
               "alpha_group_tests_allowed": group_tests_allowed,
               "inferential_feature_tests_allowed": inferential_allowed, "warnings": warnings}
    (output / "statistics_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-table", required=True)
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--min-group-size", type=int, default=3)
    args = parser.parse_args()
    summary = run(Path(args.feature_table), Path(args.metadata), Path(args.output_dir),
                  args.group_column, args.permutations, args.seed, args.min_group_size)
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
