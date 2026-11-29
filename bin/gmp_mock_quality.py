#!/usr/bin/env python3
"""Evaluate observed 16S composition against a known mock community."""

from __future__ import annotations

import argparse
import csv
import html
import json
import re
from collections import defaultdict
from itertools import chain
from pathlib import Path


RANKS = ("domain", "phylum", "class", "order", "family", "genus", "species")


def _delimiter(first_line: str) -> str:
    return "\t" if "\t" in first_line else ","


def load_wide_table(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        delimiter = _delimiter(first)
        header = next(csv.reader([first], delimiter=delimiter))
        samples = [value.strip() for value in header[1:]]
        features: dict[str, list[float]] = {}
        for row in csv.reader(handle, delimiter=delimiter):
            if not row or not row[0].strip() or row[0].startswith("#"):
                continue
            try:
                features[row[0].strip()] = [float(value or 0) for value in row[1:1 + len(samples)]]
            except ValueError:
                continue
    if not samples or not features:
        raise ValueError(f"{path}: no numeric feature table found")
    return samples, features


def load_taxonomy(path: Path) -> dict[str, str]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        first = handle.readline()
        delimiter = _delimiter(first)
        reader = csv.DictReader(chain([first], handle), delimiter=delimiter)
        fields = {str(field).lower(): field for field in (reader.fieldnames or [])}
        feature_field = fields.get("feature_id") or fields.get("feature id") or fields.get("feature-id")
        taxonomy_field = fields.get("consensus_taxonomy") or fields.get("taxonomy") or fields.get("taxon")
        if not feature_field or not taxonomy_field:
            raise ValueError(f"{path}: expected feature_id and taxonomy columns")
        return {
            row[feature_field].strip(): row[taxonomy_field].strip()
            for row in reader if row.get(feature_field) and row.get(taxonomy_field)
        }


def load_expected(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        first = handle.readline()
        delimiter = _delimiter(first)
        reader = csv.DictReader(chain([first], handle), delimiter=delimiter)
        fields = {str(field).lower(): field for field in (reader.fieldnames or [])}
        sample_field = fields.get("sample_id") or fields.get("sample")
        taxonomy_field = fields.get("taxonomy") or fields.get("taxon")
        abundance_field = (fields.get("expected_relative_abundance") or
                           fields.get("relative_abundance") or fields.get("expected_abundance"))
        if not sample_field or not taxonomy_field or not abundance_field:
            raise ValueError(
                f"{path}: expected sample_id, taxonomy, and expected_relative_abundance columns"
            )
        rows = []
        for number, row in enumerate(reader, 2):
            try:
                abundance = float(row.get(abundance_field, "") or 0)
            except ValueError as exc:
                raise ValueError(f"{path}: row {number} has a non-numeric expected abundance") from exc
            if abundance < 0:
                raise ValueError(f"{path}: row {number} has a negative expected abundance")
            if row.get(sample_field) and row.get(taxonomy_field) and abundance > 0:
                rows.append({
                    "sample_id": row[sample_field].strip(),
                    "taxonomy": row[taxonomy_field].strip(),
                    "abundance": abundance,
                })
    if not rows:
        raise ValueError(f"{path}: no positive expected-composition rows found")
    return rows


def lineage(value: str) -> list[str]:
    result = []
    for raw in value.split(";"):
        label = raw.strip()
        label = re.sub(r"^(?:[dkpcofgs]__|[A-Za-z]_\d+__)", "", label, flags=re.I).strip()
        if not label or re.search(r"unassigned|unclassified|uncultured|unknown", label, flags=re.I):
            break
        result.append(label.casefold())
    return result


def rank_key(value: str, depth: int) -> str:
    parts = lineage(value)
    return "; ".join(parts[:depth]) if len(parts) >= depth else ""


def sample_key(value: str) -> str:
    return re.sub(r"(?:[-_]16s)$", "", value.strip(), flags=re.I).casefold()


def relative(values: dict[str, float]) -> dict[str, float]:
    total = sum(values.values())
    return {key: value / total for key, value in values.items()} if total else {}


def bray_curtis(expected: dict[str, float], observed: dict[str, float]) -> float:
    keys = set(expected) | set(observed)
    denominator = sum(expected.values()) + sum(observed.values())
    return sum(abs(expected.get(key, 0) - observed.get(key, 0)) for key in keys) / denominator if denominator else 0.0


def render_html(summary: dict, metric_rows: list[dict], taxon_rows: list[dict]) -> str:
    status = summary["status"]
    badge = "pass" if status == "PASS" else "fail"
    metrics = "".join(
        "<tr>" + "".join(f"<td>{html.escape(str(row[column]))}</td>" for column in (
            "sample_id", "rank", "expected_taxa", "observed_taxa", "true_positive_taxa",
            "taxon_accuracy_rate", "taxon_detection_rate", "bray_curtis", "status",
        )) + "</tr>" for row in metric_rows
    )
    taxa = "".join(
        f"<tr><td>{html.escape(str(row['sample_id']))}</td><td>{html.escape(str(row['taxonomy']))}</td>"
        f"<td>{row['expected_relative_abundance']:.6f}</td><td>{row['observed_relative_abundance']:.6f}</td>"
        f"<td>{row['absolute_error']:.6f}</td></tr>" for row in taxon_rows
    )
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AntraDrishti mock-community quality report</title><style>
body{{font:14px/1.5 Arial,sans-serif;color:#172824;margin:2rem auto;max-width:1180px;padding:0 1rem}}h1{{font-family:Georgia,serif}}
.badge{{display:inline-block;padding:.3rem .7rem;border-radius:1rem;font-weight:700}}.pass{{background:#dff4e8;color:#12603b}}.fail{{background:#ffe0e0;color:#8b2424}}
.cards{{display:grid;grid-template-columns:repeat(auto-fit,minmax(160px,1fr));gap:.8rem;margin:1.2rem 0}}.card{{border:1px solid #d8e1dd;padding:1rem;border-radius:8px}}.card strong{{display:block;font-size:1.4rem}}
table{{border-collapse:collapse;width:100%;font-size:.82rem;margin:1rem 0}}th,td{{padding:.55rem;border:1px solid #d8e1dd;text-align:left}}th{{background:#edf4f0}}.scroll{{overflow:auto}}
</style></head><body><h1>Mock-community quality assessment</h1><span class="badge {badge}">{status}</span>
<div class="cards"><div class="card"><span>Expected samples</span><strong>{summary['expected_samples']}</strong></div><div class="card"><span>Matched samples</span><strong>{summary['matched_samples']}</strong></div><div class="card"><span>Required rank</span><strong>{html.escape(summary['required_rank'])}</strong></div><div class="card"><span>Samples passing</span><strong>{summary['samples_passing']}</strong></div></div>
<p>Quality gate: taxon detection rate ≥ {summary['thresholds']['min_taxon_detection_rate']:.2f} and Bray–Curtis dissimilarity ≤ {summary['thresholds']['max_bray_curtis']:.2f} at {html.escape(summary['required_rank'])} rank.</p>
<h2>Rank-wise accuracy</h2><div class="scroll"><table><thead><tr><th>Sample</th><th>Rank</th><th>Expected taxa</th><th>Observed taxa</th><th>True positives</th><th>Accuracy rate</th><th>Detection rate</th><th>Bray–Curtis</th><th>Status</th></tr></thead><tbody>{metrics}</tbody></table></div>
<h2>Required-rank abundance comparison</h2><div class="scroll"><table><thead><tr><th>Sample</th><th>Taxonomy</th><th>Expected</th><th>Observed</th><th>Absolute error</th></tr></thead><tbody>{taxa}</tbody></table></div></body></html>"""


def run(feature_table: Path, taxonomy_path: Path, expected_path: Path, output: Path,
        required_depth: int, min_detection: float, max_bray: float,
        min_observed_fraction: float) -> dict:
    samples, feature_values = load_wide_table(feature_table)
    taxonomy = load_taxonomy(taxonomy_path)
    expected_rows = load_expected(expected_path)
    if not 1 <= required_depth <= len(RANKS):
        raise ValueError(f"required depth must be between 1 and {len(RANKS)}")
    for label, value in (
        ("minimum taxon detection rate", min_detection),
        ("maximum Bray-Curtis", max_bray),
        ("minimum observed relative abundance", min_observed_fraction),
    ):
        if not 0 <= value <= 1:
            raise ValueError(f"{label} must be between 0 and 1")

    observed_by_key = {sample_key(sample): (sample, index) for index, sample in enumerate(samples)}
    expected_by_sample: dict[str, list[dict]] = defaultdict(list)
    for row in expected_rows:
        expected_by_sample[row["sample_id"]].append(row)

    metric_rows: list[dict] = []
    taxon_rows: list[dict] = []
    missing_samples = []
    required_results = []
    for expected_sample, rows in sorted(expected_by_sample.items()):
        match = observed_by_key.get(sample_key(expected_sample))
        if not match:
            missing_samples.append(expected_sample)
            continue
        observed_sample, position = match
        for depth in range(1, required_depth + 1):
            expected_counts: dict[str, float] = defaultdict(float)
            observed_counts: dict[str, float] = defaultdict(float)
            for row in rows:
                key = rank_key(row["taxonomy"], depth)
                if key:
                    expected_counts[key] += float(row["abundance"])
            for feature, values in feature_values.items():
                key = rank_key(taxonomy.get(feature, ""), depth)
                if key and position < len(values):
                    observed_counts[key] += values[position]
            expected_rel = relative(expected_counts)
            observed_rel = relative(observed_counts)
            expected_taxa = {key for key, value in expected_rel.items() if value > 0}
            observed_taxa = {key for key, value in observed_rel.items() if value >= min_observed_fraction}
            true_positive = expected_taxa & observed_taxa
            detection = len(true_positive) / len(expected_taxa) if expected_taxa else 0.0
            accuracy = len(true_positive) / len(observed_taxa) if observed_taxa else 0.0
            bray = bray_curtis(expected_rel, observed_rel)
            status = "PASS" if detection >= min_detection and bray <= max_bray else "FAIL"
            metric = {
                "sample_id": expected_sample, "observed_sample_id": observed_sample,
                "rank": RANKS[depth - 1], "depth": depth,
                "expected_taxa": len(expected_taxa), "observed_taxa": len(observed_taxa),
                "true_positive_taxa": len(true_positive),
                "false_positive_taxa": len(observed_taxa - expected_taxa),
                "false_negative_taxa": len(expected_taxa - observed_taxa),
                "taxon_accuracy_rate": round(accuracy, 6),
                "taxon_detection_rate": round(detection, 6),
                "bray_curtis": round(bray, 6), "status": status,
            }
            metric_rows.append(metric)
            if depth == required_depth:
                required_results.append(metric)
                for taxon in sorted(expected_taxa | observed_taxa):
                    expected_value = expected_rel.get(taxon, 0.0)
                    observed_value = observed_rel.get(taxon, 0.0)
                    taxon_rows.append({
                        "sample_id": expected_sample, "taxonomy": taxon,
                        "expected_relative_abundance": expected_value,
                        "observed_relative_abundance": observed_value,
                        "absolute_error": abs(expected_value - observed_value),
                    })

    samples_passing = sum(row["status"] == "PASS" for row in required_results)
    status = "PASS" if required_results and samples_passing == len(required_results) and not missing_samples else "FAIL"
    warnings = []
    if missing_samples:
        warnings.append("expected mock samples absent from observed feature table: " + ", ".join(missing_samples))
    if not required_results:
        warnings.append("no expected mock sample matched an observed feature-table sample")
    summary = {
        "status": status, "method": "AntraDrishti rank-wise mock-community composition evaluation",
        "expected_samples": len(expected_by_sample), "matched_samples": len(required_results),
        "missing_samples": missing_samples, "required_depth": required_depth,
        "required_rank": RANKS[required_depth - 1], "samples_passing": samples_passing,
        "samples_failing": len(required_results) - samples_passing,
        "thresholds": {
            "min_taxon_detection_rate": min_detection,
            "max_bray_curtis": max_bray,
            "min_observed_relative_abundance": min_observed_fraction,
        },
        "warnings": warnings,
    }
    output.mkdir(parents=True, exist_ok=True)
    with (output / "mock_quality_by_rank.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(metric_rows[0]) if metric_rows else ["sample_id", "status"], delimiter="\t")
        writer.writeheader(); writer.writerows(metric_rows)
    with (output / "mock_quality_taxa.tsv").open("w", newline="", encoding="utf-8") as handle:
        fields = ["sample_id", "taxonomy", "expected_relative_abundance", "observed_relative_abundance", "absolute_error"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t")
        writer.writeheader(); writer.writerows(taxon_rows)
    (output / "mock_quality_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (output / "mock_quality_report.html").write_text(render_html(summary, metric_rows, taxon_rows), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--feature-table", required=True)
    parser.add_argument("--taxonomy", required=True)
    parser.add_argument("--expected-composition", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--required-depth", type=int, default=6)
    parser.add_argument("--min-taxon-detection-rate", type=float, default=0.8)
    parser.add_argument("--max-bray-curtis", type=float, default=0.3)
    parser.add_argument("--min-observed-relative-abundance", type=float, default=0.001)
    args = parser.parse_args()
    summary = run(
        Path(args.feature_table), Path(args.taxonomy), Path(args.expected_composition),
        Path(args.output_dir), args.required_depth, args.min_taxon_detection_rate,
        args.max_bray_curtis, args.min_observed_relative_abundance,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
