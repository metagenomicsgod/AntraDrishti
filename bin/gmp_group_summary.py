#!/usr/bin/env python3
"""Study-group summaries for 16S, Target Species and functional profiles.

Builds descriptive, metadata-driven group views from tables a run has already
produced. Samples are always ordered by study group so members of one group sit
together. Nothing here is an inferential test: formal comparisons stay in the
cohort statistics, which carry their own eligibility checks.

Inputs are discovered by file name below ``--results`` so the same code runs
inside Nextflow (staged inputs) and against a finished run directory.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import html
import json
import math
import random
import re
from pathlib import Path

from gmp_export import EXPORT_CSS, EXPORT_SCRIPT, write_xlsx

LIBRARY_SUFFIXES = ("_TARGET_SPECIES", "_16S", "-TARGET_SPECIES", "-16S")
GROUP_COLORS = ["#0d5b48", "#c0622b", "#3b5ba5", "#8a4fa3", "#b8902a", "#2f8f9d", "#a83c5a", "#5c6b2e"]
TAXON_COLORS = ["#1b7f6a", "#e07b39", "#4a6fc1", "#a25fbf", "#d1a23a", "#3aa6b5", "#c24d6e",
                "#7a8f3a", "#8c6d4f", "#5f7c99", "#b0b0b0"]
FUNCTION_TABLES = {
    "metacyc_pathway_abundance_annotated.tsv": ("16S MetaCyc pathways", "predicted"),
    "ko_abundance_annotated.tsv": ("16S KEGG Orthologs", "predicted"),
    "ec_abundance_annotated.tsv": ("16S enzymes (EC)", "predicted"),
    "metacyc_potential.tsv": ("Target Species MetaCyc pathways", "target"),
    "ko_potential.tsv": ("Target Species KEGG Orthologs", "target"),
    "ec_potential.tsv": ("Target Species enzymes (EC)", "target"),
    "metabolite_potential.tsv": ("Target Species metabolites", "target"),
}
EVIDENCE_LABELS = {
    "predicted": "Predicted functional potential (PICRUSt2, from 16S) — not measured",
    "target": "Detection-weighted reference functional potential — not measured gene abundance, pathway activity, flux or metabolite concentration",
}


def clean_library(value: str) -> str:
    text = str(value or "").strip()
    for suffix in LIBRARY_SUFFIXES:
        if text.upper().endswith(suffix):
            return text[: -len(suffix)]
    return text


def natural_key(value: str) -> list:
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", str(value))]


def number(value: object) -> float:
    try:
        result = float(value or 0)
    except (TypeError, ValueError):
        return 0.0
    return result if math.isfinite(result) else 0.0


def find_files(results: Path, pattern: str) -> list[Path]:
    """Files matching a name pattern anywhere below results, following symlinked folders.

    Nextflow stages a process's output folder (for example PICRUSt2's picrust2/) as a
    symlink, and Path.rglob does not descend into symlinked folders before Python 3.13.
    """
    import fnmatch
    import os
    found, seen = [], set()
    for folder, dirs, files in os.walk(results, followlinks=True):
        real = os.path.realpath(folder)
        if real in seen:  # a link cycle
            dirs[:] = []
            continue
        seen.add(real)
        found += [Path(folder) / f for f in files if fnmatch.fnmatchcase(f, pattern)]
    return sorted(found)


def first(results: Path, name: str) -> Path | None:
    matches = find_files(results, name)
    return matches[0] if matches else None


def open_text(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open(encoding="utf-8-sig", newline="")


# ---------------------------------------------------------------- metadata ---

class Groups:
    """Resolve library or biological ids to study groups, in a stable order."""

    def __init__(self, metadata: Path, column: str, order: list[str] | None = None):
        with metadata.open(encoding="utf-8-sig", newline="") as handle:
            rows = list(csv.DictReader(handle))
        if not rows or "sample_id" not in rows[0]:
            raise ValueError(f"{metadata}: metadata needs a sample_id column")
        if column not in rows[0]:
            raise ValueError(f"{metadata}: group column '{column}' is missing")
        self.column = column
        self.by_id: dict[str, str] = {}
        self.controls: set[str] = set()
        seen: list[str] = []
        canonical: dict[str, str] = {}
        for row in rows:
            ids = {row.get("sample_id", ""), row.get("biological_sample_id", ""), clean_library(row.get("sample_id", ""))}
            ids = {value.strip() for value in ids if value and value.strip()}
            control = str(row.get("control_type", "")).strip().lower()
            if control and control != "sample":
                self.controls.update(ids)
                continue
            label = re.sub(r"\s+", " ", str(row.get(column, "")).strip())
            if not label:
                continue
            # Case/spacing variants ("healthy", "Healthy ") are the same group.
            label = canonical.setdefault(label.lower(), label)
            if label not in seen:
                seen.append(label)
            for value in ids:
                self.by_id[value] = label
        if order:
            wanted = [canonical.get(item.strip().lower(), item.strip()) for item in order if item.strip()]
            seen = [g for g in wanted if g in seen] + [g for g in seen if g not in wanted]
        self.order = seen

    def of(self, library: str) -> str:
        return self.by_id.get(library) or self.by_id.get(clean_library(library), "")

    def sort(self, ids: list[str]) -> list[str]:
        rank = {group: index for index, group in enumerate(self.order)}
        return sorted(ids, key=lambda value: (rank.get(self.of(value), len(rank)), natural_key(clean_library(value))))

    def color(self, group: str) -> str:
        index = self.order.index(group) if group in self.order else len(self.order)
        return GROUP_COLORS[index % len(GROUP_COLORS)] if group in self.order else "#888888"


# ------------------------------------------------------------- statistics ---

def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


def quantile(values: list[float], fraction: float) -> float:
    if not values:
        return 0.0
    ordered = sorted(values)
    position = (len(ordered) - 1) * fraction
    low = math.floor(position)
    high = min(low + 1, len(ordered) - 1)
    return ordered[low] + (ordered[high] - ordered[low]) * (position - low)


def rarefy(counts: list[int], depth: int, rng: random.Random) -> list[int]:
    cumulative, total = [], 0
    for value in counts:
        total += value
        cumulative.append(total)
    result = [0] * len(counts)
    if total <= depth:
        return list(counts)
    import bisect
    for draw in rng.sample(range(total), depth):
        result[bisect.bisect_right(cumulative, draw)] += 1
    return result


def read_wide(path: Path) -> tuple[list[str], dict[str, list[float]], dict[str, str]]:
    """Read a feature x sample table; returns samples, values and descriptions."""
    with open_text(path) as handle:
        lines = [line for line in handle if line.strip() and not line.startswith("# Constructed")]
    reader = csv.reader(lines, delimiter="\t")
    header = next(reader)
    lowered = [cell.strip().lower() for cell in header]
    description_index = next((i for i, name in enumerate(lowered) if name in {"description", "name", "pathway_name"}), None)
    sample_indexes = [i for i in range(1, len(header)) if i != description_index]
    samples = [header[i].strip() for i in sample_indexes]
    values: dict[str, list[float]] = {}
    descriptions: dict[str, str] = {}
    for row in reader:
        if not row or not row[0].strip() or row[0].startswith("#"):
            continue
        feature = row[0].strip()
        values[feature] = [number(row[i]) if i < len(row) else 0.0 for i in sample_indexes]
        if description_index is not None and description_index < len(row):
            descriptions[feature] = row[description_index].strip()
    return samples, values, descriptions


def largest_differences(rows: list[dict], order: list[str], min_mean: float, limit: int = 15) -> list[dict]:
    """Features whose group means differ most (log2 of highest/lowest group mean).

    Descriptive ranking only; a small pseudo-count keeps near-zero means from
    dominating, and rare features below ``min_mean`` percent are skipped.
    """
    if len(order) < 2:
        return []
    ranked = []
    for row in rows:
        if row["overall_mean_percent"] < min_mean:
            continue
        means = {g: row["groups"][g]["mean_percent"] for g in order}
        high = max(means, key=means.get)
        low = min(means, key=means.get)
        fold = math.log2((means[high] + min_mean) / (means[low] + min_mean))
        ranked.append({**row, "higher_in": high, "lower_in": low, "log2_fold": fold})
    ranked.sort(key=lambda item: item["log2_fold"], reverse=True)
    return ranked[:limit]


# --------------------------------------------------------------- sections ---

def summarise_16s(results: Path, groups: Groups, min_reads: int, seed: int) -> dict:
    taxonomy = first(results, "taxonomy_rank_abundance.tsv")
    totals_path = first(results, "sample_read_totals.tsv")
    if not taxonomy or not totals_path:
        return {"status": "NOT_AVAILABLE", "reason": "16S taxonomy abundance tables were not found"}
    depth: dict[str, int] = {}
    with totals_path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            depth[row["sample_id"]] = int(number(row.get("feature_table_read_count")))
    libraries = groups.sort([s for s in depth if groups.of(s)])
    included = [s for s in libraries if depth[s] >= min_reads]
    excluded = [s for s in libraries if depth[s] < min_reads]
    ranks: dict[str, dict[str, dict[str, float]]] = {"phylum": {}, "genus": {}}
    with taxonomy.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            rank = row.get("rank", "")
            if rank in ranks and row.get("sample_id") in depth:
                ranks[rank].setdefault(row["taxon"], {})[row["sample_id"]] = number(row.get("relative_abundance_percent"))

    def rank_table(rank: str, limit: int | None) -> list[dict]:
        rows = []
        for taxon, per_sample in ranks[rank].items():
            overall = mean([per_sample.get(s, 0.0) for s in included])
            entry = {"taxon": taxon, "overall_mean_percent": overall, "groups": {}}
            for group in groups.order:
                members = [s for s in included if groups.of(s) == group]
                values = [per_sample.get(s, 0.0) for s in members]
                entry["groups"][group] = {
                    "mean_percent": mean(values),
                    "prevalence": sum(v > 0 for v in values), "n": len(values),
                }
            entry["sample_percent"] = {s: per_sample.get(s, 0.0) for s in libraries}
            rows.append(entry)
        rows.sort(key=lambda item: item["overall_mean_percent"], reverse=True)
        return rows[:limit]

    alpha = {}
    feature_table = first(results, "feature_table.tsv")
    rarefaction_depth = min((depth[s] for s in included), default=0)
    if feature_table and included:
        samples, values, _ = read_wide(feature_table)
        rng = random.Random(seed)
        for sample in included:
            if sample not in samples:
                continue
            column = samples.index(sample)
            counts = [int(round(v[column])) for v in values.values()]
            sub = rarefy(counts, rarefaction_depth, rng)
            total = sum(sub)
            shannon = -sum((c / total) * math.log(c / total) for c in sub if c) if total else 0.0
            alpha[sample] = {"observed_features": sum(c > 0 for c in sub), "shannon": shannon}
    alpha_groups = {}
    for group in groups.order:
        members = [s for s in included if groups.of(s) == group and s in alpha]
        alpha_groups[group] = {
            metric: {"median": quantile([alpha[s][metric] for s in members], 0.5),
                     "q1": quantile([alpha[s][metric] for s in members], 0.25),
                     "q3": quantile([alpha[s][metric] for s in members], 0.75), "n": len(members)}
            for metric in ("observed_features", "shannon")
        }
    all_genera = rank_table("genus", None)
    return {
        "status": "AVAILABLE", "min_reads": min_reads, "samples": libraries, "included": included,
        "excluded_low_depth": excluded, "depth": depth, "rarefaction_depth": rarefaction_depth,
        "phylum": rank_table("phylum", 10), "genus": all_genera[:20], "genus_all": all_genera,
        "genus_differences": largest_differences(all_genera, groups.order, 0.1),
        "alpha": alpha, "alpha_groups": alpha_groups,
    }


def summarise_target(results: Path, groups: Groups, min_reads: int) -> dict:
    wide = first(results, "target_species_wide.tsv")
    raw = first(results, "target_species_raw_counts.tsv")
    if not wide or not raw:
        return {"status": "NOT_AVAILABLE", "reason": "Target Species tables were not found"}
    raw_samples, raw_values, _ = read_wide(raw)
    wide_samples, wide_values, _ = read_wide(wide)
    panel_reads = {s: sum(v[i] for v in raw_values.values()) for i, s in enumerate(raw_samples)}
    missing_labels: list[str] = []
    for summary in find_files(results, "target_species_mapping_summary.json"):
        try:
            data = json.loads(summary.read_text(encoding="utf-8"))
        except (OSError, json.JSONDecodeError):
            continue
        if data.get("library_id") in panel_reads and data.get("panel_mapped_reads") is not None:
            panel_reads[data["library_id"]] = number(data["panel_mapped_reads"])
        missing_labels = missing_labels or list(data.get("missing_panel_labels") or [])
    libraries = groups.sort([s for s in raw_samples if groups.of(s)])
    assessable = [s for s in libraries if panel_reads.get(s, 0) >= min_reads]
    rows = []
    for species, values in raw_values.items():
        abundance = wide_values.get(species, [0.0] * len(wide_samples))
        sample_abundance = {s: abundance[wide_samples.index(s)] * 100 if s in wide_samples else 0.0 for s in libraries}
        sample_reads = {s: values[raw_samples.index(s)] for s in libraries}
        entry = {"species": species, "groups": {}, "sample_percent": sample_abundance, "sample_reads": sample_reads}
        detected_any = 0
        for group in groups.order:
            members = [s for s in assessable if groups.of(s) == group]
            detected = sum(sample_reads[s] > 0 for s in members)
            detected_any += detected
            entry["groups"][group] = {"detected": detected, "n": len(members),
                                      "mean_percent": mean([sample_abundance[s] for s in members])}
        entry["detected_libraries"] = detected_any
        entry["overall_mean_percent"] = mean([sample_abundance[s] for s in assessable])
        if detected_any:
            rows.append(entry)
    rows.sort(key=lambda item: (item["detected_libraries"], item["overall_mean_percent"]), reverse=True)
    return {
        "status": "AVAILABLE", "min_panel_reads": min_reads, "samples": libraries,
        "assessable": assessable, "not_assessable": [s for s in libraries if s not in assessable],
        "panel_reads": {s: panel_reads.get(s, 0) for s in libraries},
        "species": rows, "labels_without_reference": missing_labels,
    }


def summarise_functions(results: Path, groups: Groups, assessable_16s: list[str], assessable_target: list[str]) -> list[dict]:
    sections = []
    for name, (label, evidence) in FUNCTION_TABLES.items():
        path = first(results, name)
        if not path:
            continue
        samples, values, descriptions = read_wide(path)
        allowed = set(assessable_16s if evidence == "predicted" else assessable_target)
        columns = [i for i, s in enumerate(samples) if groups.of(s) and s in allowed]
        if not columns or not values:
            continue
        totals = {i: sum(v[i] for v in values.values()) for i in columns}
        ordered = groups.sort([samples[i] for i in columns])
        rows = []
        for feature, vector in values.items():
            percent = {samples[i]: (vector[i] / totals[i] * 100 if totals[i] else 0.0) for i in columns}
            entry = {"feature": feature, "description": descriptions.get(feature, ""),
                     "overall_mean_percent": mean(list(percent.values())), "groups": {}}
            for group in groups.order:
                members = [s for s in ordered if groups.of(s) == group]
                entry["groups"][group] = {"mean_percent": mean([percent[s] for s in members]), "n": len(members)}
            rows.append(entry)
        rows.sort(key=lambda item: item["overall_mean_percent"], reverse=True)
        sections.append({"table": name, "label": label, "evidence": evidence,
                         "evidence_label": EVIDENCE_LABELS[evidence], "samples": ordered,
                         "features_total": len(values), "top": rows[:25], "all": rows,
                         "differences": largest_differences(rows, groups.order, 0.01)})
    return sections


# --------------------------------------------------------------- outputs ---

def write_tsvs(output: Path, groups: Groups, summary: dict) -> None:
    with (output / "sample_groups.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample_id", "group", "group_order"])
        for sample in summary["sample_order"]:
            writer.writerow([sample, summary["sample_groups"][sample], groups.order.index(summary["sample_groups"][sample]) + 1])
    s16 = summary["sixteen_s"]
    if s16.get("status") == "AVAILABLE":
        with (output / "group_16s_genus.tsv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["genus", *[f"{g}_mean_percent" for g in groups.order], *[f"{g}_prevalence" for g in groups.order]])
            for row in s16["genus"]:
                writer.writerow([row["taxon"], *[f"{row['groups'][g]['mean_percent']:.4f}" for g in groups.order],
                                 *[f"{row['groups'][g]['prevalence']}/{row['groups'][g]['n']}" for g in groups.order]])
        gmrepo = s16.get("gmrepo") or {}
        if gmrepo.get("status") == "AVAILABLE":
            with (output / "gmrepo_marker_comparison.tsv").open("w", newline="", encoding="utf-8") as handle:
                rows = gmrepo_sheet(gmrepo)[0]["rows"]
                csv.writer(handle, delimiter="\t").writerows([["" if v is None else v for v in row] for row in rows])
    target = summary["target_species"]
    if target.get("status") == "AVAILABLE":
        with (output / "group_target_species.tsv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["species", *[f"{g}_detected" for g in groups.order], *[f"{g}_mean_percent" for g in groups.order]])
            for row in target["species"]:
                writer.writerow([row["species"], *[f"{row['groups'][g]['detected']}/{row['groups'][g]['n']}" for g in groups.order],
                                 *[f"{row['groups'][g]['mean_percent']:.4f}" for g in groups.order]])
    for section in summary["functions"]:
        stem = section["table"].replace(".tsv", "")
        with (output / f"group_function_{stem}.tsv").open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["feature_id", "description", *[f"{g}_mean_percent" for g in groups.order], "evidence"])
            for row in section["top"]:
                writer.writerow([row["feature"], row["description"], *[f"{row['groups'][g]['mean_percent']:.5f}" for g in groups.order], section["evidence_label"]])


FUNCTION_SHEET_NAMES = {
    "metacyc_pathway_abundance_annotated.tsv": "16S MetaCyc", "ko_abundance_annotated.tsv": "16S KO",
    "ec_abundance_annotated.tsv": "16S EC", "metacyc_potential.tsv": "Target MetaCyc", "ko_potential.tsv": "Target KO",
    "ec_potential.tsv": "Target EC", "metabolite_potential.tsv": "Target metabolites",
}


def _r(value: float, digits: int = 6) -> float:
    return round(float(value), digits)


def workbook_sheets(summary: dict, groups: Groups) -> list[dict]:
    """Every group result as spreadsheet sheets with numeric cells."""
    order = groups.order
    s16, target = summary["sixteen_s"], summary["target_species"]
    s16_ok, target_ok = s16.get("status") == "AVAILABLE", target.get("status") == "AVAILABLE"
    about = [
        ["AntraDrishti study-group results", ""],
        ["Group column", groups.column],
        ["Groups (samples)", "; ".join(f'{g["name"]} ({g["samples"]})' for g in summary["groups"])],
        ["Nature of results", "Descriptive group summaries: means, prevalence and between-group gaps. Not inferential tests."],
        ["Research use only", "Not a diagnosis, an individual risk estimate or a clinical result."],
    ]
    if s16_ok:
        about += [["16S minimum reads", s16["min_reads"]], ["16S rarefaction depth (alpha diversity)", s16["rarefaction_depth"]],
                  ["16S libraries left out (low depth)", ", ".join(short(s) for s in s16["excluded_low_depth"]) or "none"]]
    if target_ok:
        about += [["Target minimum panel reads", target["min_panel_reads"]],
                  ["Target libraries not assessable", ", ".join(short(s) for s in target["not_assessable"]) or "none"],
                  ["Target panel labels without a reference sequence", ", ".join(target["labels_without_reference"]) or "none"],
                  ["Target read support", "Read support is not a clinical detection call; absence in a low-depth library is not evidence of absence."]]
    if summary["functions"]:
        about += [["Predicted functions", EVIDENCE_LABELS["predicted"]], ["Target functions", EVIDENCE_LABELS["target"]]]
    sheets = [{"name": "About", "rows": about, "header_rows": 1}]

    by_sample: dict[str, dict[str, str]] = {}
    for library in s16.get("samples", []):
        by_sample.setdefault(clean_library(library), {})["16s"] = library
    for library in target.get("samples", []):
        by_sample.setdefault(clean_library(library), {})["target"] = library
    sample_rows = [["sample_id", "group", "group_order", "16S library", "16S reads", "16S included",
                    "Target library", "Target panel reads", "Target assessable"]]
    for sample in summary["sample_order"]:
        group = summary["sample_groups"][sample]
        lib16, libt = by_sample.get(sample, {}).get("16s"), by_sample.get(sample, {}).get("target")
        sample_rows.append([sample, group, order.index(group) + 1 if group in order else None,
                            lib16, s16.get("depth", {}).get(lib16) if lib16 else None,
                            (lib16 in s16.get("included", [])) if lib16 else None,
                            libt, _r(target.get("panel_reads", {}).get(libt, 0), 0) if libt else None,
                            (libt in target.get("assessable", [])) if libt else None])
    sheets.append({"name": "Sample groups", "rows": sample_rows})

    def taxon_rows(rows: list[dict], name: str) -> list[list]:
        out = [[name, "overall mean %", *[f"{g} mean %" for g in order], *[f"{g} samples with taxon" for g in order], *[f"{g} n" for g in order]]]
        for row in rows:
            out.append([row["taxon"], _r(row["overall_mean_percent"]), *[_r(row["groups"][g]["mean_percent"]) for g in order],
                        *[row["groups"][g]["prevalence"] for g in order], *[row["groups"][g]["n"] for g in order]])
        return out

    def gap_rows(rows: list[dict], name: str, label=lambda row: [row.get("taxon", "")]) -> list[list]:
        out = [[*name, "higher in", "lower in", "highest/lowest mean (x)", *[f"{g} mean %" for g in order]]]
        for row in rows:
            out.append([*label(row), row["higher_in"], row["lower_in"], _r(2 ** row["log2_fold"], 3),
                        *[_r(row["groups"][g]["mean_percent"]) for g in order]])
        return out

    if s16_ok:
        included = s16["included"]
        alpha_rows = [["group", "samples", "observed ASVs median", "observed Q1", "observed Q3", "Shannon median", "Shannon Q1", "Shannon Q3"]]
        for g in order:
            obs, sha = s16["alpha_groups"][g]["observed_features"], s16["alpha_groups"][g]["shannon"]
            alpha_rows.append([g, obs["n"], _r(obs["median"], 2), _r(obs["q1"], 2), _r(obs["q3"], 2), _r(sha["median"], 4), _r(sha["q1"], 4), _r(sha["q3"], 4)])
        sheets.append({"name": "16S alpha by group", "rows": alpha_rows})
        sheets.append({"name": "16S alpha by sample", "rows": [["library", "group", "reads", f"observed ASVs (rarefied to {s16['rarefaction_depth']})", "Shannon"]] + [
            [s, groups.of(s), s16["depth"][s], s16["alpha"][s]["observed_features"], _r(s16["alpha"][s]["shannon"], 4)]
            for s in included if s in s16["alpha"]]})
        sheets.append({"name": "16S phylum by group", "rows": taxon_rows(s16["phylum"], "phylum")})
        sheets.append({"name": "16S genus by group", "rows": taxon_rows(s16.get("genus_all", s16["genus"]), "genus")})
        top = s16["genus"]
        sheets.append({"name": "16S genus by sample", "header_rows": 2, "rows":
                       [["genus (top 20) / library", *[short(s) for s in included]], ["group", *[groups.of(s) for s in included]]]
                       + [[row["taxon"], *[_r(row["sample_percent"].get(s, 0.0)) for s in included]] for row in top]})
        sheets.append({"name": "16S genus differences", "rows": gap_rows(s16.get("genus_differences", []), ["genus"])})
        sheets += gmrepo_sheet(s16.get("gmrepo") or {})
    if target_ok:
        species = target["species"]
        sheets.append({"name": "Target by group", "rows":
                       [["species", *[f"{g} libraries with reads" for g in order], *[f"{g} assessable libraries" for g in order], *[f"{g} mean %" for g in order]]]
                       + [[row["species"], *[row["groups"][g]["detected"] for g in order], *[row["groups"][g]["n"] for g in order],
                           *[_r(row["groups"][g]["mean_percent"]) for g in order]] for row in species]})
        assessable = target["assessable"]
        sheets.append({"name": "Target % by sample", "header_rows": 2, "rows":
                       [["species / library", *[short(s) for s in assessable]], ["group", *[groups.of(s) for s in assessable]]]
                       + [[row["species"], *[_r(row["sample_percent"][s]) for s in assessable]] for row in species]})
        libraries = target["samples"]
        sheets.append({"name": "Target reads by sample", "header_rows": 3, "rows":
                       [["species / library", *[short(s) for s in libraries]], ["group", *[groups.of(s) for s in libraries]],
                        ["assessable", *[s in assessable for s in libraries]]]
                       + [[row["species"], *[_r(row["sample_reads"][s], 0) for s in libraries]] for row in species]})
    for section in summary["functions"]:
        short_name = FUNCTION_SHEET_NAMES.get(section["table"], section["label"])
        describe = lambda row: [row["feature"], row["description"]]
        sheets.append({"name": f"{short_name} by group", "rows":
                       [["feature_id", "description", "overall mean %", *[f"{g} mean %" for g in order], *[f"{g} n" for g in order], "evidence"]]
                       + [[row["feature"], row["description"], _r(row["overall_mean_percent"], 7), *[_r(row["groups"][g]["mean_percent"], 7) for g in order],
                           *[row["groups"][g]["n"] for g in order], section["evidence_label"]] for row in section.get("all", section["top"])]})
        if section.get("differences"):
            sheets.append({"name": f"{short_name} differences", "rows": gap_rows(section["differences"], ["feature_id", "description"], describe)})
    return sheets


def esc(value: object) -> str:
    return html.escape(str(value))


def short(sample: str) -> str:
    return clean_library(sample)


def heat_alpha(value: float, maximum: float) -> float:
    return 0.04 if value <= 0 or maximum <= 0 else min(0.9, 0.12 + (value / maximum) ** 0.5 * 0.75)


def heat(value: float, maximum: float, color: str = "13,91,72") -> str:
    alpha = heat_alpha(value, maximum)
    text = "#fff" if alpha > 0.55 else "inherit"
    return f'style="background:rgba({color},{alpha:.3f});color:{text}"'


SCALE_STEPS = (0.0, 0.02, 0.1, 0.25, 0.5, 0.75, 1.0)


def scale_label(value: float) -> str:
    if value <= 0:
        return "0%"
    digits = 0 if value >= 10 else 1 if value >= 1 else 2 if value >= 0.1 else 3
    return f"{value:.{digits}f}%"


def heat_scale(maximum: float, color: str, what: str) -> str:
    """Colour key for a heat-coloured table: swatches from 0 to the table maximum."""
    swatches = "".join(
        f'<span><i style="background:rgba({color},{heat_alpha(step * maximum, maximum):.3f})"></i>{scale_label(step * maximum)}</span>'
        for step in SCALE_STEPS)
    return f'<div class="heat-scale"><strong>Colour scale</strong><em>{esc(what)}</em>{swatches}</div>'


def svg_scale(x: float, y: float, maximum: float, color: str, title: str) -> str:
    """The same colour key drawn inside an exported SVG figure."""
    parts = [f'<text x="{x}" y="{y - 6}" class="label" style="font-weight:bold">{esc(title)}</text>']
    for index, step in enumerate(SCALE_STEPS):
        sx = x + index * 52
        parts.append(f'<rect x="{sx}" y="{y}" width="50" height="12" fill="rgb({color})" fill-opacity="{heat_alpha(step * maximum, maximum):.3f}" stroke="#dfe6e3" stroke-width=".5"/>'
                     f'<text x="{sx + 25}" y="{y + 25}" class="label" text-anchor="middle">{scale_label(step * maximum)}</text>')
    return "".join(parts)


def group_header(groups: Groups) -> str:
    return "".join(f'<th><span class="dot" style="background:{groups.color(g)}"></span>{esc(g)}</th>' for g in groups.order)


def stacked_bars(columns: list[tuple[str, str, dict[str, float]]], taxa: list[str], groups: Groups, title: str) -> str:
    """columns: (label, group, {taxon: percent}); draws 100% stacked bars."""
    if not columns:
        return ""
    width_each = 34 if len(columns) > 8 else 70
    height, top, left = 220, 22, 34
    bars_width = left + len(columns) * width_each + 10
    names = list(taxa) + ["Other"]
    # Keep the legend inside the figure so downloaded images are complete.
    beside = bars_width < 560
    if beside:
        legend_x, legend_y, per_row = bars_width + 24, top, 1
        width = legend_x + 330
        total_height = max(height + 90, legend_y + len(names) * 17 + 10)
    else:
        legend_x, legend_y, per_row = left, height + 100, max(1, (bars_width - left) // 300)
        width = bars_width
        total_height = legend_y + math.ceil(len(names) / per_row) * 17 + 8
    parts = [f'<svg viewBox="0 0 {width} {total_height}" role="img" aria-label="{esc(title)}" class="bars" data-export-name="{esc(title)}" '
             f'style="max-width:{max(width * 1.3, 320):.0f}px">']
    for index, name in enumerate(names):
        lx = legend_x + (index % per_row) * 300
        ly = legend_y + (index // per_row) * 17
        fill = TAXON_COLORS[index] if name != "Other" else TAXON_COLORS[-1]
        shown = name if len(name) <= 52 else name[:51] + "…"
        parts.append(f'<rect x="{lx}" y="{ly}" width="11" height="11" fill="{fill}"/><text x="{lx + 16}" y="{ly + 10}" class="label legend-text">{esc(shown)}<title>{esc(name)}</title></text>')
    for tick in (0, 50, 100):
        y = top + height - tick / 100 * height
        parts.append(f'<line x1="{left}" x2="{bars_width}" y1="{y:.1f}" y2="{y:.1f}" class="grid"/><text x="{left - 4}" y="{y + 4:.1f}" class="tick" text-anchor="end">{tick}%</text>')
    previous_group = None
    for index, (label, group, values) in enumerate(columns):
        x = left + index * width_each + 3
        y = top + height
        stack = [(taxon, values.get(taxon, 0.0)) for taxon in taxa]
        other = max(0.0, 100.0 - sum(v for _, v in stack))
        for position, (taxon, value) in enumerate(stack + [("Other", other)]):
            h = value / 100 * height
            y -= h
            color = TAXON_COLORS[position] if taxon != "Other" else TAXON_COLORS[-1]
            parts.append(f'<rect x="{x}" y="{y:.2f}" width="{width_each - 6}" height="{h:.2f}" fill="{color}"><title>{esc(label)} · {esc(taxon)}: {value:.2f}%</title></rect>')
        cx = x + (width_each - 6) / 2
        parts.append(f'<rect x="{x}" y="{top + height + 3}" width="{width_each - 6}" height="5" fill="{groups.color(group)}"/>')
        parts.append(f'<text x="{cx:.1f}" y="{top + height + 14}" class="label" transform="rotate(60 {cx:.1f} {top + height + 14})">{esc(label)}</text>')
        if previous_group is not None and group != previous_group:
            parts.append(f'<line x1="{x - 3}" x2="{x - 3}" y1="{top - 6}" y2="{top + height + 8}" class="divider"/>')
        previous_group = group
    parts.append("</svg>")
    return f'<div class="figure">{"".join(parts)}</div>'


def sample_heatmap(rows: list[dict], samples: list[str], groups: Groups, peak: float, color: str, title: str) -> str:
    """Per-sample heatmap as SVG (exportable), grouped columns, with its colour scale."""
    if not rows or not samples:
        return ""
    cell, left, top = 17, 230, 44
    grid_w, grid_h = cell * len(samples), cell * len(rows)
    label_bottom = top + grid_h + 78
    width = max(left + grid_w + 24, left + len(SCALE_STEPS) * 52 + 24)
    height = label_bottom + 50
    parts = [f'<svg viewBox="0 0 {width} {height}" role="img" aria-label="{esc(title)}" class="heatmap" data-export-name="{esc(title)}" '
             f'style="max-width:{width * 1.25:.0f}px">']
    from gmp_group_bands import runs, svg_bands
    sample_groups = [groups.of(s) or "No group" for s in samples]
    parts.append(svg_bands([(g, left + a * cell, left + (b + 1) * cell - 1) for g, a, b in runs(sample_groups)],
                           {g: groups.color(g) for g in groups.order}, top - 22,
                           counts={g: sample_groups.count(g) for g in set(sample_groups)}))
    for r, row in enumerate(rows):
        y = top + r * cell
        parts.append(f'<text x="{left - 6}" y="{y + 12}" class="label" text-anchor="end" style="font-style:italic">{esc(row["species"][:38])}</text>')
        for c, sample in enumerate(samples):
            value = row["sample_percent"][sample]
            parts.append(f'<rect x="{left + c * cell}" y="{y}" width="{cell - 1}" height="{cell - 1}" fill="rgb({color})" '
                         f'fill-opacity="{heat_alpha(value, peak):.3f}"><title>{esc(row["species"])} · {esc(short(sample))}: '
                         f'{row["sample_reads"][sample]:,.0f} reads, {value:.4f}%</title></rect>')
    previous = None
    for c, sample in enumerate(samples):
        cx = left + c * cell + cell / 2
        parts.append(f'<text x="{cx:.1f}" y="{top + grid_h + 8}" class="label" transform="rotate(60 {cx:.1f} {top + grid_h + 8})">{esc(short(sample))}</text>')
        if previous is not None and groups.of(sample) != previous:
            parts.append(f'<line x1="{left + c * cell - .5}" x2="{left + c * cell - .5}" y1="{top - 8}" y2="{top + grid_h}" class="divider"/>')
        previous = groups.of(sample)
    parts.append(svg_scale(left, label_bottom + 12, peak, color, "Colour scale: within-library abundance (%)"))
    parts.append("</svg>")
    return f'<div class="figure">{"".join(parts)}</div>'


def difference_table(rows: list[dict], groups: Groups, name: str, color: str, digits: int, describe=None, export: str = "") -> str:
    if not rows:
        return ""
    order = groups.order
    peak = max((row["groups"][g]["mean_percent"] for row in rows for g in order), default=1)
    body = "".join(
        f'<tr><th>{describe(row) if describe else esc(row.get("taxon", ""))}</th>' + "".join(
            f'<td {heat(row["groups"][g]["mean_percent"], peak, color)}>{row["groups"][g]["mean_percent"]:.{digits}f}%'
            + (f'<small>{row["groups"][g]["prevalence"]}/{row["groups"][g]["n"]}</small>' if "prevalence" in row["groups"][g] else "")
            + '</td>' for g in order)
        + f'<td><span class="dot" style="background:{groups.color(row["higher_in"])}"></span>{esc(row["higher_in"])} vs {esc(row["lower_in"])}'
        f'<small>{2 ** row["log2_fold"]:.1f}&times; higher</small></td></tr>' for row in rows)
    return (f'<div class="table-wrap"><table data-export-name="{esc(export or "largest group differences")}"><thead><tr><th>{name}</th>{group_header(groups)}<th>Largest gap</th></tr></thead>'
            f'<tbody>{body}</tbody></table></div>{heat_scale(peak, color, "group mean abundance")}<p class="note">Ranked by the ratio of the highest to the lowest group mean. '
            'This is a descriptive ranking to guide review, not a statistical test: confirm any difference with ANCOM-BC2 or another '
            'compositional test before reporting it.</p>')


def render(summary: dict, groups: Groups) -> dict[str, str]:
    """Return HTML pages: the full study-group page plus one page per analysis.

    The per-analysis pages (16S, Target Species, function) are embedded in the
    matching report tab, so group results sit next to the analysis they describe.
    """
    parts = render_sections(summary, groups)
    legend = "".join(
        f'<span><i class="dot" style="background:{groups.color(g["name"])}"></i>{esc(g["name"])} <b>{g["samples"]}</b></span>'
        for g in summary["groups"])
    strip = (f'<div class="group-strip"><span class="note">Study groups from <code>{esc(groups.column)}</code>:</span>{legend}</div>')
    pages = {"group_summary.html": page("Study group results", [parts[key] for key in ("groups", "sixteen_s", "target", "function") if key in parts], nav=True)}
    for key, name, title in (("sixteen_s", "group_16s.html", "16S community by study group"),
                             ("target", "group_target.html", "Target Species by study group"),
                             ("function", "group_function.html", "Functional profile by study group")):
        if key in parts:
            # Opened on its own, the page carries its group legend; embedded, the report shows it.
            pages[name] = page(title, [f'<div class="standalone-only">{strip}</div>' + parts[key]], nav=False)
    return pages


def render_sections(summary: dict, groups: Groups) -> dict[str, str]:
    order = groups.order
    group_cards = []
    for group in order:
        members = [s for s in summary["sample_order"] if summary["sample_groups"][s] == group]
        chips = "".join(f'<span class="chip">{esc(s)}</span>' for s in members)
        group_cards.append(f'<article class="group-card" style="border-top-color:{groups.color(group)}"><h3>{esc(group)}</h3><strong>{len(members)} samples</strong><div class="chips">{chips}</div></article>')
    parts = {"groups": f'<section id="groups"><h2>Study groups</h2><p class="note">Groups come from the <code>{esc(groups.column)}</code> metadata column. Every table and chart below lists samples group by group in this order. Control samples and samples without a group label are left out.</p><div class="group-grid">{"".join(group_cards)}</div></section>'}

    s16 = summary["sixteen_s"]
    if s16.get("status") == "AVAILABLE":
        genera = [row["taxon"] for row in s16["genus"][:10]]
        lookup = {row["taxon"]: row for row in s16["genus"]}
        group_columns = [(g, g, {t: lookup[t]["groups"][g]["mean_percent"] for t in genera}) for g in order]
        def taxon_table(rows: list[dict], name: str) -> str:
            peak = max((row["groups"][g]["mean_percent"] for row in rows for g in order), default=1)
            body = "".join(
                f'<tr><th>{esc(row["taxon"])}</th>' + "".join(
                    f'<td {heat(row["groups"][g]["mean_percent"], peak)}>{row["groups"][g]["mean_percent"]:.2f}%<small>{row["groups"][g]["prevalence"]}/{row["groups"][g]["n"]}</small></td>' for g in order)
                + f'<td>{esc(max(order, key=lambda g: row["groups"][g]["mean_percent"]))}</td></tr>' for row in rows)
            return (f'<div class="table-wrap"><table data-export-name="16S {esc(name.lower())} by group"><thead><tr><th>{name}</th>{group_header(groups)}<th>Highest mean in</th></tr></thead><tbody>{body}</tbody></table></div>'
                    + heat_scale(peak, "13,91,72", "group mean relative abundance"))
        alpha_rows = "".join(
            f'<tr><th>{esc(g)}</th><td>{s16["alpha_groups"][g]["observed_features"]["n"]}</td>'
            f'<td>{s16["alpha_groups"][g]["observed_features"]["median"]:.0f} <small>({s16["alpha_groups"][g]["observed_features"]["q1"]:.0f}–{s16["alpha_groups"][g]["observed_features"]["q3"]:.0f})</small></td>'
            f'<td>{s16["alpha_groups"][g]["shannon"]["median"]:.2f} <small>({s16["alpha_groups"][g]["shannon"]["q1"]:.2f}–{s16["alpha_groups"][g]["shannon"]["q3"]:.2f})</small></td></tr>' for g in order)
        excluded = ", ".join(f'{short(s)} ({s16["depth"][s]:,} reads)' for s in s16["excluded_low_depth"]) or "none"
        parts["sixteen_s"] = (f'''<section id="sixteen-s"><h2>16S community by group</h2>
        <div class="callout"><strong>Samples left out for low depth (&lt; {s16["min_reads"]:,} reads):</strong> {esc(excluded)}</div>
        <h3>Mean genus composition per group</h3>{stacked_bars(group_columns, genera, groups, "Mean genus composition per group")}
        <p class="note">Per-sample composition at every rank, ordered and colour-coded by group, is in the Taxonomic composition explorer.</p>
        <h3>Alpha diversity per group</h3><p class="note">Every included sample was rarefied to {s16["rarefaction_depth"]:,} reads (fixed seed) before counting observed ASVs and Shannon diversity. Median (interquartile range).</p>
        <div class="table-wrap"><table data-export-name="16S alpha diversity by group"><thead><tr><th>Group</th><th>Samples</th><th>Observed ASVs</th><th>Shannon</th></tr></thead><tbody>{alpha_rows}</tbody></table></div>
        <h3>Phyla</h3>{taxon_table(s16["phylum"], "Phylum")}
        <h3>Top 20 genera</h3>{taxon_table(s16["genus"], "Genus")}
        <h3>Genera with the largest differences between groups</h3>{difference_table(s16.get("genus_differences", []), groups, "Genus (mean &ge; 0.1%)", "13,91,72", 2, export="16S genera largest group differences")}
        <p class="note">Cells show the group mean relative abundance; the small number is how many samples in the group contain that taxon. These are descriptive summaries. Formal group tests (PERMANOVA, dispersion, ANCOM-BC2 when enabled) are reported in the Diversity and Differential abundance views.</p></section>'''
                              + gmrepo_html(s16.get("gmrepo") or {"status": "NOT_ENABLED"}))

    target = summary["target_species"]
    if target.get("status") == "AVAILABLE":
        species = target["species"]
        peak = max((row["groups"][g]["mean_percent"] for row in species for g in order), default=1)
        body = "".join(
            f'<tr><th><em>{esc(row["species"])}</em></th>' + "".join(
                f'<td {heat(row["groups"][g]["mean_percent"], peak, "59,91,165")}>{row["groups"][g]["detected"]}/{row["groups"][g]["n"]}<small>{row["groups"][g]["mean_percent"]:.3f}%</small></td>' for g in order) + "</tr>"
            for row in species)
        samples = target["assessable"]
        sample_peak = max((row["sample_percent"][s] for row in species[:25] for s in samples), default=1)
        not_assessable = ", ".join(f'{short(s)} ({target["panel_reads"][s]:,.0f} panel reads)' for s in target["not_assessable"]) or "none"
        no_reference = ", ".join(target["labels_without_reference"]) or "none"
        parts["target"] = (f'''<section id="target"><h2>Target Species by group</h2>
        <div class="callout"><strong>Not assessable (&lt; {target["min_panel_reads"]:,} panel reads), left out of every denominator:</strong> {esc(not_assessable)}.<br>
        <strong>Panel labels without a reference sequence (cannot be detected in any sample):</strong> {esc(no_reference)}.</div>
        <div class="table-wrap"><table data-export-name="Target Species by group"><thead><tr><th>Species with read support</th>{group_header(groups)}</tr></thead><tbody>{body}</tbody></table></div>
        {heat_scale(peak, "59,91,165", "group mean within-library abundance")}
        <p class="note">Each cell: libraries with reads / assessable libraries in the group, then the group mean within-library abundance. Read support is not a clinical detection call, and absence in a low-depth library is not evidence of absence.</p>
        <h3>Per-sample heatmap, grouped (top 25 species)</h3>
        {sample_heatmap(species[:25], samples, groups, sample_peak, "59,91,165", "Target Species per-sample heatmap by study group")}
        <p class="note">Only assessable libraries are shown. Hover a cell for read count and abundance.</p></section>''')

    function_parts = []
    for section in summary["functions"]:
        rows = section["top"]
        peak = max((row["groups"][g]["mean_percent"] for row in rows for g in order), default=1)
        body = "".join(
            f'<tr><th>{esc(row["description"] or row["feature"])}<small>{esc(row["feature"])}</small></th>' + "".join(
                f'<td {heat(row["groups"][g]["mean_percent"], peak, "138,79,163")}>{row["groups"][g]["mean_percent"]:.3f}%</td>' for g in order) + "</tr>"
            for row in rows)
        n = ", ".join(f'{g}: {sum(groups.of(s) == g for s in section["samples"])}' for g in order)
        describe = lambda row: f'{esc(row["description"] or row["feature"])}<small>{esc(row["feature"])}</small>'
        function_parts.append(f'''<h3>{esc(section["label"])}</h3><p class="badge-line">{esc(section["evidence_label"])}</p>
        <p class="note">Samples per group: {esc(n)}.</p>
        <h4>Largest differences between groups (features with mean &ge; 0.01%)</h4>{difference_table(section.get("differences", []), groups, "Feature", "138,79,163", 3, describe, export=section["label"] + " largest group differences")}
        <h4>Most abundant features (top 25 of {section["features_total"]:,}; all features are in the Excel workbook)</h4>
        <div class="table-wrap"><table data-export-name="{esc(section["label"])} top features by group"><thead><tr><th>Feature</th>{group_header(groups)}</tr></thead><tbody>{body}</tbody></table></div>
        {heat_scale(peak, "138,79,163", "group mean share of the profile")}''')
    if function_parts:
        parts["function"] = f'<section id="function"><h2>Functional profile by group</h2>{"".join(function_parts)}<p class="note">Values are each feature\'s share of the sample total, averaged within the group. Low-depth libraries are left out, as in the 16S and Target Species group views.</p></section>'
    return parts


def page(title: str, sections: list[str], nav: bool) -> str:
    nav_html = ""
    if nav:
        links = "".join(f'<a href="#{anchor}">{label}</a>' for anchor, label in (("groups", "Groups"), ("sixteen-s", "16S"), ("target", "Target Species"), ("function", "Function"))
                        if f'id="{anchor}"' in "".join(sections))
        nav_html = f"<nav>{links}</nav>"
    # Embedded per-analysis pages sit under the report tab's own heading.
    heading = f"<h1>{esc(title)}</h1>" if nav else ""
    return f'''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{esc(title)}</title>
<style>
:root{{--ink:#17231f;--muted:#5d6b66;--line:#dfe6e3;--wash:#f6f8f7}}*{{box-sizing:border-box}}
body{{margin:0;color:var(--ink);font:14px/1.45 Arial,Helvetica,sans-serif;background:#fff}}
header{{padding:1rem 1.25rem;border-bottom:1px solid var(--line)}}h1{{margin:0;font:600 1.35rem Georgia,serif}}
nav{{display:flex;gap:.5rem;padding:.6rem 1.25rem;border-bottom:1px solid var(--line);position:sticky;top:0;background:#fff;z-index:2}}
nav a{{padding:.3rem .7rem;border:1px solid var(--line);border-radius:999px;color:var(--ink);text-decoration:none}}
section{{padding:1rem 1.25rem;border-bottom:1px solid var(--line)}}h2{{font:600 1.15rem Georgia,serif;margin:.2rem 0 .6rem}}h3{{font-size:.95rem;margin:1.1rem 0 .4rem}}h4{{font-size:.85rem;margin:.9rem 0 .3rem;color:var(--muted)}}
.note{{color:var(--muted);font-size:.82rem}}.callout{{background:#fff9ed;border-left:4px solid #c99a2e;padding:.6rem .8rem;font-size:.85rem}}
.guard{{margin:.5rem 0 0;color:var(--muted);font-size:.82rem}}.badge-line{{display:inline-block;background:#f3ecf7;color:#5e2f78;border-radius:6px;padding:.2rem .5rem;font-size:.78rem}}
.group-grid{{display:grid;grid-template-columns:repeat(auto-fit,minmax(220px,1fr));gap:.75rem}}
.group-card{{border:1px solid var(--line);border-top:5px solid;border-radius:8px;padding:.7rem}}.group-card h3{{margin:0 0 .2rem}}
.gmrepo-detail{{border:1px solid var(--line);border-radius:6px;padding:.5rem .7rem;margin:.7rem 0}}.gmrepo-detail>summary{{cursor:pointer}}
.chips{{display:flex;flex-wrap:wrap;gap:.25rem;margin-top:.45rem}}.chip{{background:var(--wash);border:1px solid var(--line);border-radius:4px;padding:.05rem .35rem;font-size:.75rem}}
.table-wrap{{overflow:auto;max-width:100%}}table{{border-collapse:collapse;font-size:.82rem}}
th,td{{padding:.35rem .5rem;border-bottom:1px solid var(--line);text-align:left;white-space:nowrap}}td small,th small{{display:block;color:inherit;opacity:.75;font-size:.7rem}}
.sample-heat td{{min-width:18px;height:18px;padding:0;border:1px solid #fff}}.vertical{{writing-mode:vertical-rl;transform:rotate(180deg);font-weight:normal;font-size:.72rem}}
.dot{{display:inline-block;width:.65rem;height:.65rem;border-radius:50%;margin-right:.3rem}}
svg.bars{{width:100%;max-width:1100px;height:auto}}.grid{{stroke:#e5ebe8}}.tick,.label{{font-size:9px;fill:#5d6b66}}.divider{{stroke:#17231f;stroke-dasharray:3 2}}
.legend{{display:flex;flex-wrap:wrap;gap:.6rem;font-size:.75rem;margin:.3rem 0}}.legend i{{display:inline-block;width:.7rem;height:.7rem;margin-right:.25rem;vertical-align:-1px}}
.group-strip{{display:flex;flex-wrap:wrap;align-items:center;gap:.9rem;padding:.2rem 0 .7rem;font-size:.85rem}}
.embedded .standalone-only,.embedded header{{display:none}}
svg.heatmap{{width:100%;height:auto}}.legend-text{{font-size:10px;fill:#17231f}}.figure{{overflow:auto;margin:.2rem 0 .6rem}}
.heat-scale{{display:flex;flex-wrap:wrap;align-items:center;gap:.25rem .55rem;margin:.35rem 0 .2rem;font-size:.74rem;color:var(--muted)}}
.heat-scale em{{font-style:normal;margin-right:.2rem}}.heat-scale span{{display:inline-flex;align-items:center;gap:.2rem}}
.heat-scale i{{display:inline-block;width:1.6rem;height:.75rem;border:1px solid var(--line)}}
.toolbar-row{{padding:.6rem 1.25rem;border-bottom:1px solid var(--line)}}
{EXPORT_CSS}
</style><script>if(window.self!==window.top)document.documentElement.classList.add('embedded');</script></head><body><header>{heading}
<p class="guard">Descriptive summaries by study group for research use only. They do not diagnose, predict individual risk or establish causality. Predicted and reference-inferred functions are not measured.</p></header>
<div class="toolbar-row page-tools"><strong>Download</strong><a href="group_summary.xlsx" download>Excel workbook (every group table)</a><button type="button" data-print-page>Save this page as PDF</button><span>Each figure and table below also has its own download buttons.</span></div>
{nav_html}{"".join(sections)}<script>{EXPORT_SCRIPT}</script></body></html>'''


def split_groups(value: str | list[str]) -> list[str]:
    items = value if isinstance(value, list) else str(value or "").split(",")
    return [item.strip() for item in items if str(item).strip()]


def gmrepo_section(sixteen_s: dict, groups: Groups, markers_path: Path | None, group1: str,
                   group2: str | list[str], permutations: int, seed: int) -> dict:
    """GMrepo marker comparisons for the 16S genera (one reference group against each chosen group),
    or a reason they were not run."""
    if not markers_path:
        return {"status": "NOT_ENABLED"}
    if sixteen_s.get("status") != "AVAILABLE":
        return {"status": "NOT_AVAILABLE", "reason": "16S genus profiles are not available"}
    import gmp_gmrepo
    canonical = {g.lower(): g for g in groups.order}
    g1 = canonical.get(group1.strip().lower())
    wanted = split_groups(group2)
    resolved = [canonical.get(g.lower()) for g in wanted]
    missing = [w for w, r in zip(wanted, resolved) if not r]
    targets = list(dict.fromkeys(r for r in resolved if r and r != g1))
    if not g1 or missing or not targets:
        problem = (f"'{group1}' is not a study group" if not g1 else
                   f"not study groups: {', '.join(missing)}" if missing else "choose at least one group to compare")
        return {"status": "NOT_AVAILABLE", "reason":
                f"Match the GMrepo phenotypes to study groups ({problem}). Groups in this run: {', '.join(groups.order)}."}
    markers = gmp_gmrepo.load_markers(markers_path)
    return gmp_gmrepo.compare_many(markers, sixteen_s["genus_all"], sixteen_s["included"], groups.of, g1, targets,
                                   permutations=permutations, seed=seed)


def _comparisons(section: dict) -> list[dict]:
    """Comparisons in a GMrepo section; older single-comparison summaries are one comparison."""
    if section.get("status") != "AVAILABLE":
        return []
    return section.get("comparisons") or ([section] if "comparison" in section else [])


def gmrepo_sheet(section: dict) -> list[dict]:
    comparisons = _comparisons(section)
    if not comparisons:
        return []
    rows = [["Study comparison", "GMrepo genus", "NCBI taxon ID", "GMrepo: enriched in", "GMrepo LDA by project", "Verdict",
             "Match to study taxa", "Study taxa", "Reference group mean %", "Compared group mean %",
             "Reference samples with genus", "Compared samples with genus", "log2 (compared/reference)",
             "Higher in (this study)", "p (permutation)", "q (BH)"]]
    novel = [["Study comparison", "Genus (significant in this study, not a GMrepo marker)", "Reference group mean %",
              "Compared group mean %", "log2 (compared/reference)", "Higher in", "p", "q"]]
    for c in comparisons:
        label = f'{c["group2"]} vs {c["group1"]}'
        for r in c["comparison"]:
            rows.append([label, r["gmrepo_genus"], r["ncbi_taxon_id"], r["gmrepo_enriched_in"], r["gmrepo_lda"], r["verdict"],
                         r["match"], r["study_taxa"], _num(r["mean1"]), _num(r["mean2"]), r["prevalence1"], r["prevalence2"],
                         _num(r["log2_ratio"], 4), r["study_higher_in"], _num(r["p_value"], 4), _num(r["q_value"], 4)])
        for r in c["study_only_significant"]:
            novel.append([label, r["taxon"], _num(r["mean1"]), _num(r["mean2"]), _num(r["log2_ratio"], 4), r["higher_in"],
                          _num(r["p_value"], 4), _num(r["q_value"], 4)])
    first = comparisons[0]
    snap = first["snapshot"]
    matched = "; ".join(f'{c["term2"]} = {c["group2"]} (n={c["n2"]})' for c in comparisons)
    about = [["GMrepo comparison", f'{first["term1"]} vs {first["term2"]}'],
             ["Reference group", f'{first["term1"]} = {first["group1"]} (n={first["n1"]})'],
             ["Compared groups", matched],
             ["Source", snap.get("comparison_url")], ["Fetched (UTC)", snap.get("fetched_at_utc")],
             ["Snapshot SHA-256", snap.get("sha256")], ["Cite", snap.get("citation")], ["Terms", snap.get("terms")],
             ["Test", f'Two-sided permutation test on genus relative abundance, {first["permutations"]} permutations, seed {first["seed"]}; '
                      f'Benjamini-Hochberg within each comparison over all genera tested'],
             ["Caveat", first["caveat"]]]
    return [{"name": "GMrepo comparison", "rows": rows},
            {"name": "Study-only differences", "rows": novel},
            {"name": "GMrepo about", "rows": [["Item", "Value"], *about]}]


def _num(value, digits: int = 6):
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return None
    return round(float(value), digits)


VERDICT_COLORS = {
    "Same direction, supported": "#0d6248", "Same direction, not significant": "#5f9e84",
    "Opposite direction, significant": "#a83a3a", "Opposite direction, not significant": "#c98a6b",
    "GMrepo projects disagree": "#8a6d1f", "Not detected in this study": "#7b8784",
    "No difference in this study": "#7b8784", "Too few samples to test": "#7b8784",
}


def gmrepo_html(section: dict) -> str:
    if section.get("status") == "NOT_ENABLED":
        return ""
    if section.get("status") != "AVAILABLE":
        return (f'<section id="gmrepo"><h2>Comparison with GMrepo disease markers</h2>'
                f'<div class="callout">Not run: {esc(section.get("reason", ""))}</div></section>')
    comparisons = _comparisons(section)
    first = comparisons[0]
    t1, t2, g1 = first["term1"], first["term2"], first["group1"]
    snap = first["snapshot"]
    projects = ", ".join(f'{p.get("project_id")} ({p.get("markers")} markers)' for p in snap.get("projects") or [])

    def color(verdict: str) -> str:
        return VERDICT_COLORS.get(verdict.split(" (q")[0], "#333")

    def short(verdict: str) -> str:
        return {"Same direction, not significant": "Same, n.s.", "Opposite direction, not significant": "Opposite, n.s.",
                "Opposite direction, significant": "Opposite, q<0.05", "GMrepo projects disagree": "GMrepo mixed",
                "Not detected in this study": "Not detected", "No difference in this study": "No difference",
                "Too few samples to test": "Too few samples"}.get(verdict, "Same, q<0.05" if verdict.startswith("Same direction, supported") else verdict)

    head = "".join(f"<th>{esc(c['group2'])} vs {esc(g1)}<small>n={c['n2']} vs {c['n1']}</small></th>" for c in comparisons)
    by_genus = [{r["gmrepo_genus"]: r for r in c["comparison"]} for c in comparisons]
    matrix = "".join(
        f'<tr><th><em>{esc(r["gmrepo_genus"])}</em></th><td>{esc(r["gmrepo_enriched_in"])}</td>'
        + "".join(f'<td><b style="color:{color(m[r["gmrepo_genus"]]["verdict"])}">{esc(short(m[r["gmrepo_genus"]]["verdict"]))}</b>'
                  f'<small>{esc(m[r["gmrepo_genus"]]["study_higher_in"] and "higher in " + m[r["gmrepo_genus"]]["study_higher_in"])}</small></td>'
                  for m in by_genus)
        + '</tr>' for r in first["comparison"])
    details = "".join(gmrepo_comparison_html(c, i == 0) for i, c in enumerate(comparisons))
    return f'''<section id="gmrepo"><h2>Comparison with GMrepo disease markers: {esc(t1)} vs {esc(t2)}</h2>
    <div class="callout"><strong>Context, not validation.</strong> {esc(first["caveat"])}</div>
    <p class="note">You matched <b>{esc(t1)} = {esc(g1)}</b> (reference) and compared it with {", ".join(f"<b>{esc(c['group2'])}</b>" for c in comparisons)} as <b>{esc(t2)}</b>.
    Each GMrepo marker genus (LEfSe, per project; LDA &lt; 0 enriched in {esc(t1)}, &gt; 0 in {esc(t2)}) is looked up among this study's 16S genera.
    Group means use libraries with at least the 16S minimum reads. Two-sided permutation test ({first["permutations"]} permutations, seed {first["seed"]}),
    Benjamini-Hochberg within each comparison. GMrepo projects: {esc(projects)}.</p>
    <h3>Overview: every GMrepo marker genus in each comparison</h3>
    <div class="table-wrap"><table data-export-name="GMrepo overview"><thead><tr><th>GMrepo marker genus</th><th>GMrepo: enriched in</th>{head}</tr></thead><tbody>{matrix}</tbody></table></div>
    {details}
    <p class="note">Source: <a href="{esc(snap.get("comparison_url") or "")}">GMrepo</a>, fetched {esc(snap.get("fetched_at_utc") or "")} (SHA-256 {esc((snap.get("sha256") or "")[:12])}…).
    Cite: {esc(snap.get("citation") or "")}. Genus names are matched by name; "similar name" rows combine SILVA group names such as
    "Clostridium sensu stricto 1" and are shown under the GMrepo genus. Names that differ between databases may be missed.</p></section>'''


def gmrepo_comparison_html(section: dict, open_: bool) -> str:
    g1, g2, t1, t2 = section["group1"], section["group2"], section["term1"], section["term2"]
    chips = "".join(f'<span class="chip" style="border-color:{VERDICT_COLORS.get(k.split(" (q")[0], "#999")}">{esc(k)}: {v}</span>'
                    for k, v in sorted(section["verdict_counts"].items(), key=lambda kv: -kv[1]))

    def fmt(value, pattern):
        return "—" if value is None or (isinstance(value, float) and math.isnan(value)) else pattern.format(value)

    body = "".join(
        f'<tr><th><em>{esc(r["gmrepo_genus"])}</em><small>{esc(r["study_taxa"] if r["match"] == "similar name" else "")}</small></th>'
        f'<td>{esc(r["gmrepo_enriched_in"])}<small>{esc(r["gmrepo_lda"])}</small></td>'
        f'<td>{fmt(r["mean1"], "{:.3f}%")}<small>{fmt(r["prevalence1"], "{}/" + str(section["n1"]))}</small></td>'
        f'<td>{fmt(r["mean2"], "{:.3f}%")}<small>{fmt(r["prevalence2"], "{}/" + str(section["n2"]))}</small></td>'
        f'<td>{esc(r["study_higher_in"] or "—")}</td><td>{fmt(r["q_value"], "{:.3f}")}</td>'
        f'<td><b style="color:{VERDICT_COLORS.get(r["verdict"].split(" (q")[0], "#333")}">{esc(r["verdict"])}</b></td></tr>'
        for r in section["comparison"])
    novel = "".join(
        f'<tr><th>{esc(r["taxon"])}</th><td>{r["mean1"]:.3f}%</td><td>{r["mean2"]:.3f}%</td><td>{esc(r["higher_in"])}</td><td>{r["q_value"]:.3f}</td></tr>'
        for r in section["study_only_significant"]) or '<tr><td colspan="5">None at q &lt; 0.05.</td></tr>'
    small = '' if section["testable"] else '<div class="callout">At least one group has fewer than 3 libraries, so no test was run.</div>'
    return f'''<details class="gmrepo-detail" {'open' if open_ else ''}><summary><b>{esc(g2)} ({esc(t2)}) vs {esc(g1)} ({esc(t1)})</b> — n={section["n2"]} vs {section["n1"]}, {section["genera_tested"]} genera tested</summary>
    {small}<div class="chips">{chips}</div>
    <div class="table-wrap"><table data-export-name="GMrepo {esc(g2)} vs {esc(g1)}"><thead><tr><th>GMrepo marker genus</th><th>GMrepo: enriched in (LDA by project)</th>
    <th>{esc(g1)} mean</th><th>{esc(g2)} mean</th><th>Higher in this study</th><th>q</th><th>Verdict</th></tr></thead><tbody>{body}</tbody></table></div>
    <h3>Genera that differ between {esc(g2)} and {esc(g1)} but are not GMrepo markers</h3>
    <div class="table-wrap"><table data-export-name="Study-only {esc(g2)} vs {esc(g1)}"><thead><tr><th>Genus</th><th>{esc(g1)} mean</th><th>{esc(g2)} mean</th><th>Higher in</th><th>q</th></tr></thead><tbody>{novel}</tbody></table></div></details>'''


def gmrepo_compact(section: dict) -> dict:
    """Small JSON summary of the GMrepo comparisons (the full tables are in the TSV and workbook)."""
    drop = {"comparison", "study_only_significant", "comparisons"}
    compact = {k: v for k, v in section.items() if k not in drop}
    if section.get("comparisons"):
        compact["comparisons"] = [{k: v for k, v in c.items() if k not in drop | {"snapshot", "caveat"}}
                                  for c in section["comparisons"]]
    return compact


PICRUST_VIEW_TABLES = (("ko", "ko_abundance_annotated.tsv"), ("ec", "ec_abundance_annotated.tsv"),
                       ("metacyc_pathway_abundance", "metacyc_pathway_abundance_annotated.tsv"))


def grouped_function_views(results: Path, groups: Groups, output: Path) -> dict[str, str]:
    """Functional profile pages with samples ordered by group under one band per group.

    Drawn here, where the metadata is available, so PICRUSt2 itself never reruns for a display change.
    """
    from gmp_function_view import render as render_function
    pages = {}
    picrust = {label: path for label, name in PICRUST_VIEW_TABLES if (path := first(results, name))}
    if "metacyc_pathway_abundance" in picrust:
        render_function("PICRUSt2", "predicted", picrust, output / "picrust2_functional_profile.html", groups)
        pages["picrust2"] = "picrust2_functional_profile.html"
    target = {}
    for path in find_files(results, "*_potential.tsv"):
        target.setdefault(path.name[: -len(".tsv")], path)
    if target:
        render_function("Target Species reference-functional potential", "predicted", target,
                        output / "target_functional_profile.html", groups)
        pages["target"] = "target_functional_profile.html"
    return pages


def run(results: Path, metadata: Path, output: Path, group_column: str, group_order: list[str] | None,
        min_16s_reads: int, min_target_reads: int, seed: int, gmrepo_markers: Path | None = None,
        gmrepo_group1: str = "", gmrepo_group2: str | list[str] = "", permutations: int = 999) -> dict:
    groups = Groups(metadata, group_column, group_order)
    output.mkdir(parents=True, exist_ok=True)
    if len(groups.order) == 0:
        summary = {"status": "NOT_AVAILABLE", "reason": f"No sample has a value in the '{group_column}' column",
                   "group_column": group_column, "groups": [], "sample_order": [], "sample_groups": {}}
        (output / "group_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        return summary
    sixteen_s = summarise_16s(results, groups, min_16s_reads, seed)
    target = summarise_target(results, groups, min_target_reads)
    functions = summarise_functions(results, groups, sixteen_s.get("included", []), target.get("assessable", []))
    if sixteen_s.get("status") == "AVAILABLE" or gmrepo_markers:
        sixteen_s["gmrepo"] = gmrepo_section(sixteen_s, groups, gmrepo_markers, gmrepo_group1, gmrepo_group2,
                                             permutations, seed)
    biological = {}
    for library in sixteen_s.get("samples", []) + target.get("samples", []):
        biological.setdefault(clean_library(library), groups.of(library))
    if not biological:
        biological = {sample: group for sample, group in groups.by_id.items() if sample == clean_library(sample)}
    sample_order = groups.sort(list(biological))
    summary = {
        "status": "AVAILABLE", "group_column": group_column,
        "groups": [{"name": g, "color": groups.color(g), "samples": sum(biological[s] == g for s in sample_order)} for g in groups.order],
        "sample_order": sample_order, "sample_groups": {s: biological[s] for s in sample_order},
        "sixteen_s": sixteen_s, "target_species": target, "functions": functions,
        "evidence_note": "Descriptive group summaries; not inferential tests and not clinical results.",
    }
    write_tsvs(output, groups, summary)
    write_xlsx(output / "group_summary.xlsx", workbook_sheets(summary, groups))
    pages = render(summary, groups)
    for name, document in pages.items():
        (output / name).write_text(document, encoding="utf-8")
    compact = {key: value for key, value in summary.items() if key not in {"sixteen_s", "target_species", "functions"}}
    compact["workbook"] = "group_summary.xlsx"
    compact["function_views"] = grouped_function_views(results, groups, output)
    compact["pages"] = {key: name for key, name in (("sixteen_s", "group_16s.html"), ("target_species", "group_target.html"),
                                                   ("functions", "group_function.html")) if name in pages}
    compact["sections"] = {
        "sixteen_s": {k: sixteen_s.get(k) for k in ("status", "included", "excluded_low_depth", "rarefaction_depth", "min_reads")},
        "gmrepo": gmrepo_compact(sixteen_s.get("gmrepo") or {"status": "NOT_ENABLED"}),
        "target_species": {k: target.get(k) for k in ("status", "assessable", "not_assessable", "min_panel_reads")},
        "functions": [{"label": f["label"], "evidence": f["evidence"], "samples": len(f["samples"])} for f in functions],
    }
    (output / "group_summary.json").write_text(json.dumps(compact, indent=2), encoding="utf-8")
    return compact


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", required=True, help="Folder searched for the run's result tables")
    parser.add_argument("--metadata", required=True)
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--group-order", default="", help="Comma-separated display order of groups")
    parser.add_argument("--min-16s-reads", type=int, default=1000)
    parser.add_argument("--min-target-reads", type=int, default=1000)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--gmrepo-markers", default="", help="GMrepo comparison snapshot TSV (gmp_gmrepo.py fetch)")
    parser.add_argument("--gmrepo-group1", default="", help="study group matching GMrepo phenotype 1 (e.g. Health)")
    parser.add_argument("--gmrepo-group2", default="",
                        help="study group(s) matching GMrepo phenotype 2 (the disease); comma-separated to compare several")
    args = parser.parse_args()
    markers = Path(args.gmrepo_markers) if args.gmrepo_markers and Path(args.gmrepo_markers).stat().st_size > 0 else None
    summary = run(Path(args.results), Path(args.metadata), Path(args.output_dir), args.group_column,
                  [g for g in args.group_order.split(",") if g.strip()] or None,
                  args.min_16s_reads, args.min_target_reads, args.seed, markers,
                  args.gmrepo_group1, args.gmrepo_group2, args.permutations)
    print(json.dumps({k: summary.get(k) for k in ("status", "group_column", "groups")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
