#!/usr/bin/env python3
"""Repeated-measures (longitudinal) 16S summaries: each subject compared with their own baseline.

Runs only when the metadata names a subject and a timepoint for the samples and at least one
subject was sampled at two or more timepoints. Produces:

* the sampling design (which subject has which timepoint, and which are missing);
* each subject's change in phylum and genus relative abundance from their own baseline, and the
  mean change per group and timepoint (the layout of a change-from-baseline heatmap);
* paired Wilcoxon signed-rank tests of alpha diversity, baseline against each later timepoint,
  within each group (Benjamini-Hochberg adjusted);
* PERMANOVA that respects repeated samples: the timepoint effect with permutations restricted
  within subject, and the group effect with whole subjects permuted (also per timepoint).

Statistics describe associations in the samples supplied. They do not show cause, and small
groups give little power; every table carries the number of subjects behind it.
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import math
import random
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gmp_diversity_metrics import (ALPHA_DEFINITIONS, aitchison_matrix, alpha_metrics,  # noqa: E402
                                   jensen_shannon)
from gmp_diversity_view import CLR_PSEUDOCOUNT  # noqa: E402
from gmp_statistics import bh_adjust, bray, load_wide_table, relative  # noqa: E402

LIBRARY_SUFFIXES = ("_16S", "-16S")
GROUP_COLORS = ["#0d5b48", "#c0622b", "#3b5ba5", "#8a4fa3", "#b8902a", "#2f8f9d", "#a83c5a", "#5c6b2e"]
INCREASE, DECREASE, MIDPOINT = (20, 104, 140), (192, 68, 42), (242, 243, 245)
ALPHA_LABELS = {"shannon": "Shannon", "observed_features": "Observed features", "simpson": "Simpson",
                "faith_pd": "Faith PD"}
ALL_SUBJECTS = "All subjects"


# ------------------------------------------------------------------ inputs ---

def clean_library(value: str) -> str:
    text = str(value or "").strip()
    for suffix in LIBRARY_SUFFIXES:
        if text.upper().endswith(suffix.upper()):
            return text[: -len(suffix)]
    return text


def natural_key(value: str) -> list:
    return [int(part) if part.isdigit() else part.lower() for part in re.split(r"(\d+)", str(value))]


def split_list(value: str | None) -> list[str]:
    return [item.strip() for item in str(value or "").split(",") if item.strip()]


def load_taxonomy(path: Path | None) -> dict[str, str]:
    if not path or not path.is_file():
        return {}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = {name.lower(): name for name in reader.fieldnames or []}
        fid = fields.get("feature_id") or fields.get("feature id") or fields.get("feature-id")
        tax = fields.get("consensus_taxonomy") or fields.get("taxon") or fields.get("taxonomy")
        if not fid or not tax:
            return {}
        return {row[fid]: row[tax] for row in reader}


def rank_name(taxon: str, prefix: str, fallback: str) -> str:
    for part in str(taxon or "").split(";"):
        part = part.strip()
        if part.startswith(prefix):
            name = part[len(prefix):].strip()
            if name and name.lower() not in {"unassigned", "unclassified", "uncultured", "unknown"}:
                return name
    return fallback


def read_matrix(path: Path) -> dict[str, dict[str, float]]:
    """A square distance matrix exported by QIIME 2 (blank or sample_id corner cell)."""
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    if len(rows) < 2:
        return {}
    names = [x.strip() for x in rows[0][1:]]
    matrix = {}
    for row in rows[1:]:
        if not row or not row[0].strip():
            continue
        try:
            matrix[row[0].strip()] = {name: float(value) for name, value in zip(names, row[1:])}
        except ValueError:
            continue
    return matrix


def read_vector(path: Path) -> dict[str, float]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    values = {}
    for row in rows[1:]:
        if len(row) >= 2 and row[0].strip():
            try:
                values[row[0].strip()] = float(row[1])
            except ValueError:
                continue
    return values


# ------------------------------------------------------------------ design ---

def timepoint_order(values: list[str], order: list[str]) -> tuple[list[str] | None, str, str]:
    """Return (ordered timepoints, source, problem). Never guesses an order from words."""
    present = sorted(set(values), key=natural_key)
    if order:
        lookup = {item.lower(): item for item in order}
        unknown = [v for v in present if v.lower() not in lookup]
        if unknown:
            return None, "given", ("timepoint values not in the timepoint order: " + ", ".join(unknown)
                                   + ". Add them to timepoint_order.")
        canonical = [lookup[v.lower()] for v in present]
        return [item for item in order if item in canonical], "given", ""
    numbers = {}
    for value in present:
        found = re.search(r"-?\d+(?:\.\d+)?", value)
        if not found:
            return None, "", ("the timepoint labels are not numbered, so their order is unknown. Set "
                              "timepoint_order, e.g. 'Before,Day 30,Day 60,After'.")
        numbers[value] = float(found.group())
    if len(set(numbers.values())) != len(numbers):
        return None, "", ("two timepoint labels carry the same number, so their order is unknown. "
                          "Set timepoint_order.")
    return sorted(present, key=lambda v: numbers[v]), "numbers in the labels", ""


class Design:
    def __init__(self, metadata: Path, table_samples: list[str], group_column: str, subject_column: str,
                 timepoint_column: str, order: list[str], baseline: str, group_order: list[str]):
        with metadata.open(newline="", encoding="utf-8-sig") as handle:
            rows = list(csv.DictReader(handle))
        self.problem = ""
        self.warnings: list[str] = []
        self.group_column = group_column
        table = set(table_samples)
        by_sample = {}
        for row in rows:
            sid = str(row.get("sample_id", "")).strip()
            if sid not in table:
                continue
            control = str(row.get("control_type", "")).strip().lower()
            if control and control != "sample":
                continue
            subject = str(row.get(subject_column, "")).strip()
            timepoint = re.sub(r"\s+", " ", str(row.get(timepoint_column, "")).strip())
            if subject and timepoint:
                by_sample[sid] = {"subject": subject, "timepoint": timepoint,
                                  "group": re.sub(r"\s+", " ", str(row.get(group_column, "")).strip())}
        self.samples = by_sample
        if not by_sample:
            self.problem = (f"no sample has both a '{subject_column}' and a '{timepoint_column}' value in the "
                            "metadata, so samples cannot be followed over time")
            return
        ordered, self.order_source, problem = timepoint_order([v["timepoint"] for v in by_sample.values()], order)
        if problem:
            self.problem = problem
            return
        # Use the spelling from the order list for every sample.
        canon = {t.lower(): t for t in ordered}
        for info in by_sample.values():
            info["timepoint"] = canon[info["timepoint"].lower()]
        self.timepoints = ordered
        self.baseline = baseline.strip() or ordered[0]
        if self.baseline.lower() not in canon:
            self.problem = f"baseline timepoint '{baseline}' is not among the timepoints: {', '.join(ordered)}"
            return
        self.baseline = canon[self.baseline.lower()]
        self.cells: dict[str, dict[str, list[str]]] = defaultdict(lambda: defaultdict(list))
        groups_of: dict[str, set[str]] = defaultdict(set)
        for sid, info in by_sample.items():
            self.cells[info["subject"]][info["timepoint"]].append(sid)
            groups_of[info["subject"]].add(info["group"])
        repeated = [s for s, cells in self.cells.items() if len(cells) >= 2]
        if not repeated:
            self.problem = ("every subject has samples from only one timepoint, so there is no change over time "
                            "to follow (check that subject_id names the person, not the sample)")
            return
        self.subjects = sorted(self.cells, key=natural_key)
        mixed = [s for s, g in groups_of.items() if len(g) > 1]
        self.group_between_subjects = not mixed and any(g != {""} for g in groups_of.values())
        if mixed:
            self.warnings.append(
                f"The '{group_column}' value changes within {len(mixed)} subject(s) (e.g. {', '.join(sorted(mixed)[:3])}), "
                "so it is not a fixed property of each subject. Groups are pooled here; the timepoint column "
                "carries the change over time.")
        self.group_of = {s: (next(iter(g)) if self.group_between_subjects and next(iter(g)) else ALL_SUBJECTS)
                         for s, g in groups_of.items()}
        seen = []
        for s in self.subjects:
            if self.group_of[s] not in seen:
                seen.append(self.group_of[s])
        wanted = [g for g in group_order if g in seen]
        self.groups = wanted + sorted([g for g in seen if g not in wanted], key=natural_key)
        duplicates = sorted(f"{s} at {t}" for s, cells in self.cells.items() for t, ids in cells.items() if len(ids) > 1)
        if duplicates:
            self.warnings.append(f"{len(duplicates)} subject-timepoint(s) have more than one sample "
                                 f"({', '.join(duplicates[:4])}{'…' if len(duplicates) > 4 else ''}); their values "
                                 "are averaged for the change and paired tests.")
        self.no_baseline = sorted((s for s in self.subjects if self.baseline not in self.cells[s]), key=natural_key)
        if self.no_baseline:
            self.warnings.append(f"{len(self.no_baseline)} subject(s) have no {self.baseline} sample and are left out "
                                 f"of change-from-baseline results: {', '.join(self.no_baseline)}.")
        self.missing = [(s, t) for s in self.subjects for t in self.timepoints if t not in self.cells[s]]

    def subjects_in(self, group: str) -> list[str]:
        return [s for s in self.subjects if self.group_of[s] == group]


# --------------------------------------------------------------- statistics ---

def wilcoxon_signed_rank(differences: list[float]) -> dict:
    """Two-sided Wilcoxon signed-rank test (zeros dropped; exact for n <= 25, else normal)."""
    diffs = [d for d in differences if abs(d) > 1e-12]
    n = len(diffs)
    if n == 0:
        return {"n_nonzero": 0, "v": 0.0, "p_value": 1.0, "method": "no non-zero differences"}
    order = sorted(range(n), key=lambda i: abs(diffs[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(abs(diffs[order[j + 1]]) - abs(diffs[order[i]])) <= 1e-12:
            j += 1
        for k in range(i, j + 1):
            ranks[order[k]] = (i + j) / 2 + 1
        i = j + 1
    v = sum(r for r, d in zip(ranks, diffs) if d > 0)
    total = n * (n + 1) / 2
    if n <= 25:
        doubled = [int(round(2 * r)) for r in ranks]
        counts = {0: 1}
        for r in doubled:
            nxt = defaultdict(int)
            for s, c in counts.items():
                nxt[s] += c
                nxt[s + r] += c
            counts = nxt
        centre, observed = total, 2 * v  # in doubled units the mean of 2V is n(n+1)/2
        extreme = sum(c for s, c in counts.items() if abs(s - centre) >= abs(observed - centre) - 1e-9)
        return {"n_nonzero": n, "v": v, "p_value": min(1.0, extreme / 2 ** n), "method": "exact"}
    tie_groups = Counter(ranks).values()
    variance = n * (n + 1) * (2 * n + 1) / 24 - sum(t ** 3 - t for t in tie_groups) / 48
    z = (abs(v - total / 2) - 0.5) / math.sqrt(variance) if variance > 0 else 0.0
    return {"n_nonzero": n, "v": v, "p_value": min(1.0, math.erfc(max(z, 0) / math.sqrt(2))),
            "method": "normal approximation"}


class SquaredDistances:
    """Squared distances and total sum of squares, computed once for many permutations."""

    def __init__(self, dist: list[list[float]]):
        n = len(dist)
        self.sq = [[dist[i][j] ** 2 for j in range(n)] for i in range(n)]
        self.n = n
        self.total = sum(self.sq[i][j] for i in range(n) for j in range(i)) / n if n else 0.0

    def pseudo_f(self, labels: list[str]) -> tuple[float, float]:
        n, k = self.n, len(set(labels))
        if n <= k or k < 2:
            return 0.0, 0.0
        members: dict[str, list[int]] = defaultdict(list)
        for i, label in enumerate(labels):
            members[label].append(i)
        within = 0.0
        for ids in members.values():
            within += sum(self.sq[i][j] for pos, i in enumerate(ids) for j in ids[:pos]) / len(ids)
        among = max(self.total - within, 0.0)
        f = (among / (k - 1)) / (within / (n - k)) if within > 0 else 0.0
        return f, (among / self.total if self.total else 0.0)


def pseudo_f(dist: list[list[float]], labels: list[str]) -> tuple[float, float]:
    return SquaredDistances(dist).pseudo_f(labels)


def permanova(dist: list[list[float]], labels: list[str], blocks: list[str], mode: str,
              permutations: int, rng: random.Random) -> dict:
    """mode 'within': shuffle labels inside each block (subject); 'between': shuffle whole blocks."""
    squared = SquaredDistances(dist)
    observed, r2 = squared.pseudo_f(labels)
    if observed == 0.0:
        return {"pseudo_f": 0.0, "r2": r2, "p_value": None}
    index_of: dict[str, list[int]] = defaultdict(list)
    for i, block in enumerate(blocks):
        index_of[block].append(i)
    block_names = list(index_of)
    block_label = {b: labels[index_of[b][0]] for b in block_names}
    exceed = 0
    for _ in range(permutations):
        permuted = list(labels)
        if mode == "within":
            for ids in index_of.values():
                values = [labels[i] for i in ids]
                rng.shuffle(values)
                for i, value in zip(ids, values):
                    permuted[i] = value
        else:
            values = [block_label[b] for b in block_names]
            rng.shuffle(values)
            for b, value in zip(block_names, values):
                for i in index_of[b]:
                    permuted[i] = value
        if squared.pseudo_f(permuted)[0] >= observed - 1e-12:
            exceed += 1
    return {"pseudo_f": observed, "r2": r2, "p_value": (exceed + 1) / (permutations + 1)}


def rarefy(counts: list[float], depth: int, rng: random.Random) -> list[int] | None:
    whole = [int(round(x)) for x in counts]
    total = sum(whole)
    if total < depth:
        return None
    pool = [i for i, c in enumerate(whole) for _ in range(c)]
    result = [0] * len(whole)
    for i in rng.sample(pool, depth):
        result[i] += 1
    return result


def median(values: list[float]) -> float | None:
    if not values:
        return None
    ordered = sorted(values)
    mid = len(ordered) // 2
    return ordered[mid] if len(ordered) % 2 else (ordered[mid - 1] + ordered[mid]) / 2


def mean(values: list[float]) -> float:
    return sum(values) / len(values) if values else 0.0


# --------------------------------------------------------------- analysis ---

def composition(samples: list[str], features: dict[str, list[float]], positions: dict[str, int],
                taxonomy: dict[str, str], prefix: str, fallback: str) -> dict[str, dict[str, float]]:
    """Percent relative abundance per sample at one rank."""
    result = {}
    for sample in samples:
        pos = positions[sample]
        total = sum(values[pos] for values in features.values())
        shares: dict[str, float] = defaultdict(float)
        if total:
            for feature, values in features.items():
                if values[pos]:
                    shares[rank_name(taxonomy.get(feature, ""), prefix, fallback)] += 100 * values[pos] / total
        result[sample] = dict(shares)
    return result


def subject_value(design: Design, subject: str, timepoint: str, per_sample: dict[str, float]) -> float | None:
    values = [per_sample[s] for s in design.cells[subject].get(timepoint, []) if s in per_sample]
    return mean(values) if values else None


def change_from_baseline(design: Design, comp: dict[str, dict[str, float]], rank: str) -> tuple[list[dict], list[dict]]:
    taxa = sorted({t for shares in comp.values() for t in shares})
    per_subject, rows = [], []
    for subject in design.subjects:
        if subject in design.no_baseline:
            continue
        for taxon in taxa:
            per_sample = {s: comp[s].get(taxon, 0.0) for s in comp}
            base = subject_value(design, subject, design.baseline, per_sample)
            for timepoint in design.timepoints:
                value = subject_value(design, subject, timepoint, per_sample)
                if value is None or base is None:
                    continue
                per_subject.append({"subject_id": subject, "group": design.group_of[subject], "timepoint": timepoint,
                                    "rank": rank, "taxon": taxon, "baseline_percent": base, "percent": value,
                                    "change_percentage_points": value - base})
    cells: dict[tuple, list[dict]] = defaultdict(list)
    for row in per_subject:
        cells[(row["group"], row["timepoint"], row["taxon"])].append(row)
    mean_abundance = {t: mean([shares.get(t, 0.0) for shares in comp.values()]) for t in taxa}
    for group in design.groups:
        for timepoint in design.timepoints:
            for taxon in taxa:
                found = cells.get((group, timepoint, taxon), [])
                if not found:
                    continue
                changes = [r["change_percentage_points"] for r in found]
                rows.append({"group": group, "timepoint": timepoint, "rank": rank, "taxon": taxon,
                             "subjects": len(found), "mean_baseline_percent": mean([r["baseline_percent"] for r in found]),
                             "mean_percent": mean([r["percent"] for r in found]),
                             "mean_change_percentage_points": mean(changes),
                             "median_change_percentage_points": median(changes),
                             "subjects_increased": sum(c > 1e-9 for c in changes),
                             "subjects_decreased": sum(c < -1e-9 for c in changes),
                             "overall_mean_percent": mean_abundance[taxon]})
    return per_subject, rows


def alpha_values(samples: list[str], features: dict[str, list[float]], positions: dict[str, int],
                 depth: int, rng: random.Random, faith: dict[str, float]) -> tuple[dict[str, dict[str, float]], list[str]]:
    metrics: dict[str, dict[str, float]] = defaultdict(dict)
    dropped = []
    for sample in samples:
        counts = [values[positions[sample]] for values in features.values()]
        if depth > 0:
            rarefied = rarefy(counts, depth, rng)
            if rarefied is None:
                dropped.append(sample)
                continue
            counts = rarefied
        values = alpha_metrics(counts)
        # Shannon, observed and Simpson first (the order of the plots and tables), then the rest.
        for key in ("shannon", "observed", "simpson", *(d[0] for d in ALPHA_DEFINITIONS)):
            name = "observed_features" if key == "observed" else key
            if values.get(key) is not None and sample not in metrics[name]:
                metrics[name][sample] = float(values[key])
    for sample in samples:
        key = sample if sample in faith else clean_library(sample)
        if key in faith:
            metrics["faith_pd"][sample] = faith[key]
    return metrics, dropped


def paired_alpha_tests(design: Design, metrics: dict[str, dict[str, float]]) -> list[dict]:
    rows = []
    for metric, per_sample in metrics.items():
        for group in design.groups:
            subjects = [s for s in design.subjects_in(group) if s not in design.no_baseline]
            for timepoint in design.timepoints:
                if timepoint == design.baseline:
                    continue
                pairs = []
                for subject in subjects:
                    base = subject_value(design, subject, design.baseline, per_sample)
                    later = subject_value(design, subject, timepoint, per_sample)
                    if base is not None and later is not None:
                        pairs.append((base, later))
                if not pairs:
                    continue
                test = wilcoxon_signed_rank([b - a for a, b in pairs])
                rows.append({"metric": metric, "group": group, "baseline": design.baseline, "timepoint": timepoint,
                             "subjects": len(pairs), "median_baseline": median([a for a, _ in pairs]),
                             "median_timepoint": median([b for _, b in pairs]),
                             "median_change": median([b - a for a, b in pairs]),
                             "subjects_increased": sum(b > a for a, b in pairs),
                             "subjects_decreased": sum(b < a for a, b in pairs),
                             "v": test["v"], "p_value": test["p_value"], "method": test["method"],
                             "note": ("fewer than 6 pairs: p cannot fall below 0.05" if len(pairs) < 6 else "")})
    for metric in metrics:
        family = [r for r in rows if r["metric"] == metric]
        if family:
            bh_adjust(family)
    return rows


def distance_sets(samples: list[str], features: dict[str, list[float]], positions: dict[str, int],
                  distance_dir: Path | None) -> dict[str, tuple[list[str], list[list[float]]]]:
    rel = {s: relative([values[positions[s]] for values in features.values()]) for s in samples}
    n = len(samples)
    bc = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            bc[i][j] = bc[j][i] = bray(rel[samples[i]], rel[samples[j]])
    counts = [[values[positions[s]] for values in features.values()] for s in samples]
    js = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i):
            js[i][j] = js[j][i] = jensen_shannon(counts[i], counts[j])
    sets = {"bray_curtis": (samples, bc), "jensen_shannon": (samples, js),
            "aitchison": (samples, aitchison_matrix(counts, CLR_PSEUDOCOUNT))}
    if distance_dir and distance_dir.is_dir():
        for name in ("weighted_unifrac", "unweighted_unifrac"):
            path = distance_dir / f"{name}_distance_matrix.tsv"
            if not path.is_file():
                continue
            matrix = read_matrix(path)
            key = {s: (s if s in matrix else clean_library(s)) for s in samples}
            kept = [s for s in samples if key[s] in matrix]
            if len(kept) < 3:
                continue
            sets[name] = (kept, [[matrix[key[a]].get(key[b], 0.0) for b in kept] for a in kept])
    return sets


def subset(sample_set: tuple[list[str], list[list[float]]], wanted: list[str]) -> tuple[list[str], list[list[float]]]:
    names, matrix = sample_set
    index = {s: i for i, s in enumerate(names)}
    keep = [s for s in wanted if s in index]
    return keep, [[matrix[index[a]][index[b]] for b in keep] for a in keep]


def permanova_rows(design: Design, sets: dict, permutations: int, rng: random.Random) -> list[dict]:
    rows = []
    for distance, full in sets.items():
        # Timepoint effect within each group; permutations stay inside each subject.
        for group in design.groups:
            subjects = [s for s in design.subjects_in(group) if len(design.cells[s]) >= 2]
            wanted = [sid for s in subjects for t in design.timepoints for sid in design.cells[s].get(t, [])]
            names, dist = subset(full, wanted)
            if len(set(design.samples[s]["timepoint"] for s in names)) < 2:
                continue
            result = permanova(dist, [design.samples[s]["timepoint"] for s in names],
                               [design.samples[s]["subject"] for s in names], "within", permutations, rng)
            rows.append({"distance": distance, "test": "timepoint within subjects", "group": group, "timepoint": "all",
                         "samples": len(names), "subjects": len({design.samples[s]["subject"] for s in names}),
                         "permutation": "within subject (strata)", **result})
        if len(design.groups) < 2 or not design.group_between_subjects:
            continue
        everything = [sid for s in design.subjects for t in design.timepoints for sid in design.cells[s].get(t, [])]
        for timepoint in ["all", *design.timepoints]:
            wanted = everything if timepoint == "all" else [s for s in everything
                                                            if design.samples[s]["timepoint"] == timepoint]
            names, dist = subset(full, wanted)
            labels = [design.group_of[design.samples[s]["subject"]] for s in names]
            if len(set(labels)) < 2 or len(names) < 4:
                continue
            result = permanova(dist, labels, [design.samples[s]["subject"] for s in names], "between",
                               permutations, rng)
            rows.append({"distance": distance, "test": "group", "group": "between groups", "timepoint": timepoint,
                         "samples": len(names), "subjects": len({design.samples[s]["subject"] for s in names}),
                         "permutation": "whole subjects", **result})
    for distance in sets:
        family = [r for r in rows if r["distance"] == distance and r["p_value"] is not None]
        if family:
            bh_adjust(family)
    return rows


# ----------------------------------------------------------------- output ---

def write_tsv(path: Path, rows: list[dict], fields: list[str]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: (f"{v:.6g}" if isinstance(v, float) else ("" if v is None else v))
                             for k, v in row.items()})


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def fmt(value: object, digits: int = 3) -> str:
    if value is None or value == "":
        return "–"
    if isinstance(value, float):
        if value != 0 and abs(value) < 0.001:
            return f"{value:.1e}"
        return f"{value:.{digits}g}" if abs(value) < 1000 else f"{value:,.0f}"
    return str(value)


def diverging(value: float, peak: float) -> str:
    if peak <= 0:
        return "rgb(%d,%d,%d)" % MIDPOINT
    t = max(-1.0, min(1.0, value / peak))
    end = INCREASE if t > 0 else DECREASE
    mix = [round(m + (e - m) * abs(t)) for m, e in zip(MIDPOINT, end)]
    return "rgb(%d,%d,%d)" % tuple(mix)


def change_heatmap(design: Design, rows: list[dict], rank_label: str, limit: int) -> str:
    later = [t for t in design.timepoints if t != design.baseline]
    taxa_rank = {}
    for row in rows:
        taxa_rank[row["taxon"]] = row["overall_mean_percent"]
    taxa = sorted(taxa_rank, key=lambda t: -taxa_rank[t])[:limit]
    lookup = {(r["group"], r["timepoint"], r["taxon"]): r for r in rows}
    values = [abs(r["mean_change_percentage_points"]) for r in rows if r["taxon"] in taxa and r["timepoint"] in later]
    peak = max(values, default=0.0)
    cell_w, cell_h, label_w, top = 64, 22, 190, 58
    facet_w = cell_w * len(later) + 18
    width = label_w + facet_w * len(design.groups) + 10
    height = top + cell_h * len(taxa) + 70
    parts = [f'<svg viewBox="0 0 {width} {height}" width="{width}" role="img" aria-label="Mean change in {esc(rank_label)} '
             f'relative abundance from baseline, by group and timepoint" class="heat">']
    for gi, group in enumerate(design.groups):
        x0 = label_w + gi * facet_w
        n_subjects = len([s for s in design.subjects_in(group) if s not in design.no_baseline])
        parts.append(f'<text x="{x0 + facet_w / 2 - 9}" y="16" text-anchor="middle" class="facet">{esc(group)} '
                     f'(n={n_subjects})</text>')
        for ti, timepoint in enumerate(later):
            x = x0 + ti * cell_w
            parts.append(f'<text transform="translate({x + cell_w / 2},{top - 8}) rotate(-28)" class="tick">'
                         f'{esc(timepoint)}</text>')
            for ri, taxon in enumerate(taxa):
                y = top + ri * cell_h
                row = lookup.get((group, timepoint, taxon))
                if row is None:
                    parts.append(f'<rect x="{x + 1}" y="{y + 1}" width="{cell_w - 2}" height="{cell_h - 2}" '
                                 f'class="none"><title>{esc(group)} · {esc(timepoint)} · {esc(taxon)}: no subjects</title></rect>')
                    continue
                change = row["mean_change_percentage_points"]
                tip = (f"{group} · {timepoint} · {taxon}\nmean change {change:+.2f} percentage points "
                       f"(baseline {row['mean_baseline_percent']:.2f}% → {row['mean_percent']:.2f}%)\n"
                       f"{row['subjects']} subjects: {row['subjects_increased']} up, {row['subjects_decreased']} down")
                parts.append(f'<rect x="{x + 1}" y="{y + 1}" width="{cell_w - 2}" height="{cell_h - 2}" rx="3" '
                             f'fill="{diverging(change, peak)}"><title>{esc(tip)}</title></rect>')
    for ri, taxon in enumerate(taxa):
        parts.append(f'<text x="{label_w - 8}" y="{top + ri * cell_h + 15}" text-anchor="end" class="taxon">'
                     f'{esc(taxon)}</text>')
    # Legend: diverging scale with a neutral midpoint.
    ly = top + cell_h * len(taxa) + 30
    steps = 11
    for i in range(steps):
        value = -peak + 2 * peak * i / (steps - 1)
        parts.append(f'<rect x="{label_w + i * 22}" y="{ly}" width="20" height="12" fill="{diverging(value, peak)}"/>')
    parts.append(f'<text x="{label_w}" y="{ly + 28}" class="tick">−{peak:.2f}</text>'
                 f'<text x="{label_w + 5.5 * 22}" y="{ly + 28}" text-anchor="middle" class="tick">0</text>'
                 f'<text x="{label_w + steps * 22}" y="{ly + 28}" text-anchor="end" class="tick">+{peak:.2f}</text>'
                 f'<text x="{label_w + steps * 22 + 14}" y="{ly + 10}" class="tick">percentage points vs. each '
                 f'subject\'s {esc(design.baseline)} sample (decrease · no change · increase)</text>')
    parts.append("</svg>")
    return "".join(parts)


def alpha_plot(design: Design, metric: str, per_sample: dict[str, float]) -> str:
    facet_w, facet_h, left, top, gap = 250, 170, 46, 26, 26
    values = [v for v in per_sample.values()]
    if not values:
        return ""
    low, high = min(values), max(values)
    pad = (high - low) * 0.08 or 1.0
    low, high = low - pad, high + pad
    width = left + (facet_w + gap) * len(design.groups)
    height = top + facet_h + 70
    n_t = len(design.timepoints)

    def xy(gi: int, ti: int, value: float) -> tuple[float, float]:
        x0 = left + gi * (facet_w + gap)
        x = x0 + 14 + (facet_w - 28) * (ti / max(n_t - 1, 1))
        y = top + facet_h - (value - low) / (high - low) * facet_h
        return x, y

    parts = [f'<svg viewBox="0 0 {width} {height}" width="{width}" role="img" '
             f'aria-label="{esc(ALPHA_LABELS.get(metric, metric))} per subject over time" class="alpha">']
    for gi, group in enumerate(design.groups):
        x0 = left + gi * (facet_w + gap)
        color = GROUP_COLORS[gi % len(GROUP_COLORS)]
        parts.append(f'<rect x="{x0}" y="{top}" width="{facet_w}" height="{facet_h}" class="frame"/>'
                     f'<text x="{x0 + facet_w / 2}" y="{top - 9}" text-anchor="middle" class="facet">{esc(group)}</text>')
        for ti, timepoint in enumerate(design.timepoints):
            x, _ = xy(gi, ti, low)
            parts.append(f'<text transform="translate({x},{top + facet_h + 14}) rotate(-28)" text-anchor="end" '
                         f'class="tick">{esc(timepoint)}</text>')
        medians = []
        for subject in design.subjects_in(group):
            points = []
            for ti, timepoint in enumerate(design.timepoints):
                value = subject_value(design, subject, timepoint, per_sample)
                if value is not None:
                    points.append((ti, timepoint, value))
            if len(points) >= 2:
                path = " ".join(f"{'M' if i == 0 else 'L'}{xy(gi, ti, v)[0]:.1f},{xy(gi, ti, v)[1]:.1f}"
                                for i, (ti, _, v) in enumerate(points))
                parts.append(f'<path d="{path}" class="subject"><title>{esc(subject)}</title></path>')
            for ti, timepoint, value in points:
                x, y = xy(gi, ti, value)
                parts.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="4" fill="{color}" class="dot"><title>'
                             f'{esc(subject)} · {esc(timepoint)}: {value:.3f}</title></circle>')
        for ti, timepoint in enumerate(design.timepoints):
            vals = [v for s in design.subjects_in(group)
                    if (v := subject_value(design, s, timepoint, per_sample)) is not None]
            if vals:
                medians.append((ti, median(vals), len(vals)))
        if len(medians) >= 2:
            path = " ".join(f"{'M' if i == 0 else 'L'}{xy(gi, ti, m)[0]:.1f},{xy(gi, ti, m)[1]:.1f}"
                            for i, (ti, m, _) in enumerate(medians))
            parts.append(f'<path d="{path}" class="median" stroke="{color}"><title>{esc(group)} median</title></path>')
    for frac in (0.0, 0.5, 1.0):
        value = low + (high - low) * frac
        y = top + facet_h - frac * facet_h
        label = f"{value:,.0f}" if abs(value) >= 100 else f"{value:.3g}"
        parts.append(f'<text x="{left - 6}" y="{y + 4:.1f}" text-anchor="end" class="tick">{label}</text>')
    parts.append("</svg>")
    return "".join(parts)


def table_html(rows: list[dict], columns: list[tuple[str, str]], empty: str) -> str:
    if not rows:
        return f'<p class="note">{esc(empty)}</p>'
    head = "".join(f"<th>{esc(label)}</th>" for _, label in columns)
    body = "".join("<tr>" + "".join(f"<td>{esc(fmt(row.get(key)))}</td>" for key, _ in columns) + "</tr>"
                   for row in rows)
    return f'<div class="table-wrap"><table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>'


def design_grid(design: Design) -> str:
    head = "".join(f"<th>{esc(t)}</th>" for t in design.timepoints)
    body = []
    for group in design.groups:
        for subject in design.subjects_in(group):
            cells = []
            for timepoint in design.timepoints:
                ids = design.cells[subject].get(timepoint, [])
                cells.append(f'<td class="have" title="{esc(", ".join(ids))}">✓{"×" + str(len(ids)) if len(ids) > 1 else ""}</td>'
                             if ids else '<td class="miss">missing</td>')
            body.append(f"<tr><th>{esc(subject)}</th><td>{esc(group)}</td>{''.join(cells)}</tr>")
    return (f'<div class="table-wrap"><table class="grid"><thead><tr><th>Subject</th><th>Group</th>{head}</tr></thead>'
            f'<tbody>{"".join(body)}</tbody></table></div>')


def render(design: Design, summary: dict, phylum_rows: list[dict], genus_rows: list[dict],
           metrics: dict[str, dict[str, float]], tests: list[dict], perm: list[dict]) -> str:
    warnings = "".join(f"<li>{esc(w)}</li>" for w in summary["warnings"])
    alpha_blocks = "".join(f"<h3>{esc(ALPHA_LABELS.get(m, m))}</h3>{alpha_plot(design, m, values)}"
                           for m, values in metrics.items() if values)
    test_cols = [("metric", "Metric"), ("group", "Group"), ("timepoint", "vs. baseline"), ("subjects", "Subjects"),
                 ("median_baseline", "Median baseline"), ("median_timepoint", "Median at timepoint"),
                 ("median_change", "Median change"), ("subjects_increased", "Up"), ("subjects_decreased", "Down"),
                 ("v", "V"), ("p_value", "p"), ("q_value", "q (BH)"), ("note", "Note")]
    perm_cols = [("distance", "Distance"), ("test", "Effect tested"), ("group", "Group"), ("timepoint", "Timepoint"),
                 ("subjects", "Subjects"), ("samples", "Samples"), ("permutation", "Permutations"),
                 ("pseudo_f", "Pseudo-F"), ("r2", "R²"), ("p_value", "p"), ("q_value", "q (BH)")]
    depth = summary["alpha_rarefaction_depth"]
    alpha_note = (f"Observed features, Shannon and Simpson on tables rarefied to {depth} reads per sample"
                  if depth else "Observed features, Shannon and Simpson on unrarefied tables (observed features "
                  "rises with sequencing depth; set qiime_sampling_depth to rarefy)")
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Change over time</title><style>
body{{font:14px/1.45 system-ui,-apple-system,Segoe UI,sans-serif;color:#1b2440;margin:0;background:#f6f8fa}}
main{{max-width:1320px;margin:auto;padding:1.4rem 1.6rem 3rem}}h1{{font-size:1.45rem;margin:.2rem 0}}h2{{font-size:1.12rem;margin:2rem 0 .5rem}}
h3{{font-size:.95rem;margin:1.2rem 0 .3rem;color:#30396f}}.note{{color:#626c80;font-size:.88rem}}.panel{{background:#fff;border:1px solid #dde3eb;border-radius:12px;padding:1rem 1.1rem;overflow-x:auto}}
.warn{{background:#fffaf0;border-left:4px solid #955900;padding:.6rem 1rem;border-radius:0 10px 10px 0}}table{{border-collapse:collapse;font-size:.84rem}}
th,td{{padding:.32rem .55rem;border-bottom:1px solid #e6eaf0;text-align:left;white-space:nowrap}}thead th{{background:#f1f4f8}}
.table-wrap{{overflow-x:auto}}.grid td.have{{color:#0d5b48;text-align:center}}.grid td.miss{{color:#a52b2b;background:#fdf1ef;text-align:center}}
svg text{{fill:#1b2440}}.facet{{font-weight:700;font-size:12px}}.tick{{font-size:11px;fill:#626c80}}.taxon{{font-size:11.5px}}
rect.none{{fill:#fff;stroke:#e1e5eb;stroke-dasharray:3 2}}.frame{{fill:#fff;stroke:#e1e5eb}}.subject{{fill:none;stroke:#9aa3b2;stroke-width:1.4}}
.subject:hover{{stroke:#1b2440;stroke-width:2.2}}.median{{fill:none;stroke-width:3}}.dot{{stroke:#fff;stroke-width:1.5}}
.metrics{{display:flex;gap:.8rem;flex-wrap:wrap}}.metric{{background:#fff;border:1px solid #dde3eb;border-radius:10px;padding:.55rem .85rem;min-width:130px}}
.metric strong{{display:block;font-size:1.15rem}}.metric span{{color:#626c80;font-size:.8rem}}
</style></head><body><main>
<h1>Change over time</h1>
<p class="note">Each subject is compared with their own <strong>{esc(design.baseline)}</strong> sample. Timepoint order:
{esc(' → '.join(design.timepoints))} ({esc(summary['timepoint_order_source'])}). Groups from the
<code>{esc(design.group_column)}</code> column. Associations within these samples only; they do not show cause.
Research use only.</p>
<div class="metrics"><div class="metric"><strong>{summary['subjects']}</strong><span>subjects</span></div>
<div class="metric"><strong>{summary['samples']}</strong><span>samples</span></div>
<div class="metric"><strong>{len(design.timepoints)}</strong><span>timepoints</span></div>
<div class="metric"><strong>{len(design.missing)}</strong><span>missing subject-timepoints</span></div></div>
{f'<h2>Check before reading</h2><ul class="warn">{warnings}</ul>' if warnings else ''}
<h2>Sampling design</h2><div class="panel">{design_grid(design)}</div>
<h2>Phylum change from baseline</h2><p class="note">Mean of each subject's change in relative abundance (percentage
points) from their own baseline. Hover a cell for the number of subjects and how many went up or down.</p>
<div class="panel">{change_heatmap(design, phylum_rows, "phylum", 12)}</div>
<h2>Genus change from baseline</h2><p class="note">The 25 most abundant genera overall.</p>
<div class="panel">{change_heatmap(design, genus_rows, "genus", 25)}</div>
<h2>Alpha diversity per subject</h2><p class="note">Grey lines: one subject each; coloured line: group median. {esc(alpha_note)}.
Faith PD, when present, comes from the rarefied phylogenetic core-diversity step.</p><div class="panel">{alpha_blocks}</div>
<h2>Paired tests: baseline against each timepoint</h2><p class="note">Wilcoxon signed-rank test on each subject's
change (two-sided; zero changes dropped). q values are Benjamini-Hochberg adjusted within each metric.</p>
{table_html(tests, test_cols, "No subject had both a baseline and a later sample.")}
<h2>PERMANOVA that accounts for repeated samples</h2><p class="note">Timepoint effect: labels permuted only within each
subject, so between-person differences cannot create a time effect. Group effect: whole subjects are permuted, so a
person's repeat samples are not counted as independent people. {esc(summary['permutations'])} permutations;
q values adjusted within each distance.</p>
{table_html(perm, perm_cols, "Not enough subjects or timepoints for PERMANOVA.")}
<h2>Files</h2><p class="note">design.tsv · change_from_baseline_phylum.tsv · change_from_baseline_genus.tsv ·
mean_change_phylum.tsv · mean_change_genus.tsv · alpha_by_sample.tsv · paired_alpha_tests.tsv · permanova.tsv</p>
</main></body></html>"""


# ------------------------------------------------------------------- main ---

def run(table: Path, taxonomy: Path | None, metadata: Path, output: Path, group_column: str,
        subject_column: str, timepoint_column: str, order: list[str], baseline: str, group_order: list[str],
        distance_dir: Path | None, permutations: int, seed: int, depth: int) -> dict:
    output.mkdir(parents=True, exist_ok=True)
    table_samples, features = load_wide_table(table)
    design = Design(metadata, table_samples, group_column, subject_column, timepoint_column, order, baseline,
                    group_order)
    summary: dict = {"status": "NOT_AVAILABLE", "reason": design.problem, "subject_column": subject_column,
                     "timepoint_column": timepoint_column, "group_column": group_column}
    if design.problem:
        (output / "longitudinal_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
        (output / "longitudinal.html").write_text(
            f"<!doctype html><meta charset='utf-8'><title>Change over time</title><p>Change over time not "
            f"analysed: {esc(design.problem)}.</p>", encoding="utf-8")
        return summary
    rng = random.Random(seed)
    samples = [s for s in table_samples if s in design.samples]
    positions = {s: table_samples.index(s) for s in samples}
    tax = load_taxonomy(taxonomy)
    phylum = composition(samples, features, positions, tax, "p__", "Unassigned phylum")
    genus = composition(samples, features, positions, tax, "g__", "Unclassified genus")
    phylum_subject, phylum_rows = change_from_baseline(design, phylum, "phylum")
    genus_subject, genus_rows = change_from_baseline(design, genus, "genus")
    faith = {}
    if distance_dir and (distance_dir / "faith_pd_vector.tsv").is_file():
        faith = read_vector(distance_dir / "faith_pd_vector.tsv")
    metrics, dropped = alpha_values(samples, features, positions, depth, rng, faith)
    if dropped:
        design.warnings.append(f"{len(dropped)} sample(s) have fewer than {depth} reads and are left out of the "
                               f"alpha-diversity tests: {', '.join(clean_library(s) for s in dropped[:8])}"
                               f"{'…' if len(dropped) > 8 else ''}.")
    tests = paired_alpha_tests(design, metrics)
    perm = permanova_rows(design, distance_sets(samples, features, positions, distance_dir), permutations, rng)

    design_rows = [{"subject_id": s, "group": design.group_of[s], "timepoint": t,
                    "samples": ";".join(design.cells[s].get(t, [])), "present": bool(design.cells[s].get(t))}
                   for s in design.subjects for t in design.timepoints]
    write_tsv(output / "design.tsv", design_rows, ["subject_id", "group", "timepoint", "present", "samples"])
    subject_fields = ["subject_id", "group", "timepoint", "rank", "taxon", "baseline_percent", "percent",
                      "change_percentage_points"]
    write_tsv(output / "change_from_baseline_phylum.tsv", phylum_subject, subject_fields)
    write_tsv(output / "change_from_baseline_genus.tsv", genus_subject, subject_fields)
    mean_fields = ["group", "timepoint", "rank", "taxon", "subjects", "mean_baseline_percent", "mean_percent",
                   "mean_change_percentage_points", "median_change_percentage_points", "subjects_increased",
                   "subjects_decreased", "overall_mean_percent"]
    write_tsv(output / "mean_change_phylum.tsv", phylum_rows, mean_fields)
    write_tsv(output / "mean_change_genus.tsv", genus_rows, mean_fields)
    alpha_rows = [{"sample_id": s, "subject_id": design.samples[s]["subject"],
                   "group": design.group_of[design.samples[s]["subject"]], "timepoint": design.samples[s]["timepoint"],
                   **{m: metrics[m].get(s) for m in metrics}} for s in samples]
    write_tsv(output / "alpha_by_sample.tsv", alpha_rows, ["sample_id", "subject_id", "group", "timepoint", *metrics])
    write_tsv(output / "paired_alpha_tests.tsv", tests,
              ["metric", "group", "baseline", "timepoint", "subjects", "median_baseline", "median_timepoint",
               "median_change", "subjects_increased", "subjects_decreased", "v", "p_value", "q_value", "method", "note"])
    write_tsv(output / "permanova.tsv", perm, ["distance", "test", "group", "timepoint", "subjects", "samples",
                                               "permutation", "pseudo_f", "r2", "p_value", "q_value"])
    summary.update({
        "status": "AVAILABLE", "reason": "",
        "subjects": len(design.subjects), "samples": len(samples),
        "subjects_per_group": {g: len(design.subjects_in(g)) for g in design.groups},
        "groups": design.groups, "group_between_subjects": design.group_between_subjects,
        "timepoints": design.timepoints, "timepoint_order_source": design.order_source,
        "baseline": design.baseline, "subjects_without_baseline": design.no_baseline,
        "missing_subject_timepoints": [{"subject_id": s, "timepoint": t} for s, t in design.missing],
        "alpha_rarefaction_depth": depth, "alpha_metrics": list(metrics),
        "distances": sorted({r["distance"] for r in perm}),
        "permutations": permutations, "seed": seed,
        "paired_tests": len(tests), "paired_tests_q_below_0_05": sum(1 for t in tests if (t.get("q_value") or 1) < 0.05),
        "permanova": [{k: r.get(k) for k in ("distance", "test", "group", "timepoint", "subjects", "pseudo_f", "r2",
                                              "p_value", "q_value")} for r in perm],
        "warnings": design.warnings,
    })
    (output / "longitudinal_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (output / "longitudinal.html").write_text(render(design, summary, phylum_rows, genus_rows, metrics, tests, perm),
                                              encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--feature-table", type=Path, required=True)
    parser.add_argument("--taxonomy", type=Path)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--subject-column", default="subject_id")
    parser.add_argument("--timepoint-column", default="timepoint")
    parser.add_argument("--timepoint-order", default="", help="comma-separated, earliest first")
    parser.add_argument("--baseline", default="", help="baseline timepoint (default: first in the order)")
    parser.add_argument("--group-order", default="")
    parser.add_argument("--distance-dir", type=Path,
                        help="folder with faith_pd_vector.tsv and *_unifrac_distance_matrix.tsv (optional)")
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--rarefaction-depth", type=int, default=0)
    args = parser.parse_args()
    summary = run(args.feature_table, args.taxonomy, args.metadata, args.output_dir, args.group_column,
                  args.subject_column, args.timepoint_column, split_list(args.timepoint_order), args.baseline,
                  split_list(args.group_order), args.distance_dir, args.permutations, args.seed,
                  args.rarefaction_depth)
    print(json.dumps({k: summary.get(k) for k in ("status", "reason", "subjects", "timepoints")}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
