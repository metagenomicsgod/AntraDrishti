#!/usr/bin/env python3
"""Tree-based diversity view: Faith PD and weighted/unweighted UniFrac from QIIME 2 core metrics.

Reads the plain-text exports of `qiime diversity core-metrics-phylogenetic` (computed on the
rarefied table), draws them with the same dashboard as the other diversity views, and tests the
study groups: PERMANOVA and a dispersion test for each UniFrac distance, a permutation F-test for
Faith PD, and pairwise comparisons with Benjamini-Hochberg adjustment. Tests are run only when
at least two groups have the minimum group size; otherwise the view stays descriptive.
"""

from __future__ import annotations

import argparse
import csv
import html
import json
import random
from collections import Counter
from itertools import combinations
from pathlib import Path

from gmp_diversity_view import cluster_order, pcoa, render
from gmp_group_summary import Groups
from gmp_labels import label_note, short_sample_labels
from gmp_statistics import bh_adjust, one_way_f, permutation_p, pseudo_f

BETA = (("Weighted UniFrac", "weighted"), ("Unweighted UniFrac", "unweighted"))
NO_GROUP = "No group"


def read_vector(path: Path) -> dict[str, float]:
    """QIIME alpha-diversity export: id, value (header line first)."""
    values: dict[str, float] = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        next(rows, None)
        for row in rows:
            if len(row) >= 2 and row[0].strip() and not row[0].startswith("#"):
                values[row[0].strip()] = float(row[1])
    if not values:
        raise ValueError(f"{path}: no values")
    return values


def read_matrix(path: Path) -> tuple[list[str], list[list[float]]]:
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = [row for row in csv.reader(handle, delimiter="\t") if row]
    ids = [value.strip() for value in rows[0][1:]]
    by_id = {row[0].strip(): [float(v) for v in row[1:1 + len(ids)]] for row in rows[1:]}
    if set(by_id) != set(ids):
        raise ValueError(f"{path}: row and column ids differ")
    return ids, [by_id[i] for i in ids]


def subset(ids: list[str], matrix: list[list[float]], keep: list[str]) -> list[list[float]]:
    index = {sample: i for i, sample in enumerate(ids)}
    return [[matrix[index[a]][index[b]] for b in keep] for a in keep]


def dispersion_f(distances: list[list[float]], labels: list[str]) -> tuple[list[float], float]:
    """Distance of each sample to its group medoid, as in gmp_statistics."""
    values = [0.0] * len(labels)
    for group in set(labels):
        ids = [i for i, label in enumerate(labels) if label == group]
        medoid = min(ids, key=lambda c: sum(distances[c][o] for o in ids))
        for i in ids:
            values[i] = distances[i][medoid]
    return values, one_way_f(values, labels)


def tests(faith: list[float], matrices: dict[str, list[list[float]]], labels: list[str], order: list[str],
          permutations: int, seed: int) -> dict:
    rng = random.Random(seed)
    result: dict = {"faith_pd": {}, "unifrac": {}, "pairwise": []}
    f = one_way_f(faith, labels)
    result["faith_pd"] = {"test": "permutation one-way F", "f": f,
                          "p_value": permutation_p(f, lambda x: one_way_f(faith, x), labels, permutations, rng)}
    for name, key in BETA:
        d = matrices[name]
        pf = pseudo_f(d, labels)
        disp, df = dispersion_f(d, labels)
        result["unifrac"][key] = {
            "permanova": {"pseudo_f": pf, "p_value": permutation_p(pf, lambda x: pseudo_f(d, x), labels, permutations, rng)},
            "dispersion_test": {"f": df, "p_value": permutation_p(df, lambda x: one_way_f(disp, x), labels, permutations, rng)},
        }
    pairs = [(a, b) for a, b in combinations(order, 2)]
    if len(pairs) > 1:
        rows = []
        for a, b in pairs:
            idx = [i for i, label in enumerate(labels) if label in (a, b)]
            sub_labels = [labels[i] for i in idx]
            sub_faith = [faith[i] for i in idx]
            fv = one_way_f(sub_faith, sub_labels)
            rows.append({"metric": "Faith PD", "group_1": a, "group_2": b, "statistic": fv,
                         "p_value": permutation_p(fv, lambda x: one_way_f(sub_faith, x), sub_labels, permutations, rng)})
            for name, _ in BETA:
                sub_d = [[matrices[name][i][j] for j in idx] for i in idx]
                pv = pseudo_f(sub_d, sub_labels)
                rows.append({"metric": name, "group_1": a, "group_2": b, "statistic": pv,
                             "p_value": permutation_p(pv, lambda x: pseudo_f(sub_d, x), sub_labels, permutations, rng)})
        for metric in ("Faith PD",) + tuple(name for name, _ in BETA):
            block = [row for row in rows if row["metric"] == metric]
            bh_adjust(block)
        result["pairwise"] = rows
    return result


def calculate(faith_path: Path, weighted: Path, unweighted: Path, metadata: Path | None, group_column: str,
              group_order: list[str] | None, depth: int, tree_qc: dict, permutations: int, seed: int,
              min_group_size: int) -> dict:
    faith_all = read_vector(faith_path)
    matrices_all = {"Weighted UniFrac": read_matrix(weighted), "Unweighted UniFrac": read_matrix(unweighted)}
    groups = None
    if metadata:
        try:
            groups = Groups(metadata, group_column, group_order)
        except ValueError:
            groups = None
    kept = [s for s in matrices_all["Weighted UniFrac"][0] if s in faith_all]
    controls = [s for s in kept if groups and (s in groups.controls or s.split("_")[0] in groups.controls)]
    samples = [s for s in kept if s not in controls]
    group_of = {s: (groups.of(s) if groups else "") or NO_GROUP for s in samples}
    order = [g for g in (groups.order if groups else []) if g in group_of.values()]
    if NO_GROUP in group_of.values():
        order.append(NO_GROUP)
    samples.sort(key=lambda s: (order.index(group_of[s]) if group_of[s] in order else len(order), s))
    sizes = Counter(g for g in group_of.values() if g != NO_GROUP)
    grouped = bool(sizes) and any(n >= 2 for n in sizes.values())
    display = {s: group_of[s] if grouped else "All samples" for s in samples}
    labels = short_sample_labels(samples)
    matrices = {name: subset(ids, matrix, samples) for name, (ids, matrix) in matrices_all.items()}

    alpha = [{"sample_id": s, "label": labels[s], "group": display[s],
              "metadata_group": "" if group_of[s] == NO_GROUP else group_of[s],
              "depth": depth, "faith_pd": faith_all[s]} for s in samples]
    beta = {}
    for name, distances in matrices.items():
        coordinates, explained = pcoa(distances)
        beta[name] = {"explained": explained, "samples": samples, "labels": [labels[s] for s in samples],
                      "distances": distances, "cluster_order": cluster_order(distances),
                      "points": [{"sample_id": s, "label": labels[s], "group": display[s],
                                  "metadata_group": alpha[i]["metadata_group"], "x": p[0], "y": p[1]}
                                 for i, (s, p) in enumerate(zip(samples, coordinates))]}

    tested = [i for i, s in enumerate(samples) if group_of[s] != NO_GROUP]
    test_groups = [g for g in order if g != NO_GROUP]
    reasons = []
    if len(sizes) < 2:
        reasons.append("fewer than two study groups")
    elif min(sizes.values()) < min_group_size:
        small = ", ".join(f"{g} (n={n})" for g, n in sizes.items() if n < min_group_size)
        reasons.append(f"groups below {min_group_size} libraries after rarefaction: {small}")
    if tree_qc and tree_qc.get("valid_for_publication") is False:
        reasons.append("the phylogenetic tree is not valid for publication (see tree QC)")
    statistics = None
    if not reasons:
        statistics = tests([faith_all[samples[i]] for i in tested],
                           {n: [[m[i][j] for j in tested] for i in tested] for n, m in matrices.items()},
                           [group_of[samples[i]] for i in tested], test_groups, permutations, seed)

    if grouped:
        warning = ""
    else:
        warning = ("No replicated study groups among the rarefied libraries, so one descriptive cohort "
                   "distribution is shown.")
    reference = (tree_qc.get("reference") or {}) if tree_qc else {}
    return {
        "samples": len(samples),
        "features": 0,
        "metadata_complete": grouped,
        "group_column": group_column if grouped else None,
        "group_order": test_groups,
        "group_sizes": dict(sizes),
        "display_group_sizes": dict(Counter(display.values())),
        "group_display_mode": "metadata" if grouped else "cohort",
        "group_warning": warning,
        "inferential_allowed": statistics is not None,
        "not_tested_because": reasons,
        "label_note": label_note(samples, labels),
        "depth_note": f" Every library was rarefied to {depth:,} reads before Faith PD and UniFrac were calculated.",
        "alpha_metrics": [["faith_pd", "Faith PD", "Faith phylogenetic diversity", 3]],
        "alpha": alpha,
        "beta": beta,
        "sampling_depth": depth,
        "libraries_rarefied": len(samples),
        "controls_left_out": controls,
        "tree": {"method": tree_qc.get("method") if tree_qc else None,
                 "reference": reference.get("file") or reference.get("name"),
                 "reference_checksum_ok": reference.get("matches_pinned_checksum"),
                 "valid_for_publication": tree_qc.get("valid_for_publication") if tree_qc else None},
        "permutations": permutations,
        "seed": seed,
        "statistics": statistics,
    }


def _p(value: float) -> str:
    return "&lt; 0.001" if value < 0.001 else f"{value:.3f}"


def stats_html(data: dict) -> str:
    """Test results shown above the charts."""
    tree = data["tree"]
    tree_text = (f"{html.escape(str(tree['method'] or 'unknown').upper())} tree"
                 + (f" ({html.escape(str(tree['reference']))})" if tree.get("reference") else ""))
    head = (f'<div class="notice" style="margin:.8rem 1.2rem;border-left-color:#0d5b48;background:#f2f8f5">'
            f'<strong>{data["libraries_rarefied"]} libraries rarefied to {data["sampling_depth"]:,} reads · {tree_text}</strong>'
            "Libraries with fewer reads are left out. Faith PD sums the tree branch lengths of the ASVs present; "
            "unweighted UniFrac compares which lineages are present, weighted UniFrac also their abundance.</div>")
    s = data["statistics"]
    if not s:
        reasons = "; ".join(data["not_tested_because"]) or "no study groups"
        return head + (f'<div class="notice" style="margin:.8rem 1.2rem"><strong>Descriptive only</strong>'
                       f"Group tests were not run: {html.escape(reasons)}.</div>")
    rows = [("Faith PD", "Permutation F-test", s["faith_pd"]["f"], s["faith_pd"]["p_value"], None)]
    for name, key in BETA:
        u = s["unifrac"][key]
        rows.append((name, "PERMANOVA", u["permanova"]["pseudo_f"], u["permanova"]["p_value"],
                     u["dispersion_test"]["p_value"]))
    body = "".join(
        f"<tr><td>{m}</td><td>{t}</td><td>{f:.3f}</td><td><strong>{_p(p)}</strong></td>"
        f"<td>{'' if d is None else _p(d)}</td></tr>" for m, t, f, p, d in rows)
    pair_rows = "".join(
        f"<tr><td>{html.escape(r['metric'])}</td><td>{html.escape(r['group_1'])} vs {html.escape(r['group_2'])}</td>"
        f"<td>{r['statistic']:.3f}</td><td>{_p(r['p_value'])}</td><td><strong>{_p(r['q_value'])}</strong></td></tr>"
        for r in s["pairwise"])
    pairwise = (f'<h3 style="font-size:.95rem;margin:1rem 0 .3rem">Pairwise comparisons</h3>'
                f'<table class="sample-table"><thead><tr><th>Metric</th><th>Groups</th><th>F / pseudo-F</th><th>p</th>'
                f'<th>q (BH, per metric)</th></tr></thead><tbody>{pair_rows}</tbody></table>') if pair_rows else ""
    sizes = ", ".join(f"{html.escape(g)} n={data['group_sizes'][g]}" for g in data["group_order"])
    return head + (
        f'<section style="padding:0 1.2rem"><h2 style="font-size:1.05rem;margin:.6rem 0 .3rem">Group tests</h2>'
        f'<p class="caption" style="min-height:0">{sizes} · {data["permutations"]} permutations (seed {data["seed"]}). '
        "A small dispersion p means the groups differ in spread, which can by itself make PERMANOVA significant. "
        "Associations only; they do not show cause.</p>"
        f'<table class="sample-table"><thead><tr><th>Metric</th><th>Test</th><th>F / pseudo-F</th><th>p</th>'
        f'<th>Dispersion p</th></tr></thead><tbody>{body}</tbody></table>{pairwise}</section>')


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--faith-pd", type=Path, required=True)
    parser.add_argument("--weighted-unifrac", type=Path, required=True)
    parser.add_argument("--unweighted-unifrac", type=Path, required=True)
    parser.add_argument("--tree-qc", type=Path)
    parser.add_argument("--metadata", type=Path)
    parser.add_argument("--group-column", default="group")
    parser.add_argument("--group-order", default="")
    parser.add_argument("--sampling-depth", type=int, required=True)
    parser.add_argument("--permutations", type=int, default=999)
    parser.add_argument("--seed", type=int, default=17)
    parser.add_argument("--min-group-size", type=int, default=3)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--summary", type=Path, required=True)
    a = parser.parse_args()
    metadata = a.metadata if a.metadata and a.metadata.is_file() and a.metadata.name != "metadata_not_provided.csv" else None
    tree_qc = json.loads(a.tree_qc.read_text(encoding="utf-8")) if a.tree_qc and a.tree_qc.is_file() else {}
    order = [g for g in a.group_order.split(",") if g.strip()] or None
    data = calculate(a.faith_pd, a.weighted_unifrac, a.unweighted_unifrac, metadata, a.group_column, order,
                     a.sampling_depth, tree_qc, a.permutations, a.seed, a.min_group_size)
    render(data, a.output, "box", "pcoa", title="Phylogenetic diversity: Faith PD and UniFrac",
           features_label=f"rarefied to {data['sampling_depth']:,} reads", depth_head="Rarefied reads",
           method="Faith PD and UniFrac come from QIIME 2 core-metrics-phylogenetic on the rarefied table and the "
                  "phylogenetic tree; rarefaction is a random draw, so values can shift slightly between runs.",
           stats_html=stats_html(data))
    summary = {k: v for k, v in data.items() if k not in {"alpha", "beta"}}
    summary["faith_pd_by_group"] = {
        g: sorted(r["faith_pd"] for r in data["alpha"] if r["metadata_group"] == g) for g in data["group_order"]}
    a.summary.parent.mkdir(parents=True, exist_ok=True)
    a.summary.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps({"libraries": data["samples"], "groups": data["group_sizes"],
                      "tested": data["inferential_allowed"]}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
