#!/usr/bin/env python3
"""16S phylogeny helpers: off-target screen, tree QC and the publication tree figure.

Subcommands
  offtarget  list mitochondria, chloroplast, eukaryote and phylum-unassigned ASVs
  summarise  prune the placement tree to study ASVs and write tree QC
  figure     genus-level tree figure (real branch lengths) with abundance rings + iTOL files

Standard library only, so it runs in any pipeline environment.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import html
import json
import math
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gmp_diversity_view import read_groups, read_table  # noqa: E402

OFFTARGET_CLASSES = ("mitochondria", "chloroplast", "eukaryota", "unassigned")
# Above this share of phylum-unassigned reads the taxonomy step has most likely failed (gut stool 16S
# normally classifies >95% of reads to phylum), so the tree is not marked valid for publication.
UNASSIGNED_MAX_SHARE = 0.2
NOT_A_GENUS = ("uncultured", "unidentified", "unknown", "metagenome", "unclassified", "incertae")
SEPP_REFERENCES = {
    "sepp-refs-silva-128.qza": "SILVA 128 SEPP reference (QIIME 2 data resources)",
    "sepp-refs-gg-13-8.qza": "Greengenes 13_8 99% SEPP reference (QIIME 2 data resources)",
}
# SHA-256 of the files served by data.qiime2.org/classifiers/sepp-ref-dbs/ (recorded 2026-12-12).
SEPP_SHA256 = {
    "sepp-refs-silva-128.qza": "d2806713f1a4f7daf51a26a403c726bbfa1d63db511b4be6f1e497acec0a4950",
    "sepp-refs-gg-13-8.qza": "e252b83d7d5fbf2a9e14e594768e3578b33b557c34e22b6abc83b324689b1360",
}
# Categorical slots in fixed order (validated palette); "Other phyla" is neutral grey.
PHYLUM_COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2"]
OTHER_COLOUR = "#9c9c9c"


# ---------------------------------------------------------------- taxonomy
def load_taxonomy(path: Path) -> dict[str, str]:
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            feature = (row.get("feature_id") or row.get("Feature ID") or "").strip()
            if feature and not feature.startswith("#"):
                result[feature] = (row.get("consensus_taxonomy") or row.get("Taxon") or "").strip()
    return result


def ranks(taxon: str) -> dict[str, str]:
    out = {}
    for part in taxon.split(";"):
        part = part.strip()
        if len(part) > 3 and part[1:3] == "__":
            out[part[0]] = part[3:].strip()
    return out


def offtarget_class(taxon: str) -> str | None:
    low = taxon.lower()
    if "mitochondria" in low:
        return "mitochondria"
    if "chloroplast" in low:
        return "chloroplast"
    if "eukaryota" in low:
        return "eukaryota"
    phylum = ranks(taxon).get("p", "")
    if not low or low.startswith("unassigned") or not phylum or phylum.lower() in ("unassigned", "unclassified"):
        return "unassigned"
    return None


def _named(value: str) -> bool:
    return bool(value) and not any(word in value.lower() for word in NOT_A_GENUS)


def genus_label(taxon: str) -> str:
    """Genus name, or '<Family> (unnamed genus)' when only the family is named; '' otherwise."""
    r = ranks(taxon)
    if _named(r.get("g", "")):
        return r["g"]
    if _named(r.get("f", "")):
        return f"{r['f']} (unnamed genus)"
    return ""


# ---------------------------------------------------------------- newick
def parse_newick(text: str) -> dict:
    """Iterative Newick parser (deep placement trees overflow recursion)."""
    text = text.strip()
    if text.endswith(";"):
        text = text[:-1]
    root = {"name": "", "length": 0.0, "children": []}
    stack, cur, i, n = [], root, 0, len(text)
    while i < n:
        ch = text[i]
        if ch == "(":
            child = {"name": "", "length": 0.0, "children": []}
            cur["children"].append(child); stack.append(cur); cur = child; i += 1
        elif ch == ",":
            child = {"name": "", "length": 0.0, "children": []}
            stack[-1]["children"].append(child); cur = child; i += 1
        elif ch == ")":
            cur = stack.pop(); i += 1
        elif ch == "[":
            i = text.index("]", i) + 1
        elif ch == ":":
            j = i + 1
            while j < n and text[j] not in ",();[":
                j += 1
            try:
                cur["length"] = float(text[i + 1:j])
            except ValueError:
                cur["length"] = 0.0
            i = j
        elif ch in " \t\r\n":
            i += 1
        elif ch == "'":
            j, name = i + 1, []
            while j < n:
                if text[j] == "'" and j + 1 < n and text[j + 1] == "'":
                    name.append("'"); j += 2
                elif text[j] == "'":
                    break
                else:
                    name.append(text[j]); j += 1
            cur["name"] = "".join(name); i = j + 1
        else:
            j = i
            while j < n and text[j] not in ",():;[":
                j += 1
            cur["name"] = text[i:j].strip(); i = j
    return root


def walk(root: dict) -> list[dict]:
    order, stack = [], [root]
    while stack:
        node = stack.pop(); order.append(node); stack.extend(node["children"])
    return order


def tips(root: dict) -> list[dict]:
    return [node for node in walk(root) if not node["children"]]


def prune(root: dict, keep: set[str]) -> dict | None:
    """Keep only named tips; collapse single-child nodes, summing branch lengths."""
    order = walk(root)
    dropped = set()
    for node in reversed(order):
        if not node["children"]:
            if node["name"] not in keep:
                dropped.add(id(node))
            continue
        kids = []
        for child in node["children"]:
            if id(child) in dropped:
                continue
            if len(child["children"]) == 1:
                grand = child["children"][0]
                grand["length"] += child["length"]
                child = grand
            kids.append(child)
        node["children"] = kids
        if not kids:
            dropped.add(id(node))
    if id(root) in dropped:
        return None
    while len(root["children"]) == 1:
        root = root["children"][0]
        root["length"] = 0.0
    return root


def _label(name: str) -> str:
    if name and any(ch in name for ch in " ,():;[]'"):
        return "'" + name.replace("'", "''") + "'"
    return name


def to_newick(root: dict) -> str:
    out, stack = [], [(root, 0)]
    while stack:
        node, state = stack.pop()
        if state == 0 and node["children"]:
            out.append("(")
            stack.append((node, 1))
            for k, child in enumerate(reversed(node["children"])):
                stack.append((child, 0))
                if k < len(node["children"]) - 1:
                    stack.append((None, 2))
        elif state == 2:
            out.append(",")
        else:
            if state == 1:
                out.append(")")
            out.append(_label(node["name"]) + (f":{node['length']:.6g}" if node is not root else ""))
    return "".join(out) + ";"


def depths(root: dict) -> dict[int, float]:
    result, stack = {id(root): 0.0}, [root]
    while stack:
        node = stack.pop()
        for child in node["children"]:
            result[id(child)] = result[id(node)] + child["length"]
            stack.append(child)
    return result


# ---------------------------------------------------------------- helpers
def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def feature_totals(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    return read_table(path)


# ---------------------------------------------------------------- offtarget
def offtarget(taxonomy: Path, ids_out: Path, summary_out: Path, exclude: bool = True) -> dict:
    tax = load_taxonomy(taxonomy)
    classes = {feature: offtarget_class(taxon) for feature, taxon in tax.items()}
    flagged = {feature: cls for feature, cls in classes.items() if cls}
    ids_out.parent.mkdir(parents=True, exist_ok=True)
    with ids_out.open("w", encoding="utf-8", newline="") as handle:
        handle.write("feature-id\tofftarget_class\n")
        if exclude:
            for feature in sorted(flagged):
                handle.write(f"{feature}\t{flagged[feature]}\n")
    counts = Counter(flagged.values())
    result = {"excluded": exclude, "asvs_classified": len(tax),
              "flagged": {cls: counts.get(cls, 0) for cls in OFFTARGET_CLASSES},
              "flagged_total": len(flagged)}
    summary_out.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


# ---------------------------------------------------------------- name vs tree
# An ASV is flagged when the smallest clade around it holding at least CONFLICT_MIN_NEIGHBOURS other
# phylum-classified ASVs is dominated (>= CONFLICT_MIN_SUPPORT) by a phylum other than its own name.
CONFLICT_MIN_NEIGHBOURS = 5
CONFLICT_MIN_SUPPORT = 0.8
CONFLICT_COLUMNS = ["feature_id", "genus", "assigned_phylum", "tree_clade_phylum", "clade_support",
                    "clade_classified_asvs", "reads"]


def placement_conflicts(root: dict | None, taxonomy: dict[str, str]) -> dict[str, dict]:
    """ASVs whose tree neighbourhood belongs to a different phylum than their taxonomy says."""
    if not root:
        return {}
    phylum = {}
    for node in tips(root):
        p = ranks(taxonomy.get(node["name"], "")).get("p", "")
        if p and p.lower() not in ("unassigned", "unclassified"):
            phylum[node["name"]] = p
    order = walk(root)
    parent = {id(child): node for node in order for child in node["children"]}
    counts: dict[int, Counter] = {}
    for node in reversed(order):  # children before parents
        if node["children"]:
            total = Counter()
            for child in node["children"]:
                total.update(counts[id(child)])
            counts[id(node)] = total
        else:
            p = phylum.get(node["name"])
            counts[id(node)] = Counter({p: 1}) if p else Counter()
    result = {}
    for tip in tips(root):
        own = phylum.get(tip["name"])
        if not own:
            continue
        node, others = tip, Counter()
        while id(node) in parent:
            node = parent[id(node)]
            others = counts[id(node)].copy()
            others[own] -= 1
            if sum(others.values()) >= CONFLICT_MIN_NEIGHBOURS:
                break
        n = sum(others.values())
        if n < CONFLICT_MIN_NEIGHBOURS:
            continue
        clade_phylum, k = others.most_common(1)[0]
        if clade_phylum != own and k / n >= CONFLICT_MIN_SUPPORT:
            result[tip["name"]] = {"assigned_phylum": own, "tree_clade_phylum": clade_phylum,
                                   "clade_support": round(k / n, 3), "clade_classified_asvs": n}
    return result


def write_conflicts(path: Path, conflicts: dict[str, dict], taxonomy: dict[str, str], reads: dict[str, float]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(CONFLICT_COLUMNS)
        for feature, c in sorted(conflicts.items(), key=lambda kv: -reads.get(kv[0], 0.0)):
            writer.writerow([feature, genus_label(taxonomy.get(feature, "")) or "", c["assigned_phylum"],
                             c["tree_clade_phylum"], c["clade_support"], c["clade_classified_asvs"],
                             f"{reads.get(feature, 0.0):.0f}"])


# ---------------------------------------------------------------- summarise
def summarise(tree: Path, full_table: Path, tree_table: Path, offtarget_ids: Path, offtarget_summary: Path,
              method: str, reference: Path | None, multi_region: bool,
              asv_newick: Path, long_branches: Path, qc_out: Path,
              taxonomy: Path | None = None, conflicts_out: Path | None = None) -> dict:
    root = parse_newick(tree.read_text(encoding="utf-8"))
    total_tips = len(tips(root))
    _, full = feature_totals(full_table)
    _, kept = feature_totals(tree_table)
    reads = {f: sum(v) for f, v in full.items()}
    off_ids = {}
    with offtarget_ids.open(encoding="utf-8") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            off_ids[row["feature-id"]] = row["offtarget_class"]
    off = json.loads(offtarget_summary.read_text(encoding="utf-8"))
    tree_input = [f for f in full if f not in off_ids]
    asv_root = prune(root, set(kept)) if kept else None
    placed = {node["name"] for node in tips(asv_root)} if asv_root else set()
    unplaced = [f for f in tree_input if f not in placed]
    asv_newick.parent.mkdir(parents=True, exist_ok=True)
    asv_newick.write_text(to_newick(asv_root) if asv_root else ";", encoding="utf-8")

    pendant = sorted((node["length"], node["name"]) for node in tips(asv_root)) if asv_root else []
    lengths = [value for value, _ in pendant]
    threshold = None
    long_rows = []
    if lengths:
        med = statistics.median(lengths)
        mad = statistics.median(abs(x - med) for x in lengths) * 1.4826
        threshold = max(0.5, med + 10 * mad)
        long_rows = [(name, value) for value, name in pendant if value > threshold]
    with long_branches.open("w", encoding="utf-8", newline="") as handle:
        handle.write("feature_id\tterminal_branch_length\treads\n")
        for name, value in sorted(long_rows, key=lambda r: -r[1]):
            handle.write(f"{name}\t{value:.6g}\t{reads.get(name, 0):.0f}\n")

    total_reads = sum(reads.values()) or 1.0
    off_reads = Counter()
    for feature, cls in off_ids.items():
        off_reads[cls] += reads.get(feature, 0.0)
    input_reads = sum(reads[f] for f in tree_input) or 1.0
    placed_reads = sum(reads.get(f, 0.0) for f in placed)
    reasons, warnings = [], []
    if method == "denovo" and multi_region:
        reasons.append("De novo alignment of ASVs from different 16S regions (Ion AmpliSeq panel) is not "
                       "phylogenetically meaningful. Install a SEPP reference and rerun.")
    if len(placed) < 3:
        reasons.append("Fewer than three ASVs are in the tree.")
    if placed_reads / input_reads < 0.8:
        warnings.append(f"Only {placed_reads / input_reads:.0%} of on-target reads are in the tree.")
    if off_reads.get("unassigned", 0.0) / total_reads > UNASSIGNED_MAX_SHARE:
        reasons.append(f"{off_reads['unassigned'] / total_reads:.0%} of reads have no phylum in the taxonomy and were "
                       "left out of the tree, so tree-based diversity (UniFrac, Faith's PD) misses them. Check the "
                       "taxonomy step (classifier, database, primers) before using these results.")
    if sum(off_reads.values()) / total_reads > 0.1:
        warnings.append(f"{sum(off_reads.values()) / total_reads:.0%} of reads are off-target "
                        "(mitochondria, chloroplast, eukaryote or phylum-unassigned).")
    if long_rows:
        warnings.append(f"{len(long_rows)} ASVs sit on very long terminal branches; check them for "
                        "non-16S sequence or chimeras (long_branch_asvs.tsv).")
    conflicts = None
    if taxonomy and taxonomy.is_file():
        tax = load_taxonomy(taxonomy)
        conflicts = placement_conflicts(asv_root, tax)
        if conflicts_out:
            write_conflicts(conflicts_out, conflicts, tax, reads)
        if conflicts:
            share = sum(reads.get(f, 0.0) for f in conflicts) / (placed_reads or 1.0)
            warnings.append(f"{len(conflicts)} ASVs ({share:.1%} of tree reads) sit in a clade of a different phylum "
                            "than their taxonomy; the name or the placement is doubtful (taxonomy_tree_conflicts.tsv).")
    ref = None
    if reference and reference.is_file():
        digest = sha256(reference)
        pinned = SEPP_SHA256.get(reference.name)
        ref = {"file": reference.name, "name": SEPP_REFERENCES.get(reference.name, reference.name),
               "sha256": digest, "matches_pinned_checksum": (digest == pinned) if pinned else None}
        if pinned and digest != pinned:
            reasons.append(f"The SEPP reference checksum does not match the pinned value for {reference.name}.")
    qc = {
        "method": method,
        "method_text": ("SEPP fragment insertion into a full-length 16S reference tree (q2-fragment-insertion)"
                        if method == "sepp" else "De novo MAFFT alignment and FastTree, midpoint rooted (q2-phylogeny)"),
        "reference": ref,
        "multi_region": multi_region,
        "asvs_total": len(full),
        "reads_total": round(total_reads),
        "offtarget": {"excluded": off.get("excluded", True),
                      "asvs": off.get("flagged", {}),
                      "reads": {cls: round(off_reads.get(cls, 0)) for cls in OFFTARGET_CLASSES}},
        "asvs_tree_input": len(tree_input),
        "asvs_in_tree": len(placed),
        "asvs_unplaced": len(unplaced),
        "reads_unplaced": round(sum(reads.get(f, 0.0) for f in unplaced)),
        "on_target_reads_in_tree": round(placed_reads / input_reads, 4),
        "reference_tips_in_full_tree": max(0, total_tips - len(placed)) if method == "sepp" else 0,
        "terminal_branch_median": round(statistics.median(lengths), 5) if lengths else None,
        "long_branch_threshold": round(threshold, 4) if threshold else None,
        "long_branch_asvs": len(long_rows),
        "taxonomy_conflict_asvs": len(conflicts) if conflicts is not None else None,
        "taxonomy_conflict_reads_share": (round(sum(reads.get(f, 0.0) for f in conflicts) / (placed_reads or 1.0), 4)
                                          if conflicts is not None else None),
        "taxonomy_conflict_rule": (f"smallest clade with >= {CONFLICT_MIN_NEIGHBOURS} other classified ASVs, "
                                   f">= {CONFLICT_MIN_SUPPORT:.0%} of them in another phylum"),
        "valid_for_publication": not reasons,
        "reasons": reasons,
        "warnings": warnings,
    }
    qc_out.write_text(json.dumps(qc, indent=2), encoding="utf-8")
    return qc


# ---------------------------------------------------------------- figure
def genus_summary(asv_tree: dict, taxonomy: dict[str, str], samples: list[str], table: dict[str, list[float]],
                  groups: dict[str, str], group_order: list[str] | None = None) -> tuple[dict, dict]:
    in_tree = {node["name"] for node in tips(asv_tree)}
    sample_totals = [sum(col) for col in zip(*table.values())] if table else []
    per_genus = defaultdict(lambda: {"reads": [0.0] * len(samples), "asvs": 0, "phyla": Counter(), "rep": None, "rep_reads": -1.0})
    no_genus_asvs, no_genus_reads, tree_reads = 0, 0.0, 0.0
    for feature in in_tree:
        values = table.get(feature)
        if values is None:
            continue
        total = sum(values); tree_reads += total
        genus = genus_label(taxonomy.get(feature, ""))
        if not genus:
            no_genus_asvs += 1; no_genus_reads += total
            continue
        entry = per_genus[genus]
        entry["reads"] = [a + b for a, b in zip(entry["reads"], values)]
        entry["asvs"] += 1
        entry["phyla"][ranks(taxonomy.get(feature, "")).get("p", "Unknown")] += total
        if total > entry["rep_reads"]:
            entry["rep"], entry["rep_reads"] = feature, total
    present = {g for g in groups.values() if g}
    # The study's group order (as in every other chart), then any remaining groups alphabetically.
    group_names = [g for g in (group_order or []) if g in present] + sorted(present - set(group_order or []))
    genera = {}
    for genus, entry in per_genus.items():
        rel = [r / t if t else 0.0 for r, t in zip(entry["reads"], sample_totals)]
        by_group = {}
        for group in group_names:
            idx = [i for i, s in enumerate(samples) if groups.get(s) == group]
            by_group[group] = sum(rel[i] for i in idx) / len(idx) if idx else 0.0
        genera[genus] = {
            "rep": entry["rep"], "asvs": entry["asvs"], "reads": round(sum(entry["reads"])),
            "phylum": entry["phyla"].most_common(1)[0][0] if entry["phyla"] else "Unknown",
            "mean": sum(rel) / len(rel) if rel else 0.0,
            "prevalence": sum(1 for v in entry["reads"] if v > 0) / len(samples) if samples else 0.0,
            "groups": by_group,
        }
    info = {"groups": group_names, "asvs_without_genus": no_genus_asvs,
            "reads_without_genus_share": round(no_genus_reads / tree_reads, 4) if tree_reads else 0.0}
    return genera, info


def phylum_colours(genera: dict) -> dict[str, str]:
    reads = Counter()
    for entry in genera.values():
        reads[entry["phylum"]] += entry["reads"]
    ranked = [p for p, _ in reads.most_common()]
    colours = {p: PHYLUM_COLOURS[i] for i, p in enumerate(ranked[:len(PHYLUM_COLOURS)])}
    for p in ranked[len(PHYLUM_COLOURS):]:
        colours[p] = OTHER_COLOUR
    return colours


def compact(node: dict) -> list:
    """[name, length, children] nested lists for the page."""
    out, stack, built = None, [(node, 0)], {}
    order = walk(node)
    for item in reversed(order):
        built[id(item)] = [item["name"], round(item["length"], 6), [built[id(c)] for c in item["children"]]]
    out = built[id(node)]
    return out


def write_itol(directory: Path, genus_tree: dict, genera: dict, colours: dict, groups: list[str]) -> list[str]:
    directory.mkdir(parents=True, exist_ok=True)
    written = []
    (directory / "genus_tree.nwk").write_text(to_newick(genus_tree), encoding="utf-8"); written.append("genus_tree.nwk")
    strip = ["DATASET_COLORSTRIP", "SEPARATOR TAB", "DATASET_LABEL\tPhylum", "COLOR\t#666666", "LEGEND_TITLE\tPhylum",
             "LEGEND_SHAPES\t" + "\t".join("1" for _ in set(colours.values())),
             "LEGEND_COLORS\t" + "\t".join(dict.fromkeys(colours.values())),
             "LEGEND_LABELS\t" + "\t".join(dict.fromkeys(p if c != OTHER_COLOUR else "Other phyla" for p, c in colours.items())),
             "DATA"]
    strip += [f"{g}\t{colours[e['phylum']]}\t{e['phylum']}" for g, e in genera.items()]
    (directory / "phylum_colorstrip.txt").write_text("\n".join(strip) + "\n", encoding="utf-8"); written.append("phylum_colorstrip.txt")
    bars = ["DATASET_SIMPLEBAR", "SEPARATOR TAB", "DATASET_LABEL\tMean relative abundance (%)", "COLOR\t#257de0", "DATA"]
    bars += [f"{g}\t{e['mean'] * 100:.4f}" for g, e in genera.items()]
    (directory / "mean_abundance_bars.txt").write_text("\n".join(bars) + "\n", encoding="utf-8"); written.append("mean_abundance_bars.txt")
    if groups:
        heat = ["DATASET_HEATMAP", "SEPARATOR TAB", "DATASET_LABEL\tMean relative abundance by group (log10 %)",
                "COLOR\t#257de0", "FIELD_LABELS\t" + "\t".join(groups), "COLOR_MIN\t#cce3fd", "COLOR_MAX\t#0e3d7e", "DATA"]
        for g, e in genera.items():
            heat.append(g + "\t" + "\t".join(f"{math.log10(max(e['groups'][x] * 100, 1e-4)):.3f}" for x in groups))
        (directory / "group_heatmap.txt").write_text("\n".join(heat) + "\n", encoding="utf-8"); written.append("group_heatmap.txt")
    return written


def figure(newick: Path, taxonomy_path: Path, feature_table: Path, metadata: Path | None, group_column: str,
           qc_path: Path | None, output: Path, genus_table: Path, itol_dir: Path, top: int,
           merge_summary: Path | None = None, group_order: str = "") -> dict:
    asv_tree = parse_newick(newick.read_text(encoding="utf-8"))
    order: list[str] = []
    if metadata:
        try:  # same order as the study-group summary: --group-order, else first appearance in the sheet
            from gmp_group_summary import Groups
            order = Groups(metadata, group_column, [g for g in group_order.split(",") if g.strip()] or None).order
        except (ImportError, ValueError):
            order = []
    taxonomy = load_taxonomy(taxonomy_path)
    samples, table = read_table(feature_table)
    groups, complete = read_groups(metadata, samples, group_column)
    if not complete and metadata:
        # Library columns (e.g. SAMPLE_16S) against biological-sample metadata.
        by_id, _ = read_groups(metadata, sorted({s.split("_")[0] for s in samples}), group_column)
        groups = {s: groups.get(s) or by_id.get(s.split("_")[0], "") for s in samples}
        complete = all(groups.values())
    if not complete:
        groups = {s: "" for s in samples}
    qc = json.loads(qc_path.read_text(encoding="utf-8")) if qc_path and qc_path.is_file() else {}
    genera, info = genus_summary(asv_tree, taxonomy, samples, table, groups, order)
    conflicts = placement_conflicts(asv_tree, taxonomy)
    conflict_asvs = Counter(genus_label(taxonomy.get(f, "")) for f in conflicts)
    for genus, entry in genera.items():
        # The figure draws the representative ASV, so its own placement decides the mark.
        rep = conflicts.get(entry["rep"])
        entry["conflict"] = ({"tree_phylum": rep["tree_clade_phylum"], "support": rep["clade_support"],
                              "neighbours": rep["clade_classified_asvs"]} if rep else None)
        entry["conflict_asvs"] = conflict_asvs.get(genus, 0)
    reps = {entry["rep"]: genus for genus, entry in genera.items()}
    genus_tree = prune(asv_tree, set(reps)) if reps else None
    if genus_tree:
        for node in tips(genus_tree):
            node["name"] = reps[node["name"]]
    colours = phylum_colours(genera)
    with genus_table.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["genus", "phylum", "asvs", "reads", "mean_relative_abundance", "prevalence",
                         "representative_asv", "representative_tree_clade_phylum", "asvs_in_other_phylum_clade"]
                        + [f"mean_relative_abundance_{g}" for g in info["groups"]])
        for genus, e in sorted(genera.items(), key=lambda kv: -kv[1]["mean"]):
            writer.writerow([genus, e["phylum"], e["asvs"], e["reads"], f"{e['mean']:.6g}", f"{e['prevalence']:.4g}",
                             e["rep"], (e["conflict"] or {}).get("tree_phylum", ""), e["conflict_asvs"]]
                            + [f"{e['groups'][g]:.6g}" for g in info["groups"]])
    itol_files = write_itol(itol_dir, genus_tree, genera, colours, info["groups"]) if genus_tree else []
    data = {
        "tree": compact(genus_tree) if genus_tree else None,
        "genera": {g: {k: e[k] for k in ("phylum", "asvs", "reads", "mean", "prevalence", "groups", "conflict", "conflict_asvs")}
                   for g, e in genera.items()},
        "colours": colours, "other": OTHER_COLOUR, "groups": info["groups"], "group_column": group_column if complete else "",
        "top": top, "qc": qc, "samples": len(samples),
        "asvs_without_genus": info["asvs_without_genus"], "reads_without_genus_share": info["reads_without_genus_share"],
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(render_page(data), encoding="utf-8")
    result = {"figure": output.name, "genera": len(genera), "default_genera_shown": min(top, len(genera)),
              "genera_placed_in_other_phylum": sorted(g for g, e in genera.items() if e["conflict"]),
              "groups": info["groups"], "asvs_without_genus": info["asvs_without_genus"],
              "reads_without_genus_share": info["reads_without_genus_share"], "itol_files": itol_files,
              "genus_table": genus_table.name}
    if merge_summary:
        summary = json.loads(merge_summary.read_text(encoding="utf-8")) if merge_summary.is_file() else {}
        summary["tree_figure"] = result
        summary["tree_qc"] = qc
        merge_summary.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return result


def render_page(data: dict) -> str:
    payload = json.dumps(data, separators=(",", ":")).replace("</", "<\\/")
    qc = data.get("qc") or {}
    method = html.escape(qc.get("method_text", "Phylogenetic tree"))
    ref = qc.get("reference") or {}
    ref_text = f" · {html.escape(ref.get('name', ''))}" if ref else ""
    banner = ""
    if qc and not qc.get("valid_for_publication", True):
        banner = ('<div class="banner bad"><strong>Not suitable for publication.</strong> '
                  + " ".join(html.escape(r) for r in qc.get("reasons", [])) + "</div>")
    elif qc.get("warnings"):
        banner = '<div class="banner warn">' + " ".join(html.escape(w) for w in qc["warnings"]) + "</div>"
    return f"""<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>AntraDrishti 16S phylogenetic tree</title><style>
:root{{--ink:#191919;--muted:#666;--line:#e3e3e3;--wash:#f9f9f9}}*{{box-sizing:border-box}}
body{{margin:0;font:13px/1.45 Arial,"Helvetica Neue",sans-serif;color:var(--ink);background:#fff}}
header{{padding:12px 16px;border-bottom:1px solid var(--line)}}h1{{font:600 17px/1.2 Georgia,serif;margin:0 0 4px}}
.meta{{color:var(--muted);font-size:12px}}.controls{{display:flex;flex-wrap:wrap;gap:8px 14px;align-items:center;padding:10px 16px;border-bottom:1px solid var(--line)}}
.controls label{{color:var(--muted);font-size:12px;display:flex;gap:5px;align-items:center}}select,button,input[type=search]{{font:inherit;border:1px solid #ccc;border-radius:4px;background:#fff;padding:4px 8px;color:var(--ink)}}
button{{cursor:pointer}}.seg button.active{{background:var(--ink);color:#fff;border-color:var(--ink)}}.spacer{{flex:1}}
.banner{{margin:10px 16px 0;padding:8px 12px;border-radius:4px;font-size:12px}}.banner.bad{{background:#fdecec;border:1px solid #dc3c3d}}.banner.warn{{background:#fff6e0;border:1px solid #f2a600}}
#wrap{{overflow:auto;padding:8px 16px}}svg{{display:block;margin:0 auto}}
#tip{{position:fixed;pointer-events:none;background:#fff;border:1px solid #ccc;border-radius:4px;padding:6px 8px;font-size:12px;box-shadow:0 2px 8px rgba(0,0,0,.12);display:none;max-width:280px;z-index:5}}
.caption{{padding:4px 16px 12px;color:var(--muted);font-size:12px;max-width:1100px}}details{{padding:0 16px 16px}}table{{border-collapse:collapse;font-size:12px}}th,td{{border-bottom:1px solid var(--line);padding:3px 8px;text-align:right}}th:first-child,td:first-child,td:nth-child(2),th:nth-child(2){{text-align:left}}
</style></head><body>
<header><h1>16S phylogenetic tree <span class="meta">genus level · one representative ASV per genus (or unnamed genus within a family) · true branch lengths</span></h1>
<div class="meta">{method}{ref_text}</div></header>{banner}
<div class="controls">
<span class="seg"><button data-layout="circular" class="active">Circular</button><button data-layout="rectangular">Rectangular</button></span>
<label>Genera <select id="top"><option>25</option><option>50</option><option>75</option><option>100</option><option>150</option><option value="0">All</option></select></label>
<label>Choose by <select id="rankby"><option value="mean">mean abundance</option><option value="prevalence">prevalence</option></select></label>
<label><input type="checkbox" id="r-abund" checked> abundance</label><label><input type="checkbox" id="r-prev" checked> prevalence</label><label id="r-group-l"><input type="checkbox" id="r-group" checked> groups</label>
<input type="search" id="search" placeholder="Highlight genus or phylum">
<span class="spacer"></span><button id="svg-dl">Download SVG</button><button id="png-dl">Download PNG</button></div>
<div id="wrap"><svg id="fig" xmlns="http://www.w3.org/2000/svg" role="img" aria-label="Genus-level phylogenetic tree"></svg></div>
<p class="caption" id="caption"></p>
<details><summary>Table of the genera shown</summary><div id="table"></div></details>
<div id="tip"></div>
<script>
const D={payload};
const NS='http://www.w3.org/2000/svg',RAMP=['#cce3fd','#9dc8f7','#6aabf1','#338ced','#2370cd','#1757ac','#0e3d7e'];
let layout='circular',query='';const topSel=document.getElementById('top');topSel.value=String([25,50,75,100,150].includes(D.top)?D.top:50);
function el(n,a={{}},t){{const e=document.createElementNS(NS,n);for(const k in a)e.setAttribute(k,a[k]);if(t!=null)e.textContent=t;return e}}
function pct(v){{return v>=0.1?(v*100).toFixed(1)+'%':v>=0.001?(v*100).toFixed(2)+'%':v>0?(v*100).toPrecision(2)+'%':'0%'}}
function heat(v){{if(!(v>0))return '#efefef';const l=Math.log10(v*100),t=Math.max(0,Math.min(1,(l+3)/4));return RAMP[Math.min(RAMP.length-1,Math.floor(t*RAMP.length))]}}
function ital(g){{return g.endsWith('(unnamed genus)')?'normal':'italic'}}
function colour(g){{const p=D.genera[g].phylum;return D.colours[p]||D.other}}
function build(n){{return{{name:n[0],len:n[1],children:n[2].map(build)}}}}
function prune(n,keep){{if(!n.children.length)return keep.has(n.name)?{{name:n.name,len:n.len,children:[]}}:null;const k=n.children.map(c=>prune(c,keep)).filter(Boolean);if(!k.length)return null;if(k.length===1){{k[0].len+=n.len;return k[0]}}return{{name:n.name,len:n.len,children:k}}}}
function count(n){{return n.children.length?n.children.reduce((s,c)=>s+count(c),0):1}}
function ladder(n){{n.children.forEach(ladder);n.children.sort((a,b)=>count(a)-count(b))}}
function chosen(){{const by=document.getElementById('rankby').value,all=Object.keys(D.genera).sort((a,b)=>D.genera[b][by]-D.genera[a][by]||D.genera[b].mean-D.genera[a].mean),n=+topSel.value;return new Set(n?all.slice(0,n):all)}}
function lay(root){{const leaves=[];(function w(n,d){{n.depth=d;if(!n.children.length)leaves.push(n);n.children.forEach(c=>w(c,d+c.len))}})(root,0);leaves.forEach((l,i)=>l.order=i);(function o(n){{if(n.children.length){{n.children.forEach(o);n.order=(n.children[0].order+n.children[n.children.length-1].order)/2}}}})(root);const maxD=Math.max(...leaves.map(l=>l.depth),1e-9);return{{leaves,maxD}}}}
function niceScale(maxD){{const target=maxD/5,p=Math.pow(10,Math.floor(Math.log10(target))),m=target/p;return(m>=5?5:m>=2?2:1)*p}}
function hover(e,g){{const x=D.genera[g],tip=document.getElementById('tip');let h='<strong>'+g+'</strong><br>'+x.phylum+'<br>Mean relative abundance '+pct(x.mean)+'<br>Prevalence '+Math.round(x.prevalence*100)+'% of '+D.samples+' samples<br>'+x.asvs+' ASVs · '+x.reads.toLocaleString()+' reads';D.groups.forEach(k=>h+='<br>'+k+': '+pct(x.groups[k]));if(x.conflict)h+='<br><strong>⚠ Tree places this ASV among '+x.conflict.tree_phylum+'</strong> ('+Math.round(x.conflict.support*100)+'% of '+x.conflict.neighbours+' nearest classified ASVs); the name or the placement is doubtful.';else if(x.conflict_asvs)h+='<br>'+x.conflict_asvs+' of its ASVs sit in a clade of another phylum.';tip.innerHTML=h;tip.style.display='block';tip.style.left=Math.min(innerWidth-290,e.clientX+12)+'px';tip.style.top=(e.clientY+12)+'px'}}
function unhover(){{document.getElementById('tip').style.display='none'}}
function hit(g){{if(!query)return false;return g.toLowerCase().includes(query)||D.genera[g].phylum.toLowerCase().includes(query)}}
function lab(g){{return D.genera[g].conflict?g+' ⚠':g}}
function labelWidth(svg,shown,size){{/* widest label actually drawn, so labels never run into the colour columns */const t=el('text',{{'font-size':size,'font-style':'italic','font-weight':'bold'}});svg.append(t);let w=0;[...shown].forEach(g=>{{t.textContent=lab(g);w=Math.max(w,t.getComputedTextLength())}});t.remove();return Math.ceil(w)+14}}
function tipMark(svg,node,attrs){{const g=node.name,c=el('circle',Object.assign({{r:hit(g)?5:3,fill:colour(g),stroke:hit(g)?'#191919':'#fff','stroke-width':hit(g)?1.5:1}},attrs));c.addEventListener('mousemove',e=>hover(e,g));c.addEventListener('mouseleave',unhover);svg.append(c)}}
function legend(svg,x,y,shown){{const phyla=[...new Set([...shown].map(g=>D.genera[g].phylum))],items=[];const seen=new Set();Object.keys(D.colours).forEach(p=>{{if(!phyla.includes(p))return;const c=D.colours[p];if(c===D.other){{if(!seen.has('o')){{seen.add('o');items.push(['Other phyla',c])}}}}else items.push([p,c])}});svg.append(el('text',{{x,y,'font-weight':'bold','font-size':12}},'Phylum'));items.forEach(([p,c],i)=>{{svg.append(el('rect',{{x,y:y+10+i*18,width:12,height:12,rx:2,fill:c}}));svg.append(el('text',{{x:x+18,y:y+20+i*18,'font-size':12}},p))}});let yy=y+24+items.length*18;if([...shown].some(g=>D.genera[g].conflict)){{svg.append(el('text',{{x,y:yy+6,'font-size':11}},'⚠ placed in a clade of another phylum'));yy+=22}}if(D.groups.length&&document.getElementById('r-group').checked){{svg.append(el('text',{{x,y:yy+8,'font-weight':'bold','font-size':12}},'Mean relative abundance'));RAMP.forEach((c,i)=>svg.append(el('rect',{{x:x+i*22,y:yy+16,width:22,height:10,fill:c}})));['0.1%','1%','10%','100%'].forEach((t,i)=>svg.append(el('text',{{x:x+i*(22*RAMP.length/3),y:yy+40,'font-size':10,fill:'#666','text-anchor':'middle'}},t)));svg.append(el('rect',{{x,y:yy+48,width:12,height:10,fill:'#efefef'}}));svg.append(el('text',{{x:x+18,y:yy+57,'font-size':10,fill:'#666'}},'not detected'));yy+=66}}return yy}}
function drawRect(svg,root,L,shown){{const rows=L.leaves.length,rowH=16,top=34,treeW=520,labelX=40+treeW+12,labelW=labelWidth(svg,shown,11);const showA=document.getElementById('r-abund').checked,showP=document.getElementById('r-prev').checked,showG=D.groups.length&&document.getElementById('r-group').checked;let x=labelX+labelW;const cols={{}};cols.strip=x;x+=16;if(showG){{cols.heat=x;x+=D.groups.length*16+12}}if(showA){{cols.abund=x;x+=150}}if(showP){{cols.prev=x;x+=90}}const legendX=x+20,W=legendX+190,H=Math.max(top+rows*rowH+70,420);svg.setAttribute('viewBox','0 0 '+W+' '+H);svg.setAttribute('width',W);svg.setAttribute('height',H);const X=d=>40+d/L.maxD*treeW,Y=o=>top+o*rowH+rowH/2;(function edges(n){{n.children.forEach(c=>{{svg.append(el('path',{{d:'M'+X(n.depth)+','+Y(c.order)+'V'+Y(c.order)+'M'+X(n.depth)+','+Y(n.children[0].order)+'V'+Y(n.children[n.children.length-1].order)+'M'+X(n.depth)+','+Y(c.order)+'H'+X(c.depth),fill:'none',stroke:'#555','stroke-width':1}}));edges(c)}})}})(root);L.leaves.forEach(l=>{{const y=Y(l.order),g=l.name,e=D.genera[g];svg.append(el('line',{{x1:X(l.depth)+4,x2:labelX-4,y1:y,y2:y,stroke:'#ccc','stroke-dasharray':'1 3'}}));tipMark(svg,l,{{cx:X(l.depth),cy:y}});const t=el('text',{{x:labelX,y:y+4,'font-size':11,'font-style':ital(g),'font-weight':hit(g)?'bold':'normal'}},lab(g));svg.append(t);svg.append(el('rect',{{x:cols.strip,y:y-6,width:10,height:12,rx:2,fill:colour(g)}}));if(showG)D.groups.forEach((k,i)=>svg.append(el('rect',{{x:cols.heat+i*16,y:y-6,width:14,height:12,fill:heat(e.groups[k])}})));if(showA){{const w=Math.max(0,(Math.log10(Math.max(e.mean*100,1e-3))+3)/5*140);svg.append(el('rect',{{x:cols.abund,y:y-4,width:Math.max(w,1),height:8,rx:2,fill:'#257de0'}}))}}if(showP)svg.append(el('rect',{{x:cols.prev,y:y-4,width:Math.max(1,e.prevalence*80),height:8,rx:2,fill:'#666'}}))}});const hy=top-10;if(showG)D.groups.forEach((k,i)=>{{const tx=cols.heat+i*16+7;svg.append(el('text',{{x:tx,y:hy,'font-size':10,transform:'rotate(-45 '+tx+' '+hy+')',fill:'#666'}},k))}});if(showA){{svg.append(el('text',{{x:cols.abund,y:hy-6,'font-size':10,fill:'#666'}},'Mean abundance (log)'));[['0.001%',0],['0.1%',2],['10%',4]].forEach(([t,k])=>svg.append(el('text',{{x:cols.abund+k/5*140,y:top+rows*rowH+14,'font-size':9,fill:'#666','text-anchor':'middle'}},t)))}}if(showP){{svg.append(el('text',{{x:cols.prev,y:hy-6,'font-size':10,fill:'#666'}},'Prevalence'));svg.append(el('text',{{x:cols.prev+80,y:top+rows*rowH+14,'font-size':9,fill:'#666','text-anchor':'end'}},'100%'))}}const s=niceScale(L.maxD),sy=top+rows*rowH+36;svg.append(el('line',{{x1:40,x2:40+s/L.maxD*treeW,y1:sy,y2:sy,stroke:'#191919','stroke-width':1.5}}));svg.append(el('text',{{x:40,y:sy+14,'font-size':10,fill:'#666'}},s+' substitutions per site'));legend(svg,legendX,top,shown)}}
function fitToContent(svg){{/* grow the canvas so no label is clipped, here or in SVG/PNG downloads */const bg=svg.querySelector('rect');bg.setAttribute('width',0);const b=svg.getBBox(),pad=12,x=Math.floor(Math.min(0,b.x-pad)),y=Math.floor(Math.min(0,b.y-pad)),vb=svg.viewBox.baseVal,w=Math.ceil(Math.max(vb.width,b.x+b.width+pad)-x),h=Math.ceil(Math.max(vb.height,b.y+b.height+pad)-y);svg.setAttribute('viewBox',x+' '+y+' '+w+' '+h);svg.setAttribute('width',w);svg.setAttribute('height',h);Object.entries({{x:x,y:y,width:w,height:h}}).forEach(([k,v])=>bg.setAttribute(k,v))}}
function drawCircle(svg,root,L,shown){{const n=L.leaves.length,R=Math.max(200,Math.min(420,n*5)),showA=document.getElementById('r-abund').checked,showP=document.getElementById('r-prev').checked,showG=D.groups.length&&document.getElementById('r-group').checked;let r=R+8;const rings={{}};rings.strip=r;r+=12;if(showG){{rings.heat=r;r+=D.groups.length*11+4}}if(showA){{rings.abund=r;r+=40}}if(showP){{rings.prev=r;r+=24}}const labelR=r+6,size=2*(labelR+170),cx=size/2,cy=size/2,W=size+210;svg.setAttribute('viewBox','0 0 '+W+' '+size);svg.setAttribute('width',W);svg.setAttribute('height',size);const A=o=>-Math.PI/2+2*Math.PI*(o+.5)/n*0.98,P=(rad,a)=>[cx+rad*Math.cos(a),cy+rad*Math.sin(a)],Rd=d=>d/L.maxD*R;const arcPath=(rad,a0,a1)=>{{const[x0,y0]=P(rad,a0),[x1,y1]=P(rad,a1);return'M'+x0+','+y0+'A'+rad+','+rad+' 0 '+(a1-a0>Math.PI?1:0)+' 1 '+x1+','+y1}};(function edges(nd){{if(!nd.children.length)return;const a0=A(nd.children[0].order),a1=A(nd.children[nd.children.length-1].order),rr=Rd(nd.depth);if(rr>0)svg.append(el('path',{{d:arcPath(rr,a0,a1),fill:'none',stroke:'#555','stroke-width':1}}));nd.children.forEach(c=>{{const a=A(c.order),[x0,y0]=P(rr,a),[x1,y1]=P(Rd(c.depth),a);svg.append(el('line',{{x1:x0,y1:y0,x2:x1,y2:y1,stroke:'#555','stroke-width':1}}));edges(c)}})}})(root);const seg=(r0,r1,a,fill)=>{{const da=Math.PI*2/n*0.98/2*0.9,[a0,a1]=[a-da,a+da],p=[P(r1,a0),P(r1,a1),P(r0,a1),P(r0,a0)];return el('path',{{d:'M'+p[0]+'A'+r1+','+r1+' 0 0 1 '+p[1]+'L'+p[2]+'A'+r0+','+r0+' 0 0 0 '+p[3]+'Z',fill}})}};L.leaves.forEach(l=>{{const a=A(l.order),g=l.name,e=D.genera[g],[tx,ty]=P(Rd(l.depth),a),[ex,ey]=P(R,a);svg.append(el('line',{{x1:tx,y1:ty,x2:ex,y2:ey,stroke:'#ccc','stroke-dasharray':'1 3'}}));tipMark(svg,l,{{cx:tx,cy:ty}});svg.append(seg(rings.strip,rings.strip+9,a,colour(g)));if(showG)D.groups.forEach((k,i)=>svg.append(seg(rings.heat+i*11,rings.heat+i*11+10,a,heat(e.groups[k]))));if(showA){{const w=Math.max(1,(Math.log10(Math.max(e.mean*100,1e-3))+3)/5*36);svg.append(seg(rings.abund,rings.abund+w,a,'#257de0'))}}if(showP)svg.append(seg(rings.prev,rings.prev+Math.max(1,e.prevalence*20),a,'#666'));const deg=a*180/Math.PI,flip=Math.cos(a)<0,[lx,ly]=P(labelR,a);svg.append(el('text',{{x:lx,y:ly,'font-size':Math.max(8,Math.min(11,900/n)),'font-style':ital(g),'font-weight':hit(g)?'bold':'normal','text-anchor':flip?'end':'start','dominant-baseline':'middle',transform:'rotate('+(flip?deg+180:deg)+' '+lx+' '+ly+')'}},lab(g)))}});const s=niceScale(L.maxD),sy=size-24;svg.append(el('line',{{x1:24,x2:24+Rd(s),y1:sy,y2:sy,stroke:'#191919','stroke-width':1.5}}));svg.append(el('text',{{x:24,y:sy+14,'font-size':10,fill:'#666'}},s+' substitutions per site'));let yy=legend(svg,size+10,30,shown);const order=['Phylum'];if(showG)D.groups.forEach(k=>order.push(k));if(showA)order.push('Mean abundance (log)');if(showP)order.push('Prevalence');svg.append(el('text',{{x:size+10,y:yy+12,'font-weight':'bold','font-size':12}},'Rings, inner to outer'));order.forEach((t,i)=>svg.append(el('text',{{x:size+10,y:yy+30+i*15,'font-size':11}},(i+1)+'. '+t)))}}
function table(shown){{const rows=[...shown].sort((a,b)=>D.genera[b].mean-D.genera[a].mean);let h='<table><tr><th>Genus</th><th>Phylum</th><th>ASVs</th><th>Mean abundance</th><th>Prevalence</th><th>Tree placement</th>'+D.groups.map(g=>'<th>'+g+'</th>').join('')+'</tr>';rows.forEach(g=>{{const e=D.genera[g];h+='<tr><td>'+(ital(g)==='italic'?'<i>'+g+'</i>':g)+'</td><td>'+e.phylum+'</td><td>'+e.asvs+'</td><td>'+pct(e.mean)+'</td><td>'+Math.round(e.prevalence*100)+'%</td><td>'+(e.conflict?'⚠ among '+e.conflict.tree_phylum:(e.conflict_asvs?e.conflict_asvs+' ASV(s) elsewhere':'consistent'))+'</td>'+D.groups.map(k=>'<td>'+pct(e.groups[k])+'</td>').join('')+'</tr>'}});document.getElementById('table').innerHTML=h+'</table>'}}
function render(){{const svg=document.getElementById('fig');svg.textContent='';if(!D.tree){{svg.setAttribute('viewBox','0 0 600 80');svg.append(el('text',{{x:20,y:40}},'No genus-level tree could be drawn (no classified genera in the tree).'));return}}const shown=chosen(),root=prune(build(D.tree),shown);if(!root)return;ladder(root);const L=lay(root);const st=el('style');st.textContent='text{{font-family:Arial,Helvetica,sans-serif;fill:#191919}}';svg.append(st);svg.append(el('rect',{{x:0,y:0,width:'100%',height:'100%',fill:'#fff'}}));(layout==='circular'?drawCircle:drawRect)(svg,root,L,shown);fitToContent(svg);table(shown);const q=D.qc||{{}},off=(q.offtarget||{{}}).asvs||{{}};document.getElementById('caption').textContent='Genus-level tree showing '+shown.size+' of '+Object.keys(D.genera).length+' genera, chosen by '+(document.getElementById('rankby').value==='mean'?'mean relative abundance':'prevalence')+'. Each tip is the most abundant ASV of its genus; branch lengths come from the '+(q.method==='sepp'?'SEPP placement tree':'study tree')+' (substitutions per site). Abundance bars use a log scale; prevalence is the share of samples with the genus detected.'+(D.group_column?' Group heatmap: mean relative abundance per '+D.group_column+' group.':'')+' '+(q.asvs_in_tree!=null?q.asvs_in_tree+' ASVs are in the tree; ':'')+D.asvs_without_genus+' ASVs named above family level only ('+Math.round(D.reads_without_genus_share*100)+'% of tree reads) are not shown.'+(q.offtarget&&q.offtarget.excluded?' Removed before tree building: '+(off.mitochondria||0)+' mitochondria, '+(off.chloroplast||0)+' chloroplast, '+(off.eukaryota||0)+' eukaryote and '+(off.unassigned||0)+' phylum-unassigned ASVs.':'')}}
document.querySelectorAll('.seg button').forEach(b=>b.onclick=()=>{{layout=b.dataset.layout;document.querySelectorAll('.seg button').forEach(x=>x.classList.toggle('active',x===b));render()}});['top','rankby','r-abund','r-prev','r-group'].forEach(id=>document.getElementById(id).onchange=render);document.getElementById('search').oninput=e=>{{query=e.target.value.trim().toLowerCase();render()}};if(!D.groups.length)document.getElementById('r-group-l').style.display='none';
function svgText(){{return new XMLSerializer().serializeToString(document.getElementById('fig'))}}function save(blob,name){{const a=document.createElement('a');a.href=URL.createObjectURL(blob);a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(a.href),2000)}}
document.getElementById('svg-dl').onclick=()=>save(new Blob([svgText()],{{type:'image/svg+xml'}}),'phylogenetic_tree_'+layout+'.svg');
document.getElementById('png-dl').onclick=()=>{{const svg=document.getElementById('fig'),w=+svg.getAttribute('width'),h=+svg.getAttribute('height'),img=new Image(),scale=3;img.onload=()=>{{const c=document.createElement('canvas');c.width=w*scale;c.height=h*scale;const x=c.getContext('2d');x.fillStyle='#fff';x.fillRect(0,0,c.width,c.height);x.drawImage(img,0,0,c.width,c.height);c.toBlob(b=>save(b,'phylogenetic_tree_'+layout+'.png'),'image/png')}};img.src='data:image/svg+xml;charset=utf-8,'+encodeURIComponent(svgText())}};
render();
</script></body></html>"""


# ---------------------------------------------------------------- CLI
def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    o = sub.add_parser("offtarget")
    o.add_argument("--taxonomy", type=Path, required=True); o.add_argument("--ids-out", type=Path, required=True)
    o.add_argument("--summary", type=Path, required=True); o.add_argument("--keep-offtarget", action="store_true")
    s = sub.add_parser("summarise")
    s.add_argument("--tree", type=Path, required=True); s.add_argument("--full-table", type=Path, required=True)
    s.add_argument("--tree-table", type=Path, required=True); s.add_argument("--offtarget-ids", type=Path, required=True)
    s.add_argument("--offtarget-summary", type=Path, required=True); s.add_argument("--method", choices=["sepp", "denovo"], required=True)
    s.add_argument("--reference", type=Path); s.add_argument("--multi-region", action="store_true")
    s.add_argument("--asv-newick", type=Path, required=True); s.add_argument("--long-branches", type=Path, required=True)
    s.add_argument("--qc", type=Path, required=True)
    s.add_argument("--taxonomy", type=Path, help="consensus taxonomy for the name-versus-tree check")
    s.add_argument("--conflicts", type=Path, help="TSV of ASVs placed in a clade of another phylum")
    f = sub.add_parser("figure")
    f.add_argument("--newick", type=Path, required=True); f.add_argument("--taxonomy", type=Path, required=True)
    f.add_argument("--feature-table", type=Path, required=True); f.add_argument("--metadata", type=Path)
    f.add_argument("--group-column", default="group"); f.add_argument("--qc", type=Path)
    f.add_argument("--output", type=Path, required=True); f.add_argument("--genus-table", type=Path, required=True)
    f.add_argument("--itol-dir", type=Path, required=True); f.add_argument("--top", type=int, default=50)
    f.add_argument("--merge-summary", type=Path)
    f.add_argument("--group-order", default="", help="comma-separated group order (default: order in the metadata sheet)")
    a = parser.parse_args()
    if a.command == "offtarget":
        result = offtarget(a.taxonomy, a.ids_out, a.summary, exclude=not a.keep_offtarget)
    elif a.command == "summarise":
        reference = a.reference if a.reference and a.reference.name != "sepp_not_selected.txt" else None
        result = summarise(a.tree, a.full_table, a.tree_table, a.offtarget_ids, a.offtarget_summary, a.method,
                           reference, a.multi_region, a.asv_newick, a.long_branches, a.qc,
                           taxonomy=a.taxonomy, conflicts_out=a.conflicts)
    else:
        metadata = a.metadata if a.metadata and a.metadata.name != "metadata_not_provided.csv" else None
        result = figure(a.newick, a.taxonomy, a.feature_table, metadata, a.group_column, a.qc, a.output,
                        a.genus_table, a.itol_dir, a.top, a.merge_summary, a.group_order)
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
