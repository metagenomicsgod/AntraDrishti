#!/usr/bin/env python3
"""Collect benchmarks/results/scores/*.json and runtimes into summary.tsv and summary.md."""

from __future__ import annotations

import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RESULTS = HERE / "results"

COLUMNS = ["mock", "pipeline", "database", "reads", "genus_f1_0", "genus_f1_0.1pct", "genus_precision_0.1pct",
           "genus_recall_0.1pct", "genus_bray_curtis", "genus_unassigned", "species_f1_0.1pct", "species_bray_curtis",
           "exact_sequences_recovered", "reads_in_exact_asvs", "reads_in_1mm_asvs", "asvs", "spurious_asvs",
           "wall_minutes", "false_positive_genera_0.1pct", "missed_genera_0.1pct"]


def at(detections: list[dict], threshold: float) -> dict:
    return next((d for d in detections if abs(d["threshold"] - threshold) < 1e-12), {})


def runtime(mock: str, pipeline: str) -> str:
    path = RESULTS / mock / pipeline / "runtime.json"
    if not path.exists():
        return ""
    return f"{json.loads(path.read_text())['wall_seconds'] / 60:.1f}"


def rows() -> list[dict]:
    out = []
    for path in sorted((RESULTS / "scores").glob("*.json")):
        data = json.loads(path.read_text(encoding="utf-8"))
        mock, rest = data["pipeline"].split(" ", 1)
        pipeline, database = rest.split(" ", 1)
        genus, species = data["ranks"]["genus"], data["ranks"]["species"]
        g0, g1, s1 = at(genus["detection"], 0.0), at(genus["detection"], 0.001), at(species["detection"], 0.001)
        seqs = data.get("sequences", {})
        out.append({
            "mock": mock, "pipeline": pipeline, "database": database, "reads": data["reads"],
            "genus_f1_0": g0.get("f1"), "genus_f1_0.1pct": g1.get("f1"),
            "genus_precision_0.1pct": g1.get("precision"), "genus_recall_0.1pct": g1.get("recall"),
            "genus_bray_curtis": genus["bray_curtis"], "genus_unassigned": genus["unassigned_fraction"],
            "species_f1_0.1pct": s1.get("f1"), "species_bray_curtis": species["bray_curtis"],
            "exact_sequences_recovered": f"{seqs.get('expected_recovered_exactly', '')}/{seqs.get('expected_sequences', '')}",
            "reads_in_exact_asvs": seqs.get("reads_in_exact_asvs"), "reads_in_1mm_asvs": seqs.get("reads_in_one_mismatch_asvs"),
            "asvs": seqs.get("asvs"), "spurious_asvs": seqs.get("spurious_asvs"),
            "wall_minutes": runtime(mock, pipeline),
            "false_positive_genera_0.1pct": "; ".join(g1.get("false_positives", [])),
            "missed_genera_0.1pct": "; ".join(g1.get("missed", [])),
        })
    return out


def main() -> int:
    table = rows()
    if not table:
        print("no scores yet")
        return 1
    tsv = ["\t".join(COLUMNS)] + ["\t".join("" if r[c] is None else str(r[c]) for c in COLUMNS) for r in table]
    (RESULTS / "summary.tsv").write_text("\n".join(tsv) + "\n", encoding="utf-8")
    shown = COLUMNS[:-2]
    md = ["| " + " | ".join(shown) + " |", "|" + "---|" * len(shown)]
    md += ["| " + " | ".join("" if r[c] is None else str(r[c]) for c in shown) + " |" for r in table]
    (RESULTS / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    sys.exit(main())
