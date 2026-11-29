#!/usr/bin/env python3
"""Convert a validated branch JSON manifest into QIIME 2 FASTQ manifests."""

from __future__ import annotations

import argparse
import csv
import json
import re
from pathlib import Path


def _qiime_ids(rows: list[dict], deblur_safe_ids: bool) -> dict[str, str]:
    """Return deterministic QIIME IDs keyed by the original library ID.

    Deblur rejects underscores in sample identifiers. Other AntraDrishti stages use
    library IDs verbatim, so Deblur receives temporary safe IDs and the feature
    table is renamed back after denoising.
    """
    assigned: dict[str, str] = {}
    used: set[str] = set()
    for row in rows:
        library_id = str(row["library_id"])
        candidate = library_id
        if deblur_safe_ids:
            candidate = re.sub(r"[^A-Za-z0-9.-]+", "-", library_id).strip("-.")
            candidate = candidate or "sample"
        unique = candidate
        suffix = 2
        while unique in used:
            unique = f"{candidate}-{suffix}"
            suffix += 1
        used.add(unique)
        assigned[library_id] = unique
    return assigned


def write_manifest(rows: list[dict], output_dir: Path, deblur_safe_ids: bool = False) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    qiime_ids = _qiime_ids(rows, deblur_safe_ids)
    single = [r for r in rows if r["layout"] == "single" and r.get("r1")]
    paired = [r for r in rows if r["layout"] == "paired" and r.get("r1") and r.get("r2")]
    if any(r.get("bam") for r in rows):
        raise ValueError("QIIME FASTQ import requires FASTQ input; convert BAM to FASTQ first")

    files = {}
    if single:
        path = output_dir / "single_end_manifest.tsv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample-id", "absolute-filepath"])
            writer.writerows([[qiime_ids[r["library_id"]], str(Path(r["r1"]).resolve())] for r in single])
        files["single"] = str(path)
    if paired:
        path = output_dir / "paired_end_manifest.tsv"
        with path.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(["sample-id", "forward-absolute-filepath", "reverse-absolute-filepath"])
            writer.writerows([[qiime_ids[r["library_id"]], str(Path(r["r1"]).resolve()), str(Path(r["r2"]).resolve())] for r in paired])
        files["paired"] = str(path)

    mapping = output_dir / "qiime_sample_mapping.tsv"
    with mapping.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["sample-id", "biological-sample-id", "library-id", "marker-type", "run-id"])
        writer.writerows([[qiime_ids[r["library_id"]], r["sample_id"], r["library_id"], r["marker_type"], r.get("run_id", "")] for r in rows])
    summary = {
        "libraries": len(rows), "single": len(single), "paired": len(paired),
        "id_mode": "deblur_safe" if deblur_safe_ids else "library_id",
        "ids_changed": sum(qiime_ids[r["library_id"]] != r["library_id"] for r in rows),
        "files": files,
    }
    (output_dir / "qiime_manifest_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def write_staged_manifest(rows: list[dict], output_dir: Path, deblur_safe_ids: bool = False) -> dict:
    """Write manifests using files staged in the current process directory."""
    staged = []
    for row in rows:
        item = dict(row)
        for key in ("r1", "r2"):
            if item.get(key):
                item[key] = str(Path(item[key]).name)
        staged.append(item)
    return write_manifest(staged, output_dir, deblur_safe_ids)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--rows-json")
    parser.add_argument("--staged", action="store_true")
    parser.add_argument("--deblur-safe-ids", action="store_true")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    if args.rows_json:
        rows = json.loads(args.rows_json)
    else:
        rows = json.loads(Path(args.manifest).read_text(encoding="utf-8"))
    writer = write_staged_manifest if args.staged else write_manifest
    print(json.dumps(writer(rows, Path(args.output_dir), args.deblur_safe_ids), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
