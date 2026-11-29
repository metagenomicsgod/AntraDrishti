#!/usr/bin/env python3
"""Summarize functional abundance tables for the unified HTML report."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
from pathlib import Path


def open_text(path: Path):
    return gzip.open(path, "rt", encoding="utf-8-sig") if path.suffix == ".gz" else path.open(encoding="utf-8-sig")


def describe(path: Path) -> dict:
    with open_text(path) as handle:
        first = handle.readline()
        while first.startswith("# Constructed"):
            first = handle.readline()
        delimiter = "\t" if "\t" in first else ","
        header = next(csv.reader([first], delimiter=delimiter), [])
        features = sum(1 for row in csv.reader(handle, delimiter=delimiter) if row and row[0] and not row[0].startswith("#"))
    return {"file": path.name, "samples": max(len(header) - 1, 0), "features": features}


def run(method: str, evidence: str, inputs: list[str], output: Path, version: str = "",
        unavailable_reason: str = "", warnings: list[str] | None = None,
        source_branch: str = "", audit_json: Path | None = None) -> dict:
    tables = {}
    for spec in inputs:
        label, filename = spec.split("=", 1)
        tables[label] = describe(Path(filename))
    report = {
        "method": method,
        "version": version,
        "evidence": evidence,
        "source_branch": source_branch,
        "status": "NOT_AVAILABLE" if unavailable_reason else "PASS",
        "tables": tables,
        "interpretation": (
            "Predicted functional potential inferred from 16S marker-gene profiles; "
            "these are not direct measurements of microbial genes."
        ),
    }
    report_warnings = list(warnings or [])
    if unavailable_reason:
        report_warnings.insert(0, unavailable_reason)
    if report_warnings:
        report["warnings"] = report_warnings
    if audit_json:
        report["input_filter"] = json.loads(audit_json.read_text(encoding="utf-8"))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--method", required=True)
    parser.add_argument("--evidence", choices=("predicted",), required=True)
    parser.add_argument("--version", default="")
    parser.add_argument("--source-branch", default="")
    parser.add_argument("--input", action="append", default=[], help="LABEL=TABLE")
    parser.add_argument("--unavailable-reason", default="")
    parser.add_argument("--warning", action="append", default=[])
    parser.add_argument("--audit-json", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if not args.input and not args.unavailable_reason:
        parser.error("at least one --input is required unless --unavailable-reason is provided")
    print(json.dumps(run(
        args.method, args.evidence, args.input, args.output, args.version,
        args.unavailable_reason, args.warning, args.source_branch, args.audit_json
    ), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
