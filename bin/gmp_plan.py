#!/usr/bin/env python3
"""Build and validate a complete scientific execution plan."""

from __future__ import annotations

import argparse
import json
from pathlib import Path


def add_steps(plan: list[dict], steps: list[dict], scope: str) -> None:
    for step in steps:
        plan.append({**step, "scope": scope})


def build(catalog: dict, branch: str, options: dict | None = None) -> list[dict]:
    if branch not in catalog["branches"]:
        raise ValueError(f"unknown branch: {branch}")
    plan: list[dict] = []
    add_steps(plan, catalog["shared"], "shared")
    add_steps(plan, catalog["branches"][branch], branch)
    add_steps(plan, catalog["final"], "final")
    return plan


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalog", required=True)
    parser.add_argument("--branch", required=True)
    parser.add_argument("--options", help="JSON options file")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    catalog = json.loads(Path(args.catalog).read_text(encoding="utf-8"))
    options = json.loads(Path(args.options).read_text(encoding="utf-8")) if args.options else {}
    plan = build(catalog, args.branch, options)
    Path(args.output).write_text(json.dumps({"branch": args.branch, "options": options, "steps": plan}, indent=2), encoding="utf-8")
    print(f"branch={args.branch} steps={len(plan)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
