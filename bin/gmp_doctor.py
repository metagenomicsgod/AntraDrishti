#!/usr/bin/env python3
"""Check platform, commands, references and database paths before a pipeline run."""

from __future__ import annotations

import argparse
import json
import os
import shutil
from pathlib import Path

from gmp_modes import ACCEPTED_MODES, COMBINED_PANEL_MODE, canonical_analysis_mode


def required_tools(mode: str) -> set[str]:
    mode = canonical_analysis_mode(mode)
    tools = {"java", "nextflow", "python3", "fastqc", "samtools", "multiqc"}
    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        tools.update({"qiime", "biom"})
    if mode == "generic_16s":
        tools.add("cutadapt")
    if mode == COMBINED_PANEL_MODE:
        tools.add("minimap2")
    return tools


def inspect(mode: str, paths: list[str], **switches) -> dict:
    commands = sorted(required_tools(mode, **switches))
    command_status = {command: shutil.which(command) for command in commands}
    path_status = {}
    for raw in paths:
        if not raw:
            continue
        path = Path(raw).expanduser()
        path_status[raw] = {"exists": path.exists(), "absolute": str(path.resolve())}
    missing_commands = [name for name, location in command_status.items() if not location]
    missing_paths = [name for name, status in path_status.items() if not status["exists"]]
    posix = os.name == "posix"
    return {
        "platform": os.name,
        "posix_supported": posix,
        "commands": command_status,
        "paths": path_status,
        "missing_commands": missing_commands,
        "missing_paths": missing_paths,
        "status": "PASS" if posix and not missing_commands and not missing_paths else "FAIL",
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis-mode", choices=sorted(ACCEPTED_MODES), required=True)
    parser.add_argument("--path", action="append", default=[], help="reference/database path to verify")
    parser.add_argument("--output")
    args = parser.parse_args()
    report = inspect(args.analysis_mode, args.path)
    rendered = json.dumps(report, indent=2)
    print(rendered)
    if args.output:
        Path(args.output).write_text(rendered + "\n", encoding="utf-8")
    return 0 if report["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
