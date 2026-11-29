#!/usr/bin/env python3
"""Create a cryptographic pipeline-code and parameter provenance manifest."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
from datetime import datetime, timezone
from pathlib import Path


TRACKED_SUFFIXES = {".nf", ".py", ".yml", ".yaml", ".json", ".sh"}
EXCLUDED_PARTS = {
    "work", ".nextflow", "results", "tests", "project_input",
    "database_readiness",
}


def excluded_part(part: str) -> bool:
    """Return whether a project-relative path component is out of scope."""
    return (part in EXCLUDED_PARTS or part.endswith("_results") or
            part.startswith("preview_"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def run(project: Path, parameter_file: Path, database_manifest: Path | None, output: Path) -> dict:
    files = []
    # Prune large runtime and input trees before descending into them.  The
    # previous Path.rglob implementation filtered these paths only after it had
    # traversed every entry, which made provenance generation pathological for
    # mature projects with large Nextflow work directories.
    for current_root, directories, filenames in os.walk(project):
        directories[:] = sorted(
            directory for directory in directories
            if not excluded_part(directory)
        )
        root = Path(current_root)
        for filename in sorted(filenames):
            path = root / filename
            relative_parts = path.relative_to(project).parts
            if (path.suffix.lower() not in TRACKED_SUFFIXES or
                    any(excluded_part(part) for part in relative_parts)):
                continue
            files.append({"path": str(path.relative_to(project)).replace("\\", "/"),
                          "size_bytes": path.stat().st_size, "sha256": sha256(path)})
    files.sort(key=lambda item: item["path"])
    parameters = json.loads(parameter_file.read_text(encoding="utf-8"))
    database = None
    if (database_manifest and database_manifest.is_file() and database_manifest.stat().st_size
            and "not_provided" not in database_manifest.name):
        database = {"path": str(database_manifest), "sha256": sha256(database_manifest),
                    "size_bytes": database_manifest.stat().st_size}
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "platform": platform.platform(), "python": platform.python_version(),
        "parameters": parameters, "database_manifest": database,
        "pipeline_files": files, "pipeline_file_count": len(files),
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project", required=True)
    parser.add_argument("--parameter-file", required=True)
    parser.add_argument("--database-manifest")
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    run(Path(args.project), Path(args.parameter_file),
        Path(args.database_manifest) if args.database_manifest else None, Path(args.output))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
