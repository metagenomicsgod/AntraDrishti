#!/usr/bin/env python3
"""Validate required database manifest entries, paths, releases and checksums."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path

from gmp_modes import ACCEPTED_MODES, COMBINED_PANEL_MODE, canonical_analysis_mode

try:
    import yaml
except ModuleNotFoundError:  # The manifest format also supports a dependency-free fallback.
    yaml = None


PATH_FIELDS = ("path", "metadata", "catalogue", "taxonomy", "nucleotide_path", "protein_path")


def requirements_for_mode(mode: str, *, gtdb_ssu: bool = False,
                          greengenes2: bool = False, ncbi_16s: bool = False,
                          ion_target_raw: bool = False) -> list[str]:
    """Return database manifest keys required by a configured analysis branch."""
    mode = canonical_analysis_mode(mode)
    required: list[str] = []
    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        required.append("silva_classifier")
        if gtdb_ssu:
            required.append("gtdb_ssu")
        if greengenes2:
            required.append("greengenes2")
        if ncbi_16s:
            required.append("ncbi_refseq_16s")
        if mode == COMBINED_PANEL_MODE and ion_target_raw:
            required.append("ion_target_species_reference")
    return required


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def placeholder(value) -> bool:
    return value is None or str(value).strip() in {"", "REPLACE_ME", "null", "None"}


def load_manifest(path: Path) -> dict:
    text = path.read_text(encoding="utf-8")
    if yaml is not None:
        return yaml.safe_load(text) or {}
    result = {}; current = None
    for number, raw in enumerate(text.splitlines(), 1):
        if not raw.strip() or raw.lstrip().startswith("#"):
            continue
        if not raw.startswith((" ", "\t")) and raw.rstrip().endswith(":"):
            current = raw.strip()[:-1]
            result[current] = {}
            continue
        if current and raw.startswith((" ", "\t")) and ":" in raw:
            key, value = raw.strip().split(":", 1)
            value = value.strip()
            if ((value.startswith("'") and value.endswith("'")) or
                    (value.startswith('"') and value.endswith('"'))):
                value = value[1:-1]
            result[current][key] = value
            continue
        raise ValueError(f"{path}:{number}: unsupported manifest syntax")
    return result


def run(manifest: Path, required: list[str], base_dir: Path, output: Path) -> dict:
    data = load_manifest(manifest)
    issues = []; entries = {}
    for name in required:
        entry = data.get(name)
        if not isinstance(entry, dict):
            issues.append({"level": "ERROR", "database": name, "field": "entry", "message": "required entry is missing"})
            continue
        for field in ("release", "source", "sha256"):
            if placeholder(entry.get(field)):
                issues.append({"level": "ERROR", "database": name, "field": field, "message": "value is missing or placeholder"})
        resolved = {}
        for field in PATH_FIELDS:
            if field not in entry:
                continue
            path = Path(str(entry[field])).expanduser()
            if not path.is_absolute():
                path = base_dir / path
            path = path.resolve(); resolved[field] = str(path)
            if not path.exists():
                issues.append({"level": "ERROR", "database": name, "field": field, "message": f"path does not exist: {path}"})
            elif path.is_file() and field == "path" and not placeholder(entry.get("sha256")):
                observed = sha256(path)
                if observed.lower() != str(entry["sha256"]).lower():
                    issues.append({"level": "ERROR", "database": name, "field": "sha256", "message": f"checksum mismatch: {observed}"})
        if not resolved:
            issues.append({"level": "ERROR", "database": name, "field": "path", "message": "no recognized path field"})
        entries[name] = {"release": entry.get("release"), "source": entry.get("source"), "paths": resolved}
    output.mkdir(parents=True, exist_ok=True)
    with (output / "database_manifest_issues.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["level", "database", "field", "message"], delimiter="\t")
        writer.writeheader(); writer.writerows(issues)
    summary = {"manifest": str(manifest.resolve()), "required": required, "validated_entries": entries,
               "errors": sum(x["level"] == "ERROR" for x in issues),
               "status": "FAIL" if issues else "PASS"}
    (output / "database_manifest_validation.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", required=True)
    parser.add_argument("--require", action="append", default=[])
    parser.add_argument("--analysis-mode", choices=sorted(ACCEPTED_MODES))
    parser.add_argument("--include-gtdb-ssu", action="store_true")
    parser.add_argument("--include-greengenes2", action="store_true")
    parser.add_argument("--include-ncbi-16s", action="store_true")
    parser.add_argument("--ion-target-raw", action="store_true")
    parser.add_argument("--base-dir", default=".")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()
    derived = requirements_for_mode(
        args.analysis_mode, gtdb_ssu=args.include_gtdb_ssu,
        greengenes2=args.include_greengenes2, ncbi_16s=args.include_ncbi_16s,
        ion_target_raw=args.ion_target_raw,
    ) if args.analysis_mode else []
    required = list(dict.fromkeys([*args.require, *derived]))
    if not required:
        parser.error("provide --analysis-mode and/or at least one --require database key")
    summary = run(Path(args.manifest), required, Path(args.base_dir), Path(args.output_dir))
    print(json.dumps(summary, indent=2))
    return 1 if summary["errors"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
