#!/usr/bin/env python3
"""Dependency-free local web application for launching and monitoring AntraDrishti."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shlex
import shutil
import signal
import subprocess
import sys
import threading
import time
import traceback
import urllib.parse
from datetime import datetime, timezone
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from typing import Any

try:
    from .metadata_import import import_metadata
    from .primer_sites import (PRIMER_CATALOGUE, amplicon_region, load_sites, primer_regex,
                               score_present_primers, score_trimmed_sites)
except ImportError:  # Running as ``python studio/server.py``.
    from metadata_import import import_metadata
    from primer_sites import (PRIMER_CATALOGUE, amplicon_region, load_sites, primer_regex,
                              score_present_primers, score_trimmed_sites)

try:
    from .recovery import (
        MAX_RECOVERY_ATTEMPTS,
        ai_enabled as recovery_ai_enabled,
        append_audit as append_recovery_audit,
        diagnose as diagnose_failure,
        memory_patch as recovery_memory_patch,
    )
except ImportError:  # Running as ``python studio/server.py``.
    from recovery import (
        MAX_RECOVERY_ATTEMPTS,
        ai_enabled as recovery_ai_enabled,
        append_audit as append_recovery_audit,
        diagnose as diagnose_failure,
        memory_patch as recovery_memory_patch,
    )


ROOT = Path(__file__).resolve().parents[1]
STATIC = Path(__file__).resolve().parent / "static"
STATE = ROOT / "studio-data"
RUNS = STATE / "runs"
DOWNLOADS = STATE / "downloads"
TRASH = STATE / "trash"
COMBINED_PANEL_MODE = "combined_16s_target_panel"
LEGACY_COMBINED_PANEL_MODE = "_".join(("ion", "ampliseq", "microbiome", "health"))
PUBLIC_MODES = {"generic_16s", COMBINED_PANEL_MODE}
ALLOWED_MODES = PUBLIC_MODES | {LEGACY_COMBINED_PANEL_MODE}
SAMPLESHEET_FIELDS = [
    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode",
    "marker_type", "read_type", "layout", "platform", "barcode", "run_id",
    "chip_type", "primer_set", "region", "primer_status", "control_type",
]
METADATA_FIELDS = [
    "sample_id", "group", "subject_id", "timepoint", "control_type",
    "disease_stage", "drug_sensitivity", "treatment_phase", "regimen",
    "antibiotic_history", "age", "sex", "bmi", "collection_date",
    "storage_temperature", "extraction_kit", "extraction_batch",
    "library_batch", "sequencing_run", "notes",
]
PROCESSES: dict[str, subprocess.Popen[str]] = {}
DOWNLOAD_PROCESSES: dict[str, subprocess.Popen[str]] = {}
PROCESS_LOCK = threading.Lock()


def canonical_analysis_mode(mode: Any) -> str:
    value = str(mode or "").strip()
    return COMBINED_PANEL_MODE if value == LEGACY_COMBINED_PANEL_MODE else value


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def safe_slug(value: str) -> str:
    value = re.sub(r"[^A-Za-z0-9._-]+", "-", value.strip()).strip("-.")
    return value[:80] or f"analysis-{datetime.now():%Y%m%d-%H%M%S}"


def natural_sort_key(value: str) -> list[tuple[int, Any]]:
    """Sort sample identifiers as 1, 2, 10 while remaining stable for text IDs."""
    return [(0, int(part)) if part.isdigit() else (1, part.lower()) for part in re.split(r"(\d+)", value)]


def strip_sequence_suffix(name: str) -> str:
    lowered = name.lower()
    for suffix in (".fastq.gz", ".fq.gz", ".fasta.gz", ".fa.gz", ".fastq", ".fq", ".fasta", ".fa", ".bam"):
        if lowered.endswith(suffix):
            name = name[: -len(suffix)]
            break
    return name


def sample_and_mate(path: str) -> tuple[str, int | None]:
    stem = strip_sequence_suffix(Path(path.replace("\\", "/")).name)
    # Barcode identifiers such as IonCode_0101 and IonCode_0102 are two
    # independent single-end libraries, not an R1/R2 read pair.
    if re.search(r"(?:ioncode|barcode|index)[_.-]?0*\d+$", stem, flags=re.IGNORECASE):
        return safe_slug(stem), None
    patterns = [
        r"^(.*?)(?:[_\.-]R([12]))(?:[_\.-]?\d+)?$",
        r"^(.*?)(?:[_\.-]([12]))$",
    ]
    for pattern in patterns:
        match = re.match(pattern, stem, flags=re.IGNORECASE)
        if match and match.group(1):
            return safe_slug(match.group(1)), int(match.group(2))
    return safe_slug(stem), None


def sequence_barcode(path: str) -> str:
    """Extract a numeric library barcode from a supported filename."""
    name = Path(path.replace("\\", "/")).name
    for pattern in (r"IonCode[_-]?0*(\d+)", r"barcode[_-]?0*(\d+)", r"index[_-]?0*(\d+)"):
        match = re.search(pattern, name, flags=re.IGNORECASE)
        if match:
            return str(int(match.group(1)))
    return ""


def combined_panel_run_key(path: str) -> str:
    """Return the sequencing-run part of an IonCode filename.

    Barcode numbers are reused between chips and sequencing dates. Pairing must
    therefore happen within a run, never against a global barcode namespace.
    """
    name = Path(path.replace("\\", "/")).name
    stem = re.sub(r"(?i)\.(?:fastq|fq|fasta|fa)(?:\.gz)?$|\.bam$", "", name)
    match = re.match(r"(?i)^(.*?)[._-]?IonCode[_-]?0*\d+$", stem)
    return (match.group(1) if match else stem).strip("._-").lower()


def combined_panel_run_label(run_key: str) -> str:
    """Create a compact, stable label only when reused barcodes need one."""
    parts: list[str] = []
    date = re.search(r"(?i)(?:^|[_-])(20\d{2})[_-](\d{2})[_-](\d{2})(?:[_-]|$)", run_key)
    run = re.search(r"(?i)run[_-]?0*(\d+)", run_key)
    chip = re.search(r"(?i)chip[_-]?0*(\d+)", run_key)
    if date:
        parts.append("".join(date.groups()))
    if run:
        parts.append(f"RUN{int(run.group(1)):02d}")
    if chip:
        parts.append(f"CHIP{int(chip.group(1)):02d}")
    digest = hashlib.sha1(run_key.encode("utf-8")).hexdigest()[:6].upper()
    return safe_slug("_".join(parts + [digest]) if parts else f"RUN_{digest}").upper()


def infer_combined_panel_pairs(files: list[Any]) -> list[dict[str, Any]]:
    """Assign alternating Target/16S barcodes within each sequencing run.

    Explicit metadata remains authoritative. Files are de-duplicated by
    filename before automatic or metadata-driven assignment so pasting the
    same path twice, or copying a selected file into the Studio workspace,
    cannot create a second logical library. The later path wins while useful
    metadata already attached to the earlier item is retained.
    """
    raw_items = [dict(item) if isinstance(item, dict) else {"path": str(item)} for item in files]
    if not raw_items:
        return raw_items

    deduplicated: list[dict[str, Any]] = []
    positions: dict[str, int] = {}
    for item in raw_items:
        path = str(item.get("path", "")).strip()
        filename = Path(path.replace("\\", "/")).name.lower()
        key = filename or path.replace("\\", "/").lower()
        if key and key in positions:
            existing = deduplicated[positions[key]]
            merged = dict(existing)
            merged.update({field: value for field, value in item.items() if value not in (None, "")})
            merged["path"] = path or str(existing.get("path", ""))
            deduplicated[positions[key]] = merged
        else:
            if key:
                positions[key] = len(deduplicated)
            deduplicated.append(item)

    explicit_items: list[dict[str, Any]] = []
    automatic_items: list[dict[str, Any]] = []
    accepted_markers = {"16s", "target", "target_species", "target-species", "target species"}
    for item in deduplicated:
        marker = str(item.get("marker_type", "")).strip().lower()
        if str(item.get("sample_id", "")).strip() or marker in accepted_markers:
            explicit_items.append(item)
            continue
        automatic_items.append(item)

    grouped: dict[str, list[tuple[dict[str, Any], int]]] = {}
    for item in automatic_items:
        path = str(item.get("path", ""))
        barcode = sequence_barcode(path)
        if barcode:
            grouped.setdefault(combined_panel_run_key(path), []).append((item, int(barcode)))

    pair_runs: dict[int, set[str]] = {}
    for run_key, members in grouped.items():
        for _, barcode in members:
            target_barcode = barcode if barcode % 2 == 1 else barcode - 1
            pair_runs.setdefault(target_barcode, set()).add(run_key)

    for run_key, members in grouped.items():
        present = {barcode for _, barcode in members}
        for item, barcode in members:
            target_barcode = barcode if barcode % 2 == 1 else barcode - 1
            marker_barcode = target_barcode + 1
            pair_name = f"BC{target_barcode}-BC{marker_barcode}"
            if len(pair_runs.get(target_barcode, set())) > 1:
                pair_name = f"{combined_panel_run_label(run_key)}_{pair_name}"
            item["sample_id"] = pair_name
            item["marker_type"] = "target_species" if barcode % 2 == 1 else "16s"
            item["barcode"] = str(barcode)
            item["auto_paired"] = target_barcode in present and marker_barcode in present

    return explicit_items + automatic_items


def platform_for(mode: str, requested: str | None) -> str:
    mode = canonical_analysis_mode(mode)
    if requested:
        if mode == COMBINED_PANEL_MODE and normalized_platform(requested) == "iontorrent":
            return "iontorrent"
        return requested
    return "iontorrent" if mode == COMBINED_PANEL_MODE else "illumina"


def normalized_platform(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", value.lower())


INTERLEAVED_DIR = STATE / "interleaved"
_INTERLEAVED_CACHE: dict[tuple[str, int, int], bool] = {}
# Studio serves requests in parallel (validate and primer detection often arrive together):
# one lock per output file makes a second request wait for the first split instead of
# writing the same file at the same time.
_SPLIT_LOCKS: dict[str, threading.Lock] = {}
_SPLIT_LOCKS_GUARD = threading.Lock()


def _split_lock(key: str) -> threading.Lock:
    with _SPLIT_LOCKS_GUARD:
        return _SPLIT_LOCKS.setdefault(key, threading.Lock())


def _read_id(header: str) -> str:
    token = header[1:].split()[0] if header.startswith("@") and header[1:].split() else header
    return re.sub(r"/[12]$", "", token)


def interleaved_fastq(path: str, pairs: int = 200) -> bool:
    """True when a FASTQ holds both mates of each read pair one after the other."""
    source = native_path(path)
    if not source.name.lower().endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        return False
    try:
        stat = source.stat()
    except OSError:
        return False
    key = (str(source), stat.st_size, stat.st_mtime_ns)
    if key in _INTERLEAVED_CACHE:
        return _INTERLEAVED_CACHE[key]
    ids: list[str] = []
    try:
        opener = gzip.open if source.name.lower().endswith(".gz") else open
        with opener(source, "rt", encoding="utf-8", errors="replace") as handle:
            while len(ids) < 2 * pairs:
                header = handle.readline()
                if not header:
                    break
                handle.readline(), handle.readline(), handle.readline()
                ids.append(_read_id(header.strip()))
    except (OSError, EOFError):
        return False
    count = len(ids) - len(ids) % 2
    result = bool(
        count >= 20
        and all(ids[index] == ids[index + 1] for index in range(0, count, 2))
        and all(ids[index] != ids[index + 2] for index in range(0, count - 2, 2))
    )
    _INTERLEAVED_CACHE[key] = result
    return result


def split_interleaved_fastq(path: str) -> tuple[str, str]:
    """Write R1/R2 copies of an interleaved FASTQ to studio-data/interleaved/ (reused when unchanged)."""
    source = native_path(path)
    stat = source.stat()
    folder = INTERLEAVED_DIR / hashlib.sha1(str(source.resolve()).encode("utf-8")).hexdigest()[:12]
    stem = strip_sequence_suffix(source.name)
    r1, r2 = folder / f"{stem}_R1.fastq.gz", folder / f"{stem}_R2.fastq.gz"
    marker = folder / f"{stem}.split.json"
    expected = {"source": str(source), "bytes": stat.st_size, "mtime_ns": stat.st_mtime_ns}
    with _split_lock(str(r1)):
        if marker.is_file() and r1.is_file() and r2.is_file():
            try:
                recorded = json.loads(marker.read_text(encoding="utf-8"))
                if all(recorded.get(field) == value for field, value in expected.items()):
                    return str(r1), str(r2)
            except (OSError, ValueError):
                pass
        return _write_split(source, folder, r1, r2, marker, expected)


def _write_split(source: Path, folder: Path, r1: Path, r2: Path, marker: Path,
                 expected: dict[str, Any]) -> tuple[str, str]:
    folder.mkdir(parents=True, exist_ok=True)
    # Unique temporary names: even another Studio process cannot collide with this write.
    token = f"{os.getpid()}-{threading.get_ident()}"
    part1, part2 = r1.with_name(f"{r1.name}.{token}.part"), r2.with_name(f"{r2.name}.{token}.part")
    pairs = 0
    opener = gzip.open if source.name.lower().endswith(".gz") else open
    try:
        with opener(source, "rt", encoding="utf-8", errors="replace") as handle, \
                gzip.open(part1, "wt", compresslevel=4, encoding="utf-8") as out1, \
                gzip.open(part2, "wt", compresslevel=4, encoding="utf-8") as out2:
            while True:
                first = [handle.readline() for _ in range(4)]
                if not first[0]:
                    break
                second = [handle.readline() for _ in range(4)]
                if not second[0] or not second[3]:
                    raise ValueError(f"{source.name} ends with an unpaired read.")
                if _read_id(first[0].strip()) != _read_id(second[0].strip()):
                    raise ValueError(f"{source.name}: read {pairs * 2 + 1} and the next read are not mates "
                                     f"({first[0].strip()[:40]} / {second[0].strip()[:40]}).")
                out1.writelines(first)
                out2.writelines(second)
                pairs += 1
        part1.replace(r1)
        part2.replace(r2)
    except BaseException:
        part1.unlink(missing_ok=True)
        part2.unlink(missing_ok=True)
        raise
    marker.write_text(json.dumps({**expected, "pairs": pairs, "r1": r1.name, "r2": r2.name,
                                  "split_at": datetime.now(timezone.utc).isoformat()}, indent=1), encoding="utf-8")
    return str(r1), str(r2)


def _split_or_issue(path: str) -> tuple[tuple[str, str] | None, str]:
    try:
        return split_interleaved_fastq(path), ""
    except (OSError, ValueError, EOFError) as error:
        return None, f"{Path(path.replace(chr(92), '/')).name} holds paired reads in one file, but splitting it failed: {error}"


def interleaved_copies(rows: list[dict[str, str]]) -> int:
    root = str(INTERLEAVED_DIR)
    return sum(1 for row in rows if str(row.get("r1", "")).startswith(root))


def build_samplesheet(payload: dict[str, Any]) -> tuple[list[dict[str, str]], list[str]]:
    mode = canonical_analysis_mode(payload.get("analysis_mode"))
    read_type = str(payload.get("read_type", "short"))
    files = payload.get("sequence_files") or []
    if mode == COMBINED_PANEL_MODE:
        files = infer_combined_panel_pairs(files)
    issues: list[str] = []
    grouped: dict[tuple[str, str], dict[str, Any]] = {}

    if mode not in ALLOWED_MODES:
        issues.append("Select a supported analysis mode.")
    if not files:
        issues.append("Add at least one FASTQ.GZ, FASTQ, FASTA.GZ or BAM file.")

    for item in files:
        if isinstance(item, str):
            item = {"path": item}
        raw_path = str(item.get("path", "")).strip().strip('"')
        if not raw_path:
            continue
        stored_path = str(native_path(raw_path)) if os.name != "nt" else raw_path
        marker = str(item.get("marker_type") or ("16s" if mode == "generic_16s" else "")).lower()
        if marker in {"target", "target-species", "target species"}:
            marker = "target_species"
        if mode == COMBINED_PANEL_MODE and marker not in {"16s", "target_species"}:
            issues.append(f"Combined-panel file {raw_path} must use marker type 16s or target_species.")
            continue
        detected_sample, mate = sample_and_mate(raw_path)
        raw_requested_sample = str(item.get("sample_id", "")).strip()
        requested_sample = safe_slug(raw_requested_sample) if raw_requested_sample else ""
        sample = requested_sample or detected_sample
        key = (sample, marker)
        group = grouped.setdefault(key, {"sample_id": sample, "marker": marker, "r1": "", "r2": "", "bam": "", "barcode": ""})
        if item.get("barcode"):
            group["barcode"] = str(item.get("barcode", "")).strip()
        low = raw_path.lower()
        if low.endswith(".bam"):
            if group["bam"]:
                issues.append(f"More than one BAM was assigned to {sample}/{marker}.")
            group["bam"] = stored_path
        elif mate == 2:
            if group["r2"]:
                issues.append(f"More than one R2 was assigned to {sample}/{marker}.")
            group["r2"] = stored_path
        else:
            if group["r1"]:
                issues.append(f"More than one R1/single read was assigned to {sample}/{marker}.")
            group["r1"] = stored_path

    # Paired reads stored in one file (both mates of each pair one after the other, as SRA
    # tools write them) are split into R1/R2 copies in the Studio workspace; originals stay untouched.
    if mode == "generic_16s":
        candidates = [group for group in grouped.values() if group["r1"] and not group["r2"] and not group["bam"]
                      and interleaved_fastq(group["r1"])]
        if candidates:
            from concurrent.futures import ThreadPoolExecutor
            with ThreadPoolExecutor(max_workers=min(4, len(candidates))) as pool:
                results = list(pool.map(lambda group: _split_or_issue(group["r1"]), candidates))
            for group, (pair, problem) in zip(candidates, results):
                if pair:
                    group["r1"], group["r2"] = pair
                else:
                    issues.append(problem)

    rows: list[dict[str, str]] = []
    run_id = safe_slug(str(payload.get("project_name", "ANTRADRISHTI_RUN"))).upper()
    platform = platform_for(mode, str(payload.get("platform", "")).strip() or None)
    for (_, marker), group in sorted(grouped.items()):
        if group["r2"] and not group["r1"]:
            issues.append(f"R2 has no matching R1 for {group['sample_id']}/{marker}.")
        layout = "paired" if group["r1"] and group["r2"] else "single"
        row = {field: "" for field in SAMPLESHEET_FIELDS}
        row.update({
            "sample_id": group["sample_id"],
            "library_id": f"{group['sample_id']}_{marker.upper()}",
            "r1": group["r1"], "r2": group["r2"], "bam": group["bam"],
            "analysis_mode": mode, "marker_type": marker, "read_type": read_type,
            "layout": layout, "platform": platform, "run_id": run_id,
            "chip_type": str(payload.get("chip_type", "")),
            "barcode": group["barcode"],
            "primer_set": str(payload.get("primer_set", "")),
            "region": str(payload.get("region", "")),
            "primer_status": str(payload.get("primer_status") or ("present" if payload.get("primer_forward") else "absent")),
            "control_type": "sample",
        })
        rows.append(row)

    if mode == COMBINED_PANEL_MODE and rows:
        markers = {row["marker_type"] for row in rows}
        if "16s" not in markers:
            issues.append("Combined panel requires at least one 16S community library.")
        if "target_species" not in markers and not payload.get("ion_target_results"):
            issues.append("Add Target Species Pool reads or a compatible Target Species result table.")
        if "target_species" in markers:
            by_sample: dict[str, list[dict[str, str]]] = {}
            for row in rows:
                by_sample.setdefault(row["sample_id"], []).append(row)
            for sample_id, sample_rows in by_sample.items():
                sample_markers = {row["marker_type"] for row in sample_rows}
                if sample_markers != {"16s", "target_species"}:
                    missing = sorted({"16s", "target_species"} - sample_markers)
                    issues.append(f"Combined-panel sample {sample_id} has an incomplete T/S pair; missing {', '.join(missing)} library.")
                barcodes = [row["barcode"] for row in sample_rows if row["barcode"]]
                if len(barcodes) != len(set(barcodes)):
                    issues.append(f"Combined-panel sample {sample_id} must use distinct barcodes for its T and S libraries.")
    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        primer_status = str(payload.get("primer_status") or ("present" if payload.get("primer_forward") else "absent"))
        if primer_status == "auto":
            issues.append("Automatic primer detection was inconclusive; provide primers or explicitly choose already trimmed/do not trim.")
        elif primer_status not in {"present", "already_trimmed", "absent"}:
            issues.append("Primer status must be present, already_trimmed, or absent.")
        if primer_status == "present" and not payload.get("primer_forward"):
            issues.append("Provide the forward primer sequence when primer status is present.")
    return rows, issues


def normalize_metadata(payload: dict[str, Any], sample_ids: list[str]) -> tuple[list[dict[str, str]], list[str]]:
    incoming = payload.get("metadata") or []
    by_sample = {str(row.get("sample_id", "")).strip(): row for row in incoming if isinstance(row, dict)}
    rows: list[dict[str, str]] = []
    issues: list[str] = []
    for sample_id in sample_ids:
        source = by_sample.get(sample_id, {})
        row = {field: str(source.get(field, "")).strip() for field in METADATA_FIELDS}
        row["sample_id"] = sample_id
        row["subject_id"] = row["subject_id"] or sample_id
        row["control_type"] = row["control_type"] or "sample"
        rows.append(row)
    extras = sorted(set(by_sample) - set(sample_ids) - {""})
    if extras:
        issues.append("Metadata contains samples not present in sequence files: " + ", ".join(extras))
    return rows, issues


def native_path(value: str) -> Path:
    value = value.strip()
    if os.name != "nt" and re.match(r"^[A-Za-z]:[\\/]", value):
        drive = value[0].lower()
        tail = value[2:].replace("\\", "/").lstrip("/")
        return Path(f"/mnt/{drive}/{tail}")
    return Path(value).expanduser()


def score_primer_catalogue(sequences: list[str], direction: str) -> list[dict[str, Any]]:
    """Score the V1-V9 primer catalogue (studio/primer_sites.py) as present near read starts."""
    return score_present_primers(sequences, direction)


_CLASSIFIERS_MODULE = None


def classifiers():
    """Load bin/gmp_classifiers.py (standard library only) once, without changing sys.path."""
    global _CLASSIFIERS_MODULE
    if _CLASSIFIERS_MODULE is None:
        import importlib.util
        spec = importlib.util.spec_from_file_location("gmp_classifiers", ROOT / "bin" / "gmp_classifiers.py")
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)
        _CLASSIFIERS_MODULE = module
    return _CLASSIFIERS_MODULE


DATABASE_INSTALLS = STATE / "database_installs"
DATABASE_PROCESSES: dict[str, subprocess.Popen[str]] = {}


def database_install_state(classifier_id: str) -> dict[str, Any]:
    path = DATABASE_INSTALLS / f"{classifier_id}.json"
    if not path.exists():
        return {}
    state = json.loads(path.read_text(encoding="utf-8"))
    with PROCESS_LOCK:
        process = DATABASE_PROCESSES.get(classifier_id)
    log_path = DATABASE_INSTALLS / f"{classifier_id}.log"
    log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
    percents = re.findall(r"Downloading [^:\r\n]*:\s*(\d+)%", log_text)
    state["percent"] = int(percents[-1]) if percents else 0
    if state.get("status") == "running" and (process is None or process.poll() is not None):
        exit_code = process.poll() if process is not None else None
        state["status"] = "completed" if exit_code == 0 else "failed"
        if state["status"] == "failed":
            lines = [line for line in re.split(r"[\r\n]+", log_text) if line.strip() and "Downloading" not in line]
            state["error"] = " ".join(lines[-3:])[-400:] or "The download stopped before finishing."
        path.write_text(json.dumps(state, indent=2), encoding="utf-8")
    return state


SEPP_DIR = ROOT / "references" / "sepp"
SEPP_LABELS = {
    "sepp-refs-silva-128.qza": "SILVA 128 reference tree (SEPP)",
    "sepp-refs-gg-13-8.qza": "Greengenes 13_8 reference tree (SEPP)",
}
SEPP_PREFERENCE = ["sepp-refs-silva-128.qza", "sepp-refs-gg-13-8.qza"]


def sepp_references() -> list[dict[str, str]]:
    """Installed SEPP reference trees, preferred first."""
    if not SEPP_DIR.is_dir():
        return []
    found = [path for path in SEPP_DIR.glob("*.qza") if path.is_file()]
    found.sort(key=lambda p: (SEPP_PREFERENCE.index(p.name) if p.name in SEPP_PREFERENCE else 99, p.name))
    return [{"file": p.name, "path": str(p), "label": SEPP_LABELS.get(p.name, p.name)} for p in found]


def phylogeny_choice(payload: dict[str, Any]) -> dict[str, str]:
    """Studio tree choice -> Nextflow params. '' = best installed reference, 'denovo', or a reference file name."""
    choice = str(payload.get("phylogeny_reference", "") or "").strip()
    installed = sepp_references()
    if choice == "denovo":
        return {"phylogeny_method": "denovo"}
    if choice:
        match = next((ref for ref in installed if ref["file"] == choice), None)
        if not match:
            raise ValueError(f"SEPP reference '{choice}' is not installed in references/sepp/.")
        return {"phylogeny_method": "sepp", "sepp_reference": match["path"]}
    return {"phylogeny_method": "sepp", "sepp_reference": installed[0]["path"]} if installed else {"phylogeny_method": "denovo"}


def database_catalogue() -> dict[str, Any]:
    catalogue = classifiers().catalogue_status()
    for entry in catalogue["classifiers"]:
        install = database_install_state(entry["id"])
        if install.get("status") == "running":
            entry["status"] = "installing"
        entry["install"] = install
    catalogue["sepp_references"] = sepp_references()
    return catalogue


def launch_database_install(payload: dict[str, Any]) -> dict[str, Any]:
    """Download one pinned classifier in the background with the checksum-verifying installer."""
    classifier_id = str(payload.get("id", "")).strip()
    module = classifiers()
    if classifier_id not in module.BY_ID:
        raise ValueError(f"Unknown database '{classifier_id}'.")
    with PROCESS_LOCK:
        running = DATABASE_PROCESSES.get(classifier_id)
        if running is not None and running.poll() is None:
            return {"id": classifier_id, "status": "running"}
    if module.status(classifier_id) == "installed":
        return {"id": classifier_id, "status": "completed"}
    DATABASE_INSTALLS.mkdir(parents=True, exist_ok=True)
    command = [sys.executable, str(ROOT / "bin" / "setup_references.py"), "--classifier", classifier_id]
    log_handle = (DATABASE_INSTALLS / f"{classifier_id}.log").open("w", encoding="utf-8")
    process = subprocess.Popen(command, cwd=str(ROOT), stdout=log_handle, stderr=subprocess.STDOUT,
                               stdin=subprocess.DEVNULL, text=True)
    log_handle.close()
    state = {"id": classifier_id, "status": "running", "started_at": utc_now(), "pid": process.pid}
    (DATABASE_INSTALLS / f"{classifier_id}.json").write_text(json.dumps(state, indent=2), encoding="utf-8")
    with PROCESS_LOCK:
        DATABASE_PROCESSES[classifier_id] = process
    return state


GMREPO_CACHE = STATE / "gmrepo_comparisons.json"
COMPARISON_JOBS: dict[str, threading.Thread] = {}
COMPARISON_LOCK = threading.Lock()
GROUPING_SKIP = {"sample_id", "biological_sample_id", "subject_id", "notes", "collection_date", "age", "bmi",
                 "control_type"}


def split_group_list(value: Any) -> list[str]:
    items = value if isinstance(value, list) else str(value or "").split(",")
    return list(dict.fromkeys(str(item).strip() for item in items if str(item).strip()))


def gmrepo_suggest(payload: dict[str, Any]) -> dict[str, Any]:
    """From the study's group names: which groups match a chosen comparison's phenotypes, or, with
    no comparison chosen yet, which GMrepo comparisons fit the study at all."""
    groups = [str(g) for g in payload.get("groups") or [] if str(g).strip()]
    module = gmrepo()
    if payload.get("term1") or payload.get("term2"):
        return module.suggest_groups(str(payload.get("term1", "")), str(payload.get("term2", "")), groups)
    return {"comparisons": module.suggest_comparisons(gmrepo_state()["comparisons"], groups)}


def resolve_gmrepo_choice(choice: str) -> str:
    """A fetched snapshot path, or 'mesh:D…/D…' for a GMrepo comparison to fetch now."""
    choice = str(choice or "").strip()
    if choice.startswith("mesh:"):
        mesh1, _, mesh2 = choice[5:].partition("/")
        fetch_gmrepo({"mesh_id1": mesh1, "mesh_id2": mesh2})
        return str(gmrepo().snapshot_path(mesh1, mesh2))
    return choice


# ---- Study comparisons for finished runs ------------------------------------------------------
# Rebuild the study-group summary (16S/Target/function by group, GMrepo marker comparison) and the
# report from a finished run's results, without re-running Nextflow. Earlier versions are kept in
# results/report_backup_<time>/ and the run's own files are never deleted.

def _comparison_dir(run_id: str) -> Path:
    return RUNS / run_id / "comparisons"


def _read_json(path: Path, default: Any) -> Any:
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def _active_metadata(run_id: str) -> tuple[Path | None, str]:
    settings = _read_json(_comparison_dir(run_id) / "settings.json", {})
    imported = settings.get("metadata_file")
    if imported and (_comparison_dir(run_id) / imported).is_file():
        return _comparison_dir(run_id) / imported, "imported"
    original = RUNS / run_id / "metadata.csv"
    if original.is_file():
        with original.open(encoding="utf-8-sig", newline="") as handle:
            if any(any((value or "").strip() for key, value in row.items() if key != "sample_id") for row in csv.DictReader(handle)):
                return original, "run"
    return None, ""


def grouping_columns(metadata: Path) -> list[dict[str, Any]]:
    """Metadata columns that can define study groups: 2 to 12 distinct values among biological samples."""
    with metadata.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    found = []
    for column in (rows[0].keys() if rows else []):
        if column in GROUPING_SKIP:
            continue
        counts: dict[str, int] = {}
        canonical: dict[str, str] = {}
        for row in rows:
            if str(row.get("control_type", "")).strip().lower() not in {"", "sample"}:
                continue
            label = re.sub(r"\s+", " ", str(row.get(column, "") or "").strip())
            if label:
                label = canonical.setdefault(label.lower(), label)
                counts[label] = counts.get(label, 0) + 1
        if 2 <= len(counts) <= 12:
            found.append({"column": column, "groups": counts})
    found.sort(key=lambda item: (item["column"] != "group", item["column"]))
    return found


def comparison_state(run_id: str) -> dict[str, Any]:
    state = reconcile_run_state(run_id)
    results = RUNS / run_id / "results"
    available = state.get("status") == "completed" and (results / "gut_microbiome_report.json").is_file()
    metadata, source = _active_metadata(run_id)
    settings = _read_json(_comparison_dir(run_id) / "settings.json", {})
    current = _read_json(results / "statistics" / "group_summary" / "group_summary.json", {})
    gm = ((current.get("sections") or {}).get("gmrepo") or {})
    if not settings and current:
        settings = {"group_column": current.get("group_column", ""),
                    "gmrepo_group1": gm.get("group1", ""),
                    "gmrepo_group2": gm.get("groups2") or ([gm["group2"]] if gm.get("group2") else [])}
    job = _read_json(_comparison_dir(run_id) / "job.json", {})
    with COMPARISON_LOCK:
        thread = COMPARISON_JOBS.get(run_id)
    if job.get("status") == "running" and not (thread and thread.is_alive()):
        job.update(status="failed", error="Studio restarted while the update was running; start it again.")
    return {
        "available": available,
        "reason": "" if available else "Comparisons can be updated once the analysis has completed with a report.",
        "metadata": {"source": source, "name": metadata.name if metadata else "",
                     "columns": grouping_columns(metadata) if metadata else []},
        "settings": settings, "job": job,
        "current": {"group_column": current.get("group_column"),
                    "groups": [g.get("name") for g in current.get("groups") or []],
                    "gmrepo_status": gm.get("status"),
                    "gmrepo": f'{gm.get("term1")} vs {gm.get("term2")}' if gm.get("status") == "AVAILABLE" else ""},
        "gmrepo_installed": [{"path": s["path"], "term1": s["phenotype1"]["term"], "term2": s["phenotype2"]["term"],
                              "fetched_at_utc": s.get("fetched_at_utc")} for s in gmrepo().installed_snapshots()],
    }


def import_run_metadata(run_id: str, payload: dict[str, Any]) -> dict[str, Any]:
    """Match a new metadata sheet to a finished run's libraries and keep it beside the run."""
    state = reconcile_run_state(run_id)
    table = native_path(str(payload.get("path", ""))).resolve()
    if not table.is_file() or not table.name.lower().endswith(TABLE_UPLOAD_SUFFIXES):
        raise ValueError("Select a readable CSV, TSV, XLSX or XLS metadata file.")
    with (RUNS / run_id / "samplesheet.csv").open(encoding="utf-8-sig", newline="") as handle:
        libraries = list(csv.DictReader(handle))
    files = [{**row, "path": row.get("r1") or row.get("bam") or row.get("library_id", ""),
              "sequencing_run": row.get("run_id", "")} for row in libraries]
    result = import_metadata(table, files, str(state.get("analysis_mode", "")), str(payload.get("group_column", "") or ""))
    by_id = {row["sample_id"]: row for row in result["metadata"]}
    rows: dict[str, dict[str, str]] = {}
    for original, updated in zip(libraries, result["sequence_files"]):
        record = by_id.get(updated.get("sample_id", ""))
        if record and original.get("sample_id"):
            # Keep the run's own sample id (which names its results) and remember the sheet's id.
            rows.setdefault(original["sample_id"], {**record, "sample_id": original["sample_id"],
                                                     "biological_sample_id": record["sample_id"]})
    if not rows:
        raise ValueError("No row in this sheet matched the run's libraries (by sample id or barcode).")
    target = _comparison_dir(run_id)
    target.mkdir(parents=True, exist_ok=True)
    name = f"metadata_{datetime.now():%Y%m%d-%H%M%S}.csv"
    fields = list(dict.fromkeys(["sample_id", "biological_sample_id", *METADATA_FIELDS]))
    write_csv(target / name, fields, list(rows.values()))
    settings = _read_json(target / "settings.json", {})
    settings["metadata_file"] = name
    (target / "settings.json").write_text(json.dumps(settings, indent=2), encoding="utf-8")
    return {**comparison_state(run_id), "import_warnings": result.get("warnings", []),
            "matched_samples": len(rows), "total_samples": len({row.get("sample_id") for row in libraries})}


def launch_comparison_update(run_id: str, payload: dict[str, Any]) -> dict[str, Any]:
    info = comparison_state(run_id)
    if not info["available"]:
        raise ValueError(info["reason"])
    with COMPARISON_LOCK:
        thread = COMPARISON_JOBS.get(run_id)
        if thread and thread.is_alive():
            raise ValueError("An update of this run's comparisons is already running.")
    metadata, _ = _active_metadata(run_id)
    if not metadata:
        raise ValueError("This run has no metadata with study groups. Add a metadata sheet first.")
    column = str(payload.get("group_column", "") or "").strip()
    columns = {item["column"]: item["groups"] for item in info["metadata"]["columns"]}
    if column not in columns:
        raise ValueError("Choose a metadata column that holds at least two study groups.")
    groups = {g.lower(): g for g in columns[column]}
    settings = {"metadata_file": (_read_json(_comparison_dir(run_id) / "settings.json", {}).get("metadata_file")),
                "group_column": column, "gmrepo_markers": "", "gmrepo_group1": "", "gmrepo_group2": []}
    markers = str(payload.get("gmrepo_markers", "") or "").strip()
    if markers.startswith("mesh:"):
        markers = resolve_gmrepo_choice(markers)
        info = comparison_state(run_id)
    if markers:
        installed = {s["path"] for s in info["gmrepo_installed"]}
        if markers not in installed:
            raise ValueError("Choose a GMrepo comparison that has been fetched (and whose checksum still matches).")
        group1 = groups.get(str(payload.get("gmrepo_group1", "")).strip().lower())
        group2 = [groups.get(g.lower()) for g in split_group_list(payload.get("gmrepo_group2"))]
        if not group1 or not group2 or None in group2 or group1 in group2:
            raise ValueError(f"Match GMrepo's phenotypes to groups in '{column}': one reference group and at least "
                             f"one different group to compare. Groups: {', '.join(columns[column])}.")
        settings.update(gmrepo_markers=markers, gmrepo_group1=group1, gmrepo_group2=group2)
    target = _comparison_dir(run_id)
    target.mkdir(parents=True, exist_ok=True)
    job = {"status": "running", "started_at": utc_now(), "settings": settings, "step": "Starting"}
    (target / "job.json").write_text(json.dumps(job, indent=2), encoding="utf-8")
    thread = threading.Thread(target=_run_comparison_update, args=(run_id, metadata, settings), daemon=True)
    with COMPARISON_LOCK:
        COMPARISON_JOBS[run_id] = thread
    thread.start()
    return comparison_state(run_id)


def _run_comparison_update(run_id: str, metadata: Path, settings: dict[str, Any]) -> None:
    run_dir = RUNS / run_id
    results = run_dir / "results"
    target = _comparison_dir(run_id)
    job_path = target / "job.json"
    job = _read_json(job_path, {})
    log = (target / "job.log").open("a", encoding="utf-8")
    log.write(f"\n--- comparison update {utc_now()} ---\n{json.dumps(settings)}\n")

    def step(name: str) -> None:
        job["step"] = name
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        log.write(f"[{utc_now()}] {name}\n")
        log.flush()

    def call(args: list[str]) -> None:
        completed = subprocess.run([sys.executable, *args], cwd=str(ROOT), stdout=log, stderr=subprocess.STDOUT,
                                   stdin=subprocess.DEVNULL, timeout=3600)
        if completed.returncode:
            raise RuntimeError(f"{Path(args[0]).name} failed (exit {completed.returncode}); see comparisons/job.log")

    params = _read_json(run_dir / "params.json", {})
    group_summary = results / "statistics" / "group_summary"
    staging = results / "statistics" / "group_summary.updating"
    backup = results / f"report_backup_{datetime.now():%Y%m%d-%H%M%S}"
    report_files = ["gut_microbiome_report.html", "gut_microbiome_report_portable.html", "gut_microbiome_report.json"]
    swapped = False
    try:
        if staging.exists():
            shutil.rmtree(staging)  # an unfinished staging folder from an earlier, interrupted update
        staging.mkdir(parents=True)
        args = [str(ROOT / "bin" / "gmp_group_summary.py"), "--results", str(results), "--metadata", str(metadata),
                "--group-column", settings["group_column"], "--output-dir", str(staging),
                "--min-16s-reads", str(params.get("group_summary_min_16s_reads", 1000)),
                "--min-target-reads", str(params.get("group_summary_min_target_reads", 1000)),
                "--seed", str(params.get("statistics_seed", 17)),
                "--permutations", str(params.get("statistics_permutations", 999))]
        if settings.get("gmrepo_markers"):
            snapshot = Path(settings["gmrepo_markers"])
            (staging / "gmrepo_snapshot").mkdir()
            for source in (snapshot, snapshot.with_suffix(".json")):
                shutil.copy2(source, staging / "gmrepo_snapshot" / source.name)
            args += ["--gmrepo-markers", str(staging / "gmrepo_snapshot" / snapshot.name),
                     "--gmrepo-group1", settings["gmrepo_group1"], "--gmrepo-group2", ",".join(settings["gmrepo_group2"])]
        step("Summarising study groups and GMrepo markers")
        call(args)
        step("Saving the previous version")
        backup.mkdir()
        for name in report_files:
            if (results / name).is_file():
                shutil.copy2(results / name, backup / name)
        if group_summary.exists():
            shutil.move(str(group_summary), str(backup / "group_summary"))
        shutil.move(str(staging), str(group_summary))
        swapped = True
        step("Rebuilding the report")
        call([str(ROOT / "bin" / "gmp_report.py"), "--results", str(results),
              "--output", str(results / "gut_microbiome_report.json"),
              "--html", str(results / "gut_microbiome_report.html"),
              "--portable-html", str(results / "gut_microbiome_report_portable.html")])
        job.update(status="completed", finished_at=utc_now(), backup=backup.name, step="Done")
        history = _read_json(target / "history.json", [])
        history.append({"finished_at": job["finished_at"], "settings": settings, "backup": backup.name})
        (target / "history.json").write_text(json.dumps(history, indent=2), encoding="utf-8")
        saved = _read_json(target / "settings.json", {})
        saved.update(settings)
        (target / "settings.json").write_text(json.dumps(saved, indent=2), encoding="utf-8")
    except Exception as exc:  # restore the previous version if the new one was already in place
        log.write(traceback.format_exc())
        if swapped:
            try:
                shutil.rmtree(group_summary, ignore_errors=True)
                if (backup / "group_summary").exists():
                    shutil.copytree(backup / "group_summary", group_summary)
                for name in report_files:
                    if (backup / name).is_file():
                        shutil.copy2(backup / name, results / name)
            except Exception:
                log.write(traceback.format_exc())
        elif not group_summary.exists() and (backup / "group_summary").exists():
            shutil.move(str(backup / "group_summary"), str(group_summary))
        shutil.rmtree(staging, ignore_errors=True)
        job.update(status="failed", finished_at=utc_now(), error=str(exc))
    finally:
        job_path.write_text(json.dumps(job, indent=2), encoding="utf-8")
        log.close()


def gmrepo():
    return _load_bin_module("gmp_gmrepo")


def gmrepo_state(refresh: bool = False) -> dict[str, Any]:
    """Installed GMrepo snapshots plus GMrepo's list of comparisons (cached for a week)."""
    module = gmrepo()
    comparisons: list[dict] = []
    error = ""
    try:
        fresh = GMREPO_CACHE.is_file() and time.time() - GMREPO_CACHE.stat().st_mtime < 7 * 86400
        if fresh and not refresh:
            comparisons = json.loads(GMREPO_CACHE.read_text(encoding="utf-8"))
        else:
            comparisons = module.list_comparisons()
            GMREPO_CACHE.parent.mkdir(parents=True, exist_ok=True)
            GMREPO_CACHE.write_text(json.dumps(comparisons), encoding="utf-8")
    except Exception as exc:  # GMrepo unreachable: installed snapshots still work.
        error = f"GMrepo could not be reached ({exc}). Installed comparisons can still be used."
        if GMREPO_CACHE.is_file():
            comparisons = json.loads(GMREPO_CACHE.read_text(encoding="utf-8"))
    installed = [{"path": s["path"], "mesh_id1": s["phenotype1"]["mesh_id"], "term1": s["phenotype1"]["term"],
                  "mesh_id2": s["phenotype2"]["mesh_id"], "term2": s["phenotype2"]["term"],
                  "fetched_at_utc": s.get("fetched_at_utc"), "rows": s.get("rows"),
                  "projects": s.get("projects")} for s in module.installed_snapshots()]
    return {"installed": installed, "comparisons": comparisons, "error": error, "citation": module.CITATION}


def fetch_gmrepo(payload: dict[str, Any]) -> dict[str, Any]:
    mesh1, mesh2 = str(payload.get("mesh_id1", "")).strip(), str(payload.get("mesh_id2", "")).strip()
    module = gmrepo()
    known = {(c["mesh_id1"], c["mesh_id2"]) for c in gmrepo_state()["comparisons"]}
    if known and (mesh1, mesh2) not in known:
        raise ValueError("That pair is not a GMrepo phenotype comparison with marker taxa.")
    module.fetch_comparison(mesh1, mesh2)
    return gmrepo_state()


def selected_databases(payload: dict[str, Any]) -> dict[str, str]:
    """Family -> catalogue classifier id chosen in Studio (blank families are not used)."""
    raw = payload.get("taxonomy_databases") or {}
    if not isinstance(raw, dict):
        return {}
    families = classifiers().FAMILIES
    return {family: str(value).strip() for family, value in raw.items()
            if family in families and str(value or "").strip()}


def _bam_reader():
    """Load bin/gmp_bam_reader.py (standard library only) without changing sys.path."""
    import importlib.util
    spec = importlib.util.spec_from_file_location("gmp_bam_reader", ROOT / "bin" / "gmp_bam_reader.py")
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def read_fastq_sequences(path: str, limit: int = 5000) -> list[str]:
    source = native_path(path)
    if source.name.lower().endswith(".bam"):
        return _bam_reader().read_bam_sequences(source, limit)
    opener = gzip.open if source.name.lower().endswith(".gz") else open
    sequences: list[str] = []
    with opener(source, "rt", encoding="utf-8", errors="replace") as handle:
        fasta = source.name.lower().endswith((".fasta", ".fa", ".fasta.gz", ".fa.gz"))
        if fasta:
            current: list[str] = []
            for line in handle:
                line = line.strip()
                if line.startswith(">"):
                    if current:
                        sequences.append("".join(current))
                        if len(sequences) >= limit:
                            break
                    current = []
                elif line:
                    current.append(line)
            if current and len(sequences) < limit:
                sequences.append("".join(current))
            return sequences
        for _ in range(limit):
            header = handle.readline()
            sequence = handle.readline().strip()
            handle.readline()
            handle.readline()
            if not header or not sequence:
                break
            sequences.append(sequence)
    return sequences


def detect_primers(payload: dict[str, Any]) -> dict[str, Any]:
    rows, issues = build_samplesheet(payload)
    if issues and not rows:
        raise ValueError("Cannot inspect primers until sequence files are detected.")
    mode = canonical_analysis_mode(payload.get("analysis_mode"))
    # Target Species reads are produced by a different multiplex primer pool and
    # must never dilute or determine the 16S primer decision.
    candidate_rows = [row for row in rows if row.get("marker_type") == "16s"]
    if not candidate_rows:
        raise ValueError("No 16S Gene Pool library is available for primer inspection.")
    r1_sequences: list[str] = []
    r2_sequences: list[str] = []
    inspected = 0
    for row in candidate_rows[:3]:
        if row["r1"] or row.get("bam"):
            # Ion BAM exports are single-end; treat them like R1.
            r1_sequences.extend(read_fastq_sequences(row["r1"] or row["bam"], 5000))
        if row["r2"]:
            r2_sequences.extend(read_fastq_sequences(row["r2"], 5000))
        inspected += 1
    forward_scores = score_primer_catalogue(r1_sequences, "forward")
    reverse_scores = score_primer_catalogue(r2_sequences, "reverse")
    forward = forward_scores[0] if forward_scores else None
    reverse = reverse_scores[0] if reverse_scores else None
    threshold = 0.60
    detected = bool(forward and forward["confidence"] >= threshold and (not r2_sequences or (reverse and reverse["confidence"] >= threshold)))
    max_evidence = max(
        [float(item["confidence"]) for item in forward_scores + reverse_scores] or [0.0]
    )
    reads_inspected = len(r1_sequences) + len(r2_sequences)
    # Torrent/Ion Reporter outputs for this specific dual-pool assay contain
    # filtered and trimmed library reads. With adequate sampling and virtually
    # no catalogue primer evidence, treating the reads as already trimmed is
    # safer than inventing a primer or blocking a valid kit workflow.
    already_trimmed = bool(
        not detected
        and mode == COMBINED_PANEL_MODE
        and reads_inspected >= 250
        and max_evidence <= 0.01
    )
    region = ""
    if detected:
        region = amplicon_region(forward["position"], reverse["position"] if reverse and r2_sequences else None)
    primer_status = "present" if detected else ("already_trimmed" if already_trimmed else "auto")
    # Primers removed before the files were shared: reads start with the conserved 16S sequence
    # immediately next to a catalogued primer site. Offered as a suggestion the user confirms.
    suggestion = None
    if not detected and not already_trimmed:
        trimmed_forward = score_trimmed_sites(r1_sequences, "forward")
        trimmed_reverse = score_trimmed_sites(r2_sequences, "reverse")
        best_forward = trimmed_forward[0] if trimmed_forward else None
        best_reverse = trimmed_reverse[0] if trimmed_reverse else None
        if best_forward and best_forward["confidence"] >= threshold and (
            not r2_sequences or (best_reverse and best_reverse["confidence"] >= threshold)
        ):
            reverse_site = best_reverse if r2_sequences else None
            trimmed_region = amplicon_region(best_forward["position"], reverse_site["position"] if reverse_site else None)
            pair = best_forward["name"] + (f"/{reverse_site['name']}" if reverse_site else "")
            evidence = f"{best_forward['confidence']:.0%} of forward reads start right after the {best_forward['name']} site"
            if reverse_site:
                evidence += f"; {reverse_site['confidence']:.0%} of reverse reads start right after the {reverse_site['name']} site"
            suggestion = {
                "primer_status": "already_trimmed", "forward": best_forward, "reverse": reverse_site,
                "region": trimmed_region, "label": f"Already trimmed ({trimmed_region}, {pair})",
                "evidence": evidence + ".",
                "reference": load_sites().get("reference", {}).get("file", ""),
            }
            region = trimmed_region
    if detected:
        message = "High-confidence primer pair detected."
    elif already_trimmed:
        message = (
            "No catalogued primer sequence was found in the sampled 16S read ends; these combined-panel "
            "reads are classified as already trimmed."
        )
    elif suggestion:
        message = (
            f"No primer sequence is left on the reads, and they start at known primer sites: {suggestion['evidence']} "
            f"This points to {suggestion['label']}. Confirm it to continue."
        )
    else:
        message = (
            "Primer evidence is inconclusive. Choose already trimmed only when confirmed by "
            "the sequencing/export workflow, or provide the actual primer sequences."
        )
    return {
        "detected": detected, "threshold": threshold, "libraries_inspected": inspected,
        "reads_inspected": reads_inspected, "max_primer_confidence": max_evidence,
        "forward": forward, "reverse": reverse, "region": region,
        "primer_status": primer_status, "already_trimmed": already_trimmed,
        "suggestion": suggestion, "message": message,
    }


def apply_automatic_defaults(payload: dict[str, Any]) -> tuple[dict[str, Any], dict[str, Any]]:
    """Apply installed references without requiring users to expose paths."""
    effective = dict(payload)
    overrides: dict[str, Any] = {}
    mode = canonical_analysis_mode(effective.get("analysis_mode"))
    classifier = ROOT / "references" / "silva_classifier.qza"
    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        # Databases picked in Studio fill their classifier path unless an expert path was typed.
        module = classifiers()
        for family, classifier_id in selected_databases(effective).items():
            param = module.FAMILIES[family]["param"]
            typed = str(effective.get(param, "")).strip()
            # A typed path that is itself a catalogue file (for example a restored draft) yields to the picker.
            if classifier_id in module.BY_ID and (not typed or module.classifier_for_path(native_path(typed))):
                path = module.path_for(classifier_id)
                if path.is_file():
                    effective[param] = str(path)
                    overrides[param] = str(path)
    if mode in {"generic_16s", COMBINED_PANEL_MODE} and not str(effective.get("silva_classifier", "")).strip() and classifier.is_file():
        effective["silva_classifier"] = str(classifier)
        overrides["silva_classifier"] = str(classifier)
    if mode == COMBINED_PANEL_MODE:
        strategy = str(effective.get("ion_target_strategy", "vendor")).strip() or "vendor"
        target_results = str(effective.get("ion_target_results", "")).strip()
        target_reference = str(effective.get("ion_target_reference", "")).strip()
        target_metadata = str(effective.get("ion_target_reference_metadata", "")).strip()
        installed_reference = ROOT / "references" / "ion_target_species" / "Microbiome_health_panel_reference.fasta"
        installed_metadata = ROOT / "references" / "ion_target_species" / "target_reference_metadata.tsv"
        if strategy == "vendor" and not target_results and not target_reference and not target_metadata:
            if installed_reference.is_file() and installed_metadata.is_file():
                effective["ion_target_reference"] = str(installed_reference)
                effective["ion_target_reference_metadata"] = str(installed_metadata)
                overrides["ion_target_reference"] = str(installed_reference)
                overrides["ion_target_reference_metadata"] = str(installed_metadata)
        function_database = ROOT / "references" / "ion_target_function" / "target_function_reference.tsv"
        if effective.get("run_target_function") and not str(effective.get("ion_target_function_database", "")).strip() and function_database.is_file():
            effective["ion_target_function_database"] = str(function_database)
            overrides["ion_target_function_database"] = str(function_database)
    return effective, overrides


def validate_payload(payload: dict[str, Any], check_files: bool = True) -> dict[str, Any]:
    payload, option_overrides = apply_automatic_defaults(payload)
    rows, issues = build_samplesheet(payload)
    warnings: list[str] = []
    incomplete: dict[str, list[str]] = {}
    split = interleaved_copies(rows)
    if split:
        warnings.append(
            f"{split} file(s) held both reads of each pair in one file (interleaved paired-end). Studio split them "
            f"into R1/R2 copies in studio-data/interleaved and analyses them as paired-end; your original files are unchanged."
        )

    # A dual-pool Ion run is scientifically interpretable only when a biological
    # sample has both its 16S (S) and Target Species (T) libraries.  Do not fail
    # an otherwise usable cohort because one barcode/library is absent: omit the
    # incomplete biological sample, report exactly what was omitted, and run all
    # complete pairs.  The command-line pipeline still receives a strict,
    # pair-complete samplesheet and therefore never fabricates the missing assay.
    mode = canonical_analysis_mode(payload.get("analysis_mode"))
    if mode == COMBINED_PANEL_MODE and any(
        row.get("marker_type") == "target_species" for row in rows
    ):
        by_sample: dict[str, list[dict[str, str]]] = {}
        for row in rows:
            by_sample.setdefault(row["sample_id"], []).append(row)
        for sample_id, sample_rows in by_sample.items():
            present = {row["marker_type"] for row in sample_rows}
            missing = sorted({"16s", "target_species"} - present)
            if missing:
                incomplete[sample_id] = missing

        if incomplete:
            # build_samplesheet reports incomplete pairs as errors because it is
            # also used by strict non-Studio callers.  Studio explicitly converts
            # only those known pair errors into audited omission warnings.
            pair_errors = {
                f"Combined-panel sample {sample_id} has an incomplete T/S pair; missing {', '.join(missing)} library."
                for sample_id, missing in incomplete.items()
            }
            issues = [issue for issue in issues if issue not in pair_errors]
            rows = [row for row in rows if row["sample_id"] not in incomplete]
            for sample_id in sorted(incomplete, key=natural_sort_key):
                missing = ", ".join(incomplete[sample_id])
                warnings.append(
                    f"Excluded incomplete combined-panel sample {sample_id} from this run: missing {missing} library; "
                    "its unmatched library was omitted."
                )
            if not rows:
                issues.append("Combined-panel analysis requires at least one complete 16S and Target Species T/S pair.")

    sample_ids = sorted({row["sample_id"] for row in rows}, key=natural_sort_key)
    metadata_payload = payload
    if payload.get("metadata_enabled") and incomplete:
        # Metadata for a deliberately omitted incomplete sample is not an error;
        # keep it out of the run-level metadata written for the complete cohort.
        metadata_payload = dict(payload)
        metadata_payload["metadata"] = [
            row for row in (payload.get("metadata") or [])
            if not isinstance(row, dict) or str(row.get("sample_id", "")).strip() not in incomplete
        ]
    metadata, metadata_issues = normalize_metadata(metadata_payload, sample_ids)
    issues.extend(metadata_issues)
    if check_files:
        for row in rows:
            for field in ("r1", "r2", "bam"):
                value = row[field]
                if value and not native_path(value).exists():
                    issues.append(f"Input file does not exist: {value}")
    if len(sample_ids) < 3:
        warnings.append("Fewer than three samples: cohort statistics will be limited.")
    if mode == COMBINED_PANEL_MODE and any(row["sample_id"].startswith("BC") for row in rows):
        warnings.append(
            "AntraDrishti automatically paired consecutive barcodes as Target Species (odd barcode) and "
            "16S community (next even barcode). Import metadata to replace barcode-pair names when desired."
        )
    if payload.get("metadata_enabled"):
        groups = {row["group"] for row in metadata if row["group"]}
        if len(groups) < 2:
            warnings.append("Add at least two metadata groups for comparative statistics, or disable metadata.")
    gmrepo_markers = str(payload.get("gmrepo_markers", "") or "").strip()
    if gmrepo_markers:
        group1 = str(payload.get("gmrepo_group1", "") or "").strip()
        group2 = split_group_list(payload.get("gmrepo_group2"))
        study_groups = {re.sub(r"\s+", " ", row["group"].strip()).lower() for row in metadata if row.get("group")}
        if not payload.get("metadata_enabled"):
            issues.append("The GMrepo marker comparison needs study metadata with groups. Enable metadata or turn the comparison off.")
        elif not group1 or not group2 or group1.lower() in {g.lower() for g in group2}:
            issues.append("For the GMrepo comparison, choose the reference group and at least one different group to compare with it.")
        elif {group1.lower(), *(g.lower() for g in group2)} - study_groups:
            missing = sorted({group1, *group2}, key=str.lower)
            issues.append(f"GMrepo comparison groups must be study groups in your metadata; check: {', '.join(missing)}.")
        if check_files and not native_path(gmrepo_markers).is_file():
            issues.append("The selected GMrepo comparison is not installed. Click Fetch next to it first.")

    mode = canonical_analysis_mode(payload.get("analysis_mode"))
    classifier = str(payload.get("silva_classifier", "")).strip()
    if mode in {"generic_16s", COMBINED_PANEL_MODE} and not classifier:
        issues.append("SILVA classifier path is required for 16S taxonomy.")
    if mode in {"generic_16s", COMBINED_PANEL_MODE}:
        module = classifiers()
        chosen = selected_databases(payload)
        for family, classifier_id in chosen.items():
            entry = module.BY_ID.get(classifier_id)
            param = module.FAMILIES[family]["param"]
            if entry is None or entry["family"] != family:
                issues.append(f"Unknown {module.FAMILIES[family]['label']} database '{classifier_id}'.")
                continue
            typed = str(payload.get(param, "")).strip()
            if (not typed or module.classifier_for_path(native_path(typed))) \
                    and check_files and module.status(classifier_id) != "installed":
                issues.append(f"{entry['label']} is not installed yet. Click Install next to it in "
                              "Taxonomy databases, or choose another database.")
            if entry["region"].startswith("V4") and mode == COMBINED_PANEL_MODE:
                warnings.append(f"{entry['label']} is trained on the V4 region only; the Ion AmpliSeq kit "
                                "sequences several 16S regions, so many ASVs will be unclassified.")
            if entry["experimental"]:
                warnings.append(f"{entry['label']} is marked experimental by QIIME 2. {entry['notes']}")
        try:
            tree = phylogeny_choice(payload)
        except ValueError as error:
            issues.append(str(error))
        else:
            if tree["phylogeny_method"] == "denovo" and mode == COMBINED_PANEL_MODE:
                warnings.append("Phylogenetic tree: no SEPP reference is used. Ion 16S panel ASVs come from several "
                                "16S regions, so a de novo tree is not valid for publication and Faith PD/UniFrac "
                                "are unreliable. Choose a SEPP reference tree.")
        primary = str(payload.get("taxonomy_primary", "") or "").strip()
        if primary:
            primary_params = {"silva": "silva_classifier", "gtdb_ssu": "gtdb_ssu_classifier",
                              "greengenes2": "greengenes2_classifier", "ncbi_refseq_16s": "ncbi_16s_classifier"}
            if primary != "consensus" and primary not in primary_params:
                issues.append(f"Unknown main taxonomy database '{primary}'.")
            elif primary != "consensus" and not (str(payload.get(primary_params[primary], "")).strip()
                                                 or primary in chosen):
                issues.append("The main taxonomy database must also be selected under Taxonomy databases.")
            elif primary == "consensus" and len(
                    {f for f, p in primary_params.items() if f in chosen or str(payload.get(p, "")).strip()}) < 2:
                warnings.append("Consensus taxonomy needs at least two databases; with SILVA alone it equals SILVA.")
    if mode == COMBINED_PANEL_MODE:
        has_raw_target_reads = any(row.get("marker_type") == "target_species" for row in rows)
        target_strategy = str(payload.get("ion_target_strategy", "vendor")).strip() or "vendor"
        target_results = str(payload.get("ion_target_results", "")).strip()
        target_reference = str(payload.get("ion_target_reference", "")).strip()
        target_metadata = str(payload.get("ion_target_reference_metadata", "")).strip()
        has_complete_reference = bool(target_reference and target_metadata)

        if target_strategy not in {"vendor", "16s_panel_screen"}:
            issues.append("Choose either vendor Target Species analysis or the 16S-based panel research screen.")
        elif target_strategy == "16s_panel_screen":
            if target_results or target_reference or target_metadata:
                issues.append(
                    "The 16S panel screen cannot be combined with vendor Target Species results or references; "
                    "clear the Option A/B paths or choose vendor analysis."
                )
            warnings.append(
                "Target Species fallback selected: panel organisms will be screened from species-level 16S "
                "taxonomy and S-pool feature-table read counts. Raw T-pool reads receive QC only. This is not "
                "equivalent to the Ion Reporter 73-target assay."
            )
        elif target_results and (target_reference or target_metadata):
            issues.append(
                "Choose one Target Species mapping source: either an Ion Reporter result table "
                "or the kit-compatible reference FASTA plus reference metadata, not both."
            )
        elif bool(target_reference) != bool(target_metadata):
            issues.append(
                "Raw Target Species mapping requires both the kit-compatible reference FASTA "
                "and its reference-to-species metadata TSV."
            )
        elif has_raw_target_reads and not target_results and not has_complete_reference:
            issues.append(
                "Raw Target Species Pool reads cannot be mapped yet. Supply either an exported "
                "Ion Reporter Target Species result table, or both the kit-compatible "
                "Microbiome_health_panel_reference FASTA and its reference-to-species metadata TSV. "
                "The AntraDrishti species-name catalogue is a reporting overlay, not a nucleotide reference."
            )

        if check_files:
            for label, value in (
                ("Ion Reporter Target Species result table", target_results),
                ("Target Species reference FASTA", target_reference),
                ("Target Species reference metadata", target_metadata),
            ):
                if value and not native_path(value).is_file():
                    issues.append(f"{label} does not exist: {value}")
        target_function_database = str(payload.get("ion_target_function_database", "")).strip()
        if payload.get("run_target_function"):
            if not target_function_database:
                warnings.append(
                    "Target Species reference-functional profiling was disabled because no versioned "
                    "species-to-function database was supplied. The run will continue with Target Species "
                    "read counts, detection and organism-level research context."
                )
                option_overrides["run_target_function"] = False
            elif check_files and not native_path(target_function_database).is_file():
                warnings.append(
                    f"Target Species reference-functional profiling was disabled because its database does not "
                    f"exist: {target_function_database}. The remaining combined-panel analysis will continue."
                )
                option_overrides["run_target_function"] = False
                option_overrides["ion_target_function_database"] = ""
    mock_composition = str(payload.get("mock_expected_composition", "")).strip()
    if mock_composition and mode not in {"generic_16s", COMBINED_PANEL_MODE}:
        issues.append("Mock-community composition testing is available only for 16S analyses.")
    if mock_composition and check_files and not native_path(mock_composition).is_file():
        issues.append(f"Expected mock-community composition table does not exist: {mock_composition}")
    if mock_composition and payload.get("metadata_enabled"):
        control_types = {row.get("control_type", "") for row in metadata}
        if "positive_control" not in control_types:
            warnings.append("An expected mock composition was supplied, but no metadata row is marked positive_control.")
    if payload.get("run_ancombc2"):
        if mode not in {"generic_16s", COMBINED_PANEL_MODE}:
            issues.append("ANCOM-BC2 is available only for 16S analyses.")
        if not payload.get("metadata_enabled"):
            issues.append("ANCOM-BC2 requires cohort metadata with a populated group column.")
        else:
            group_counts: dict[str, int] = {}
            for row in metadata:
                group = row.get(str(payload.get("statistics_group_column") or "group"), "")
                if group:
                    group_counts[group] = group_counts.get(group, 0) + 1
            minimum = int(payload.get("ancombc2_min_group_size") or 5)
            contrasts = str(payload.get("ancombc2_contrasts") or "").strip()
            if contrasts:
                parsed_contrasts: list[tuple[str, str]] = []
                for item in contrasts.split(","):
                    levels = [level.strip() for level in item.split(":")]
                    if len(levels) != 2 or not all(levels) or levels[0] == levels[1]:
                        issues.append(f"Invalid ANCOM-BC2 contrast '{item}'. Use reference:comparison pairs.")
                        continue
                    parsed_contrasts.append((levels[0], levels[1]))
                for reference, comparison in parsed_contrasts:
                    absent = [level for level in (reference, comparison) if level not in group_counts]
                    if absent:
                        issues.append(f"ANCOM-BC2 contrast {reference}:{comparison} contains absent group(s): {', '.join(absent)}.")
                    elif min(group_counts[reference], group_counts[comparison]) < minimum:
                        warnings.append(
                            f"ANCOM-BC2 contrast {reference}:{comparison} will be marked NOT RUN; "
                            f"each group requires at least {minimum} samples."
                        )
            elif len(group_counts) != 2:
                warnings.append("ANCOM-BC2 requires exactly two groups or pre-specified reference:comparison contrasts.")
            elif any(count < minimum for count in group_counts.values()):
                warnings.append(f"ANCOM-BC2 will be marked NOT RUN because every group requires at least {minimum} samples.")
    return {
        "valid": not issues,
        "issues": sorted(set(issues)),
        "warnings": sorted(set(warnings)),
        "samples": sample_ids,
        "libraries": rows,
        "metadata": metadata,
        "option_overrides": option_overrides,
    }


def write_csv(path: Path, fields: list[str], rows: list[dict[str, str]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def to_wsl_path(path: Path | str) -> str:
    value = str(path)
    match = re.match(r"^([A-Za-z]):[\\/](.*)$", value)
    if not match:
        return value.replace("\\", "/")
    return f"/mnt/{match.group(1).lower()}/{match.group(2).replace(chr(92), '/')}"


WINDOWS_PATH = re.compile(r"^[A-Za-z]:[\\/]")


def _wsl_value(value: Any) -> Any:
    if isinstance(value, str) and WINDOWS_PATH.match(value):
        return to_wsl_path(value)
    if isinstance(value, list):
        return [_wsl_value(item) for item in value]
    if isinstance(value, dict):
        return {key: _wsl_value(item) for key, item in value.items()}
    return value


def convert_run_files_for_wsl(run_dir: Path, backup: bool = False) -> list[str]:
    """Rewrite Windows paths in a run's pipeline inputs as /mnt/<drive>/ paths.

    Studio on Windows hands the run to Nextflow inside Ubuntu (WSL), which cannot open
    C:\\ paths. Converts params.json, samplesheet.csv (r1, r2, bam) and the run's
    databases.yml. With backup=True each changed file is first copied to
    <name>.windows-paths.bak (never overwriting an existing backup). Returns changed names.
    """
    changed: list[str] = []

    def save(path: Path, text: str) -> None:
        if backup:
            copy = path.with_name(path.name + ".windows-paths.bak")
            if not copy.exists():
                shutil.copy2(path, copy)
        path.write_text(text, encoding="utf-8")
        changed.append(path.name)

    params_path = run_dir / "params.json"
    if params_path.is_file():
        params = json.loads(params_path.read_text(encoding="utf-8"))
        converted = _wsl_value(params)
        if converted != params:
            save(params_path, json.dumps(converted, indent=2))
    sheet = run_dir / "samplesheet.csv"
    if sheet.is_file():
        with sheet.open(encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            fields = list(reader.fieldnames or [])
            rows = list(reader)
        new_rows = [{key: (_wsl_value(value) if key in {"r1", "r2", "bam"} else value) for key, value in row.items()}
                    for row in rows]
        if new_rows != rows:
            if backup:
                copy = sheet.with_name(sheet.name + ".windows-paths.bak")
                if not copy.exists():
                    shutil.copy2(sheet, copy)
            write_csv(sheet, fields, new_rows)
            changed.append(sheet.name)
    manifest = run_dir / "databases.yml"
    if manifest.is_file():
        text = manifest.read_text(encoding="utf-8")
        pattern = re.compile(r'^(\s*[\w-]+:\s*)("(?:[^"\\]|\\.)*")[ \t]*$', re.MULTILINE)

        def replace(match: re.Match[str]) -> str:
            try:
                value = json.loads(match.group(2))
            except ValueError:
                return match.group(0)
            return match.group(1) + json.dumps(_wsl_value(value)) if WINDOWS_PATH.match(str(value)) else match.group(0)

        new_text = pattern.sub(replace, text)
        if new_text != text:
            save(manifest, new_text)
    return changed


def machine_limits() -> dict[str, Any]:
    """Largest memory/CPU request one task may make on this machine (WSL allocation minus 1 GB)."""
    try:
        total_gb = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / 1024 ** 3
    except (AttributeError, ValueError, OSError):
        total_gb = 0.0
    memory_gb = max(2, int(total_gb) - 1) if total_gb else 0
    return {"memory_gb": memory_gb, "cpus": os.cpu_count() or 0}


def memory_defaults() -> dict[str, str]:
    """Studio's memory defaults, never larger than this machine can schedule."""
    limit = machine_limits()["memory_gb"] or 20
    return {
        "memory_low": f"{min(4, limit)} GB",
        "memory_medium": f"{min(16, limit)} GB",
        "memory_high": f"{min(20, limit)} GB",
    }


def create_params(payload: dict[str, Any], run_dir: Path) -> dict[str, Any]:
    result_dir = run_dir / "results"
    defaults = memory_defaults()
    limits = machine_limits()
    params: dict[str, Any] = {
        "input": str(run_dir / "samplesheet.csv"),
        "outdir": str(result_dir),
        "analysis_mode": canonical_analysis_mode(payload["analysis_mode"]),
        "read_type": payload.get("read_type", "short"),
        "database_manifest": str(ROOT / "config" / "databases.yml"),
        "memory_low": payload.get("memory_low") or defaults["memory_low"],
        "memory_medium": payload.get("memory_medium") or defaults["memory_medium"],
        "memory_high": payload.get("memory_high") or defaults["memory_high"],
        "picrust2_max_features": int(payload.get("picrust2_max_features", 2000)),
    }
    # Recorded in params.json; Nextflow caps any larger request to these instead of refusing the task.
    if limits["memory_gb"]:
        params["max_memory"] = f"{limits['memory_gb']} GB"
    if limits["cpus"]:
        params["max_cpus"] = limits["cpus"]
    if payload.get("metadata_enabled"):
        params["metadata"] = str(run_dir / "metadata.csv")
    optional = [
        "silva_classifier", "gtdb_ssu_classifier", "greengenes2_classifier", "ncbi_16s_classifier",
        "primer_forward", "primer_reverse", "amplicon_denoiser", "ion_target_strategy", "ion_target_results",
        "ion_target_reference", "ion_target_reference_metadata", "ion_target_function_database",
        "statistics_group_column", "gmrepo_markers", "gmrepo_group1", "gmrepo_group2",
        "timepoint_order", "timepoint_baseline",
        "diversity_alpha_view", "diversity_beta_view",
        "mock_expected_composition", "ancombc2_reference_level", "ancombc2_contrasts",
    ]
    flags = ["run_picrust2", "run_target_function", "run_ancombc2", "remove_contaminants"]
    numbers = [
        "qiime_sampling_depth", "statistics_permutations", "taxonomy_min_confidence",
        "mock_taxonomy_depth", "mock_min_taxon_detection_rate", "mock_max_bray_curtis",
        "mock_min_observed_relative_abundance",
        "ancombc2_min_group_size", "ancombc2_prevalence_cutoff", "ancombc2_alpha",
    ]
    for key in optional + flags + numbers:
        if key in payload and payload[key] not in (None, ""):
            params[key] = payload[key]
    if params["analysis_mode"] in {"generic_16s", COMBINED_PANEL_MODE}:
        primary = str(payload.get("taxonomy_primary", "") or "").strip()
        if primary:
            params["taxonomy_primary"] = primary
        params.update(phylogeny_choice(payload))
        module = classifiers()
        chosen = {}
        for family, classifier_id in selected_databases(payload).items():
            typed = str(payload.get(module.FAMILIES[family]["param"], "")).strip()
            # Only variants actually used (no expert path override) go into the run manifest.
            if typed and native_path(typed).resolve() == module.path_for(classifier_id).resolve():
                chosen[family] = classifier_id
        if chosen:
            # Record release, source and checksum of exactly the variants this run uses.
            manifest_loader = _load_bin_module("gmp_database_manifest")
            base = manifest_loader.load_manifest(ROOT / "config" / "databases.yml")
            params["database_manifest"] = str(classifiers().write_manifest(base, chosen, run_dir / "databases.yml"))
    return params


def _load_bin_module(name: str):
    import importlib.util
    sys.path.insert(0, str(ROOT / "bin"))  # gmp_database_manifest imports gmp_modes
    try:
        spec = importlib.util.spec_from_file_location(name, ROOT / "bin" / f"{name}.py")
        module = importlib.util.module_from_spec(spec)
        assert spec.loader is not None
        spec.loader.exec_module(module)
        return module
    finally:
        sys.path.remove(str(ROOT / "bin"))


def state_path(run_id: str) -> Path:
    return RUNS / run_id / "run.json"


def read_state(run_id: str) -> dict[str, Any]:
    path = state_path(run_id)
    if not path.exists():
        raise FileNotFoundError(run_id)
    return json.loads(path.read_text(encoding="utf-8"))


def write_state(run_id: str, state: dict[str, Any]) -> None:
    path = state_path(run_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(state, indent=2), encoding="utf-8")
    temp.replace(path)


def available_wsl_distros() -> list[str]:
    if os.name != "nt":
        return []
    try:
        raw = subprocess.check_output(["wsl.exe", "-l", "-q"], timeout=8)
        if raw.startswith((b"\xff\xfe", b"\xfe\xff")):
            output = raw.decode("utf-16", errors="replace")
        elif b"\x00" in raw:
            output = raw.decode("utf-16-le", errors="replace")
        else:
            output = raw.decode("utf-8", errors="replace")
        return [line.replace("\x00", "").strip() for line in output.splitlines() if line.replace("\x00", "").strip()]
    except Exception:
        return []


def build_command(run_dir: Path, params_path: Path) -> list[str]:
    trace = run_dir / "execution_trace.tsv"
    report = run_dir / "execution_report.html"
    timeline = run_dir / "execution_timeline.html"
    dag = run_dir / "pipeline_dag.html"
    if os.name == "nt":
        distros = available_wsl_distros()
        preferred = os.environ.get("ANTRADRISHTI_WSL_DISTRO", os.environ.get("ARGUT_WSL_DISTRO", "Ubuntu"))
        distro = preferred if preferred in distros else next((d for d in distros if d != "docker-desktop"), "")
        if not distro:
            raise RuntimeError("Ubuntu WSL is not visible to AntraDrishti Studio. Start Studio from Ubuntu using studio/start-linux.sh.")
        cmd = (
            f"cd {shlex.quote(to_wsl_path(ROOT))} && source ./activate-linux.sh && "
            f"trap '' HUP; exec nextflow -c config/wsl-stable.config run main.nf "
            f"-profile conda -resume -params-file {shlex.quote(to_wsl_path(params_path))} "
            f"-with-trace {shlex.quote(to_wsl_path(trace))} -with-report {shlex.quote(to_wsl_path(report))} "
            f"-with-timeline {shlex.quote(to_wsl_path(timeline))} -with-dag {shlex.quote(to_wsl_path(dag))}"
        )
        return ["wsl.exe", "-d", distro, "--", "bash", "-lc", cmd]
    cmd = (
        f"cd {shlex.quote(str(ROOT))} && source ./activate-linux.sh && "
        f"trap '' HUP; exec nextflow -c config/wsl-stable.config run main.nf "
        f"-profile conda -resume -params-file {shlex.quote(str(params_path))} "
        f"-with-trace {shlex.quote(str(trace))} -with-report {shlex.quote(str(report))} "
        f"-with-timeline {shlex.quote(str(timeline))} -with-dag {shlex.quote(str(dag))}"
    )
    return ["bash", "-lc", cmd]


def regenerate_report(results_dir: Path) -> str | None:
    """Rebuild the Studio report after all Nextflow publishing has finished."""
    results_dir.mkdir(parents=True, exist_ok=True)
    command = [
        sys.executable, str(ROOT / "bin" / "gmp_report.py"),
        "--results", str(results_dir),
        "--output", str(results_dir / "gut_microbiome_report.json"),
        "--html", str(results_dir / "gut_microbiome_report.html"),
        "--portable-html", str(results_dir / "gut_microbiome_report_portable.html"),
    ]
    try:
        completed = subprocess.run(
            command, cwd=str(ROOT), capture_output=True, text=True, timeout=120,
        )
    except (OSError, subprocess.SubprocessError) as exc:
        return str(exc)
    if completed.returncode:
        return (completed.stderr or completed.stdout or "report regeneration failed")[-2000:]
    return None


def monitor_run(run_id: str, process: subprocess.Popen[str], log_handle: Any) -> None:
    exit_code = process.wait()
    log_handle.close()
    try:
        state = read_state(run_id)
        run_dir = RUNS / run_id
        results_dir = run_dir / "results"

        # A WSL host or detached runner can disappear immediately after
        # Nextflow has published the final report, returning 137/143 to the
        # Studio parent even though the workflow completed successfully.  The
        # trace's FINAL_PROVENANCE_REPORT task is the authoritative completion
        # boundary.  Give Nextflow a brief chance to flush the trace before
        # classifying a non-zero runner exit.
        completed = exit_code == 0
        if not completed:
            for _ in range(10):
                if _trace_has_successful_final_report(run_dir):
                    completed = True
                    break
                time.sleep(0.2)

        report_error = regenerate_report(results_dir) if completed else None
        state.update({
            "status": "completed" if completed else "failed",
            "exit_code": 0 if completed else exit_code,
            "finished_at": utc_now(),
        })
        if completed and exit_code != 0:
            state["runner_exit_code"] = exit_code
            state.pop("interruption_reason", None)
            warnings = state.setdefault("warnings", [])
            warning = (
                f"The workflow final report completed before the detached runner returned exit code "
                f"{exit_code}; Studio verified the trace and preserved the run as completed."
            )
            if warning not in warnings:
                warnings.append(warning)
        if report_error:
            state["report_refresh_error"] = report_error
            state.setdefault("warnings", []).append(
                "The analysis completed, but the final Studio report could not be refreshed."
            )
        report = results_dir / "gut_microbiome_report.html"
        if report.exists():
            state["report_url"] = f"/runs/{run_id}/report/gut_microbiome_report.html"
        portable = results_dir / "gut_microbiome_report_portable.html"
        if portable.exists():
            state["portable_report_url"] = f"/runs/{run_id}/report/gut_microbiome_report_portable.html"
        write_state(run_id, state)
    finally:
        with PROCESS_LOCK:
            PROCESSES.pop(run_id, None)
    if not completed:
        schedule_automatic_recovery(run_id)


def _pid_is_alive(pid: Any) -> bool:
    """Return whether a saved PID is still the expected Nextflow process.

    A Studio restart loses the in-memory Popen object.  The persisted PID lets
    the API distinguish a genuinely active workflow from a stale RUNNING card.
    Checking only PID existence is unsafe because Linux may reuse that number
    for an unrelated process after an interrupted WSL session.
    """
    try:
        value = int(pid)
        if value <= 0:
            return False
        os.kill(value, 0)
        cmdline = Path(f"/proc/{value}/cmdline")
        if cmdline.is_file():
            command = cmdline.read_bytes().replace(b"\0", b" ").decode("utf-8", errors="replace").lower()
            return "nextflow" in command and "main.nf" in command
        # Studio normally runs in Linux/WSL, where /proc is available. Keep a
        # conservative fallback for direct Windows development tests.
        return os.name == "nt"
    except (TypeError, ValueError, OSError, ProcessLookupError):
        return False


def _trace_has_successful_final_report(run_dir: Path) -> bool:
    trace = parse_trace(run_dir)
    for task in trace.get("tasks", []):
        process_name = str(task.get("process", ""))
        task_name = str(task.get("name", ""))
        status = str(task.get("status", "")).upper()
        if (
            "FINAL_PROVENANCE_REPORT" in f"{process_name} {task_name}"
            and status in {"COMPLETED", "CACHED"}
        ):
            return True
    return False


def reconcile_run_state(run_id: str) -> dict[str, Any]:
    """Repair stale RUNNING state after Studio, its terminal, or WSL stopped.

    Nextflow cache is intentionally preserved.  An interrupted run becomes
    resumable instead of remaining permanently stuck in the UI.
    """
    state = read_state(run_id)
    run_dir = RUNS / run_id

    # Repair runs that an older Studio monitor marked failed after receiving a
    # runner signal even though Nextflow had already completed and traced the
    # final report task.  This also upgrades existing run cards without a
    # costly re-analysis.
    if state.get("status") == "failed" and _trace_has_successful_final_report(run_dir):
        original_exit_code = state.get("exit_code")
        state.update({
            "status": "completed",
            "exit_code": 0,
            "finished_at": state.get("finished_at") or utc_now(),
        })
        if original_exit_code not in {None, 0}:
            state["runner_exit_code"] = original_exit_code
        interruption_reason = state.pop("interruption_reason", None)
        warnings = state.get("warnings")
        if isinstance(warnings, list) and interruption_reason:
            state["warnings"] = [warning for warning in warnings if warning != interruption_reason]
        repair_warning = (
            "Studio verified the completed final-report task in the execution trace and repaired "
            "the earlier interrupted-run status; no re-analysis was required."
        )
        state.setdefault("warnings", [])
        if repair_warning not in state["warnings"]:
            state["warnings"].append(repair_warning)

        results_dir = run_dir / "results"
        if results_dir.is_dir() and any(results_dir.rglob("*")):
            report_error = regenerate_report(results_dir)
            if report_error:
                state["report_refresh_error"] = report_error
            else:
                state.pop("report_refresh_error", None)
            report = results_dir / "gut_microbiome_report.html"
            portable = results_dir / "gut_microbiome_report_portable.html"
            if report.is_file():
                state["report_url"] = f"/runs/{run_id}/report/gut_microbiome_report.html"
            if portable.is_file():
                state["portable_report_url"] = f"/runs/{run_id}/report/gut_microbiome_report_portable.html"
        write_state(run_id, state)
        return state

    if state.get("status") not in {"running", "starting"}:
        return state
    with PROCESS_LOCK:
        active = PROCESSES.get(run_id)
    if active is not None and active.poll() is None:
        return state
    if _pid_is_alive(state.get("pid")):
        return state

    completed = _trace_has_successful_final_report(run_dir)
    state.update({
        "status": "completed" if completed else "failed",
        "exit_code": 0 if completed else (state.get("exit_code") if state.get("exit_code") is not None else 143),
        "finished_at": state.get("finished_at") or utc_now(),
    })
    if not completed:
        state["interruption_reason"] = (
            "The saved workflow process is no longer running. It was interrupted outside "
            "Nextflow (for example by WSL/terminal shutdown or SIGTERM). Cached tasks are safe; "
            "use Resume failed run."
        )
        warnings = state.setdefault("warnings", [])
        if state["interruption_reason"] not in warnings:
            warnings.append(state["interruption_reason"])

    results_dir = run_dir / "results"
    if any(results_dir.rglob("*")):
        report_error = regenerate_report(results_dir)
        if report_error:
            state["report_refresh_error"] = report_error
        report = results_dir / "gut_microbiome_report.html"
        portable = results_dir / "gut_microbiome_report_portable.html"
        if report.is_file():
            state["report_url"] = f"/runs/{run_id}/report/gut_microbiome_report.html"
        if portable.is_file():
            state["portable_report_url"] = f"/runs/{run_id}/report/gut_microbiome_report_portable.html"
    write_state(run_id, state)
    return state


def launch_run(payload: dict[str, Any]) -> dict[str, Any]:
    validation = validate_payload(payload, check_files=True)
    if not validation["valid"]:
        raise ValueError("\n".join(validation["issues"]))
    preflight = None
    preflight_id = str(payload.get("preflight_id") or "").strip()
    if preflight_id:
        preflight = preflight_state(preflight_id)
        if preflight.get("status") == "FAIL" and not payload.get("preflight_acknowledged"):
            raise ValueError(
                "The pre-run data check failed for some libraries. Review the check results, fix the data or "
                "barcode assignment, or confirm that you want to run anyway."
            )
    base_id = safe_slug(str(payload.get("project_name", "analysis")))
    run_id = f"{datetime.now():%Y%m%d-%H%M%S}-{base_id}"
    run_dir = RUNS / run_id
    run_dir.mkdir(parents=True)
    if preflight:
        # Keep the check with the run so the report's provenance shows what was known at launch.
        (run_dir / "preflight_check.json").write_text(json.dumps(preflight, indent=2), encoding="utf-8")
    write_csv(run_dir / "samplesheet.csv", SAMPLESHEET_FIELDS, validation["libraries"])
    write_csv(run_dir / "metadata.csv", METADATA_FIELDS, validation["metadata"])
    effective_payload = dict(payload)
    effective_payload["analysis_mode"] = canonical_analysis_mode(payload.get("analysis_mode"))
    effective_payload.update(validation.get("option_overrides", {}))
    params = create_params(effective_payload, run_dir)
    params_path = run_dir / "params.json"
    params_path.write_text(json.dumps(params, indent=2), encoding="utf-8")
    if os.name == "nt":
        convert_run_files_for_wsl(run_dir)  # Nextflow runs inside Ubuntu and cannot open C:\ paths
    command = build_command(run_dir, params_path)
    state = {
        "id": run_id, "name": payload.get("project_name", run_id),
        "analysis_mode": effective_payload["analysis_mode"], "status": "starting",
        "created_at": utc_now(), "samples": len(validation["samples"]),
        "libraries": len(validation["libraries"]), "warnings": validation["warnings"],
        "option_overrides": validation.get("option_overrides", {}),
        "command": command, "report_url": None, "portable_report_url": None,
        "preflight": ({
            "id": preflight_id, "status": preflight.get("status"), "counts": preflight.get("counts"),
            "acknowledged": bool(payload.get("preflight_acknowledged")),
        } if preflight else None),
    }
    write_state(run_id, state)
    log_handle = (run_dir / "nextflow.log").open("w", encoding="utf-8", buffering=1)
    creationflags = subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0
    process = subprocess.Popen(
        command, stdout=log_handle, stderr=subprocess.STDOUT, text=True,
        stdin=subprocess.DEVNULL, cwd=str(ROOT), close_fds=True,
        creationflags=creationflags, start_new_session=(os.name != "nt"),
    )
    state.update({"status": "running", "pid": process.pid, "started_at": utc_now()})
    write_state(run_id, state)
    with PROCESS_LOCK:
        PROCESSES[run_id] = process
    threading.Thread(target=monitor_run, args=(run_id, process, log_handle), daemon=True).start()
    return state


def resume_run(run_id: str) -> dict[str, Any]:
    """Resume a failed Studio run in its original directory using Nextflow cache."""
    state = reconcile_run_state(run_id)
    if state.get("status") not in {"failed", "cancelled"}:
        raise ValueError("Only a failed or cancelled analysis can be resumed.")
    with PROCESS_LOCK:
        active = PROCESSES.get(run_id)
    if active and active.poll() is None:
        raise ValueError("This analysis is already running.")

    run_dir = RUNS / run_id
    params_path = run_dir / "params.json"
    if not params_path.is_file():
        raise ValueError("The saved run parameters are missing; this analysis cannot be resumed.")
    saved_params = json.loads(params_path.read_text(encoding="utf-8"))
    if canonical_analysis_mode(saved_params.get("analysis_mode")) == COMBINED_PANEL_MODE:
        target_strategy = str(saved_params.get("ion_target_strategy", "vendor")).strip() or "vendor"
        target_results = str(saved_params.get("ion_target_results", "")).strip()
        target_reference = str(saved_params.get("ion_target_reference", "")).strip()
        target_metadata = str(saved_params.get("ion_target_reference_metadata", "")).strip()
        if target_strategy != "16s_panel_screen" and not target_results and not (target_reference and target_metadata):
            raise ValueError(
                "This combined-panel run cannot be resumed unchanged: its saved configuration has no Target "
                "Species mapping source. Start a corrected analysis with a compatible result "
                "table or the kit-compatible reference FASTA plus metadata TSV."
            )

    # Nextflow cache and work products remain untouched. Only stale monitoring
    # artifacts are removed so the resumed execution can write fresh versions.
    for name in ("execution_trace.tsv", "execution_report.html", "execution_timeline.html", "execution_dag.html"):
        (run_dir / name).unlink(missing_ok=True)

    # Runs started from Studio on Windows before this fix saved C:\ paths that Nextflow in
    # Ubuntu cannot open; convert them (originals kept as *.windows-paths.bak).
    converted = convert_run_files_for_wsl(run_dir, backup=True) if os.name == "nt" else []
    command = build_command(run_dir, params_path)
    log_handle = (run_dir / "nextflow.log").open("a", encoding="utf-8", buffering=1)
    log_handle.write(f"\n\n--- AntraDrishti Studio resume {utc_now()} ---\n")
    if converted:
        log_handle.write(f"Converted Windows paths to WSL paths in {', '.join(converted)} "
                         f"(originals kept as *.windows-paths.bak).\n")
    creationflags = subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0
    try:
        process = subprocess.Popen(
            command, stdout=log_handle, stderr=subprocess.STDOUT, text=True,
            stdin=subprocess.DEVNULL, cwd=str(ROOT), close_fds=True,
            creationflags=creationflags, start_new_session=(os.name != "nt"),
        )
    except Exception:
        log_handle.close()
        raise

    state.update({
        "status": "running", "pid": process.pid, "started_at": utc_now(),
        "exit_code": None, "finished_at": None, "command": command,
        "resume_count": int(state.get("resume_count", 0)) + 1,
    })
    state.pop("report_refresh_error", None)
    write_state(run_id, state)
    with PROCESS_LOCK:
        PROCESSES[run_id] = process
    threading.Thread(target=monitor_run, args=(run_id, process, log_handle), daemon=True).start()
    return state


def recovery_state(run_id: str, *, refresh: bool = False, use_ai: bool = True) -> dict[str, Any]:
    """Return a cached, privacy-redacted diagnosis for a failed Studio run."""
    state = read_state(run_id)
    run_dir = RUNS / run_id
    log_path = run_dir / "nextflow.log"
    log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
    attempts = int(state.get("recovery_attempts", 0))
    stat = log_path.stat() if log_path.exists() else None
    signature = f"{stat.st_size if stat else 0}:{stat.st_mtime_ns if stat else 0}:{attempts}"
    cache_path = run_dir / "recovery_diagnosis.json"
    if not refresh and cache_path.exists():
        try:
            cached = json.loads(cache_path.read_text(encoding="utf-8"))
            if cached.get("signature") == signature:
                return cached
        except (OSError, ValueError):
            pass

    result = diagnose_failure(log_text, attempts, use_ai=use_ai)
    result.update({
        "run_id": run_id,
        "run_status": state.get("status"),
        "signature": signature,
        "automatic_execution": "Only whitelisted transient retries can run without approval.",
    })
    cache_path.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


def execute_recovery_action(run_id: str, action_id: str, approved: bool = False) -> dict[str, Any]:
    """Execute one policy-whitelisted recovery action and preserve an audit record."""
    state = read_state(run_id)
    if state.get("status") not in {"failed", "cancelled"}:
        raise ValueError("Recovery is available only for a failed or cancelled analysis.")
    attempts = int(state.get("recovery_attempts", 0))
    if attempts >= MAX_RECOVERY_ATTEMPTS:
        raise ValueError("The supervised recovery limit has been reached; manual review is required.")

    diagnosis = recovery_state(run_id, refresh=True, use_ai=False)
    action = next((item for item in diagnosis.get("actions", []) if item.get("id") == action_id), None)
    if not action:
        raise ValueError("That recovery action is not permitted for this failure.")
    permission = action.get("permission")
    if permission == "manual":
        raise ValueError("This failure is intentionally blocked from automatic modification; review the diagnostic details.")
    if permission == "approval_required" and not approved:
        raise ValueError("Explicit approval is required before changing the saved run settings.")

    run_dir = RUNS / run_id
    event: dict[str, Any] = {
        "event": "recovery_action",
        "classification": diagnosis.get("classification"),
        "action_id": action_id,
        "permission": permission,
        "user_approved": bool(approved),
        "attempt": attempts + 1,
        "changes_scientific_result": bool(action.get("changes_scientific_result")),
    }
    if action_id == "fit_memory_and_resume":
        params_path = run_dir / "params.json"
        if not params_path.is_file():
            raise ValueError("The saved run parameters are missing.")
        params = json.loads(params_path.read_text(encoding="utf-8"))
        patch = recovery_memory_patch(params)
        backup = run_dir / f"params.before-recovery-{attempts + 1}.json"
        shutil.copy2(params_path, backup)
        before = {key: params.get(key) for key in patch}
        params.update(patch)
        params_path.write_text(json.dumps(params, indent=2), encoding="utf-8")
        event.update({"parameter_before": before, "parameter_after": patch, "backup": backup.name})
    elif action_id != "resume_cached":
        raise ValueError("The proposed action is explanatory only and cannot be executed by the recovery agent.")

    state["recovery_attempts"] = attempts + 1
    state["last_recovery_action"] = action_id
    state["last_recovery_at"] = utc_now()
    state.pop("auto_recovery_scheduled", None)
    write_state(run_id, state)
    append_recovery_audit(run_dir, event)
    (run_dir / "recovery_diagnosis.json").unlink(missing_ok=True)
    return resume_run(run_id)


def schedule_automatic_recovery(run_id: str) -> None:
    """Schedule only deterministic, non-scientific transient retries."""
    try:
        state = read_state(run_id)
        log_path = RUNS / run_id / "nextflow.log"
        log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
        diagnosis = diagnose_failure(log_text, int(state.get("recovery_attempts", 0)), use_ai=False)
        action = next((item for item in diagnosis.get("actions", []) if item.get("permission") == "automatic"), None)
        if not action or action.get("changes_scientific_result"):
            return
        if int(state.get("recovery_attempts", 0)) >= MAX_RECOVERY_ATTEMPTS:
            return
        state["auto_recovery_scheduled"] = True
        write_state(run_id, state)

        def retry() -> None:
            try:
                execute_recovery_action(run_id, str(action["id"]), approved=False)
            except Exception as exc:
                append_recovery_audit(RUNS / run_id, {
                    "event": "automatic_recovery_failed",
                    "action_id": action.get("id"),
                    "error": str(exc),
                })

        timer = threading.Timer(3.0, retry)
        timer.daemon = True
        timer.start()
    except Exception as exc:
        append_recovery_audit(RUNS / run_id, {"event": "diagnosis_failed", "error": str(exc)})


def parse_trace(run_dir: Path) -> dict[str, Any]:
    path = run_dir / "execution_trace.tsv"
    if not path.exists():
        return {"completed": 0, "failed": 0, "cached": 0, "tasks": []}
    try:
        with path.open(encoding="utf-8", errors="replace") as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        tasks = []
        counts = {"completed": 0, "failed": 0, "cached": 0}
        for row in rows[-100:]:
            status = str(row.get("status", "")).upper()
            if status == "COMPLETED": counts["completed"] += 1
            elif status == "CACHED": counts["cached"] += 1
            elif status: counts["failed"] += 1
            # Nextflow's default trace schema uses only ``name``; custom trace
            # profiles may also provide ``process``.  Preserve a useful
            # process label and make completion detection work with both.
            process_label = str(row.get("process", "") or row.get("name", ""))
            task_label = str(row.get("name", ""))
            for source, replacement in (
                ("ION_AMPLISEQ", "COMBINED_PANEL"),
                ("ION_16S", "PANEL_16S"),
                ("ION_TARGET", "TARGET_PANEL"),
                ("Ion " + "AmpliSeq", "Combined panel"),
                ("Ion " + "Target Species", "Target Species"),
            ):
                process_label = process_label.replace(source, replacement)
                task_label = task_label.replace(source, replacement)
            tasks.append({
                "process": process_label, "name": task_label,
                "status": status, "duration": row.get("duration", ""),
                "realtime": row.get("realtime", ""), "memory": row.get("peak_rss", ""),
            })
        return {**counts, "tasks": tasks}
    except Exception:
        return {"completed": 0, "failed": 0, "cached": 0, "tasks": []}


_ANSI_OSC_RE = re.compile(r"\x1b\][^\x07]*(?:\x07|\x1b\\)")
_ANSI_CSI_RE = re.compile(r"\x1b\[[0-?]*[ -/]*[@-~]")


def _tail_text(path: Path, max_bytes: int = 1_500_000) -> str:
    """Read enough of a live Nextflow log to contain its latest task snapshot."""
    if not path.exists():
        return ""
    try:
        with path.open("rb") as handle:
            handle.seek(0, os.SEEK_END)
            size = handle.tell()
            handle.seek(max(0, size - max_bytes))
            return handle.read().decode("utf-8", errors="replace")
    except OSError:
        return ""


def parse_nextflow_progress(
    run_dir: Path,
    status: str,
    trace: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """Return task-unit progress from Nextflow's most recent console snapshot.

    A process may contain many sample tasks (for example ``8 of 10``), so the
    numerator and denominator are summed instead of treating every process as
    one item. Processes waiting for an upstream channel are retained as one
    planned unit, and Nextflow's hidden waiting-process count is included.
    """
    normalized_status = str(status or "").lower()
    log_text = _tail_text(run_dir / "nextflow.log")
    log_text = _ANSI_CSI_RE.sub("", _ANSI_OSC_RE.sub("", log_text))
    markers = [match.start() for match in re.finditer(r"(?m)^executor\s*>", log_text)]
    snapshot = log_text[markers[-1]:] if markers else ""

    completed_units = 0
    total_units = 0
    visible_processes = 0
    waiting_processes = 0
    for raw_line in snapshot.splitlines():
        line = raw_line.strip()
        if re.match(r"^\[[^\]]+\]\s+", line):
            visible_processes += 1
            count_match = re.search(r"\|\s*(\d+)\s+of\s+(\d+)", line)
            if count_match:
                completed = int(count_match.group(1))
                planned = max(int(count_match.group(2)), completed)
                completed_units += completed
                total_units += planned
            else:
                # A dash is Nextflow's representation of a declared process
                # that has not received a task yet.
                total_units += 1
            continue
        waiting_match = re.search(r"Plus\s+(\d+)\s+more\s+process(?:es)?\s+waiting", line, re.I)
        if waiting_match:
            waiting_processes = int(waiting_match.group(1))

    total_units += waiting_processes
    source = "nextflow_console"
    estimated = False
    if total_units == 0:
        trace = trace or parse_trace(run_dir)
        completed_units = int(trace.get("completed", 0)) + int(trace.get("cached", 0))
        observed = len(trace.get("tasks", []))
        if normalized_status in {"running", "starting"}:
            # A trace contains only terminal tasks. Preserve one unfinished
            # unit so an active workflow is never reported as 100% complete.
            total_units = max(observed, completed_units + 1)
        else:
            total_units = max(observed, completed_units)
        source = "execution_trace"
        estimated = normalized_status in {"running", "starting"}

    if normalized_status == "completed":
        percent = 100.0
        completed_units = max(completed_units, total_units)
    elif total_units:
        percent = round(min(99.9, 100.0 * completed_units / total_units), 1)
    else:
        percent = 0.0

    return {
        "percent": percent,
        "completed_units": completed_units,
        "total_units": total_units,
        "visible_processes": visible_processes,
        "waiting_processes": waiting_processes,
        "source": source,
        "estimated": estimated,
    }


def enriched_state(run_id: str) -> dict[str, Any]:
    state = reconcile_run_state(run_id)
    run_dir = RUNS / run_id
    state["trace"] = parse_trace(run_dir)
    state["progress"] = parse_nextflow_progress(run_dir, str(state.get("status", "")), state["trace"])
    log_path = run_dir / "nextflow.log"
    if log_path.exists():
        state["log_tail"] = "\n".join(log_path.read_text(encoding="utf-8", errors="replace").splitlines()[-80:])
    if state.get("status") in {"failed", "cancelled"}:
        state["recovery"] = recovery_state(run_id)
    return state


def list_runs() -> list[dict[str, Any]]:
    found: list[dict[str, Any]] = []
    if RUNS.exists():
        for path in RUNS.glob("*/run.json"):
            try:
                item = reconcile_run_state(path.parent.name)
                item["progress"] = parse_nextflow_progress(
                    path.parent, str(item.get("status", "")), parse_trace(path.parent)
                )
                found.append(item)
            except Exception:
                pass
    results_root = ROOT / "results"
    if results_root.exists():
        for report in results_root.glob("*/gut_microbiome_report.html"):
            name = report.parent.name
            found.append({
                "id": f"existing-{safe_slug(name)}", "name": name, "analysis_mode": "existing result",
                "status": "completed", "samples": None, "libraries": None,
                "created_at": datetime.fromtimestamp(report.stat().st_mtime, timezone.utc).isoformat(timespec="seconds"),
                "report_url": f"/reports/{urllib.parse.quote(name)}/gut_microbiome_report.html",
                "portable_report_url": (
                    f"/reports/{urllib.parse.quote(name)}/gut_microbiome_report_portable.html"
                    if (report.parent / "gut_microbiome_report_portable.html").is_file() else None
                ),
            })
    found.sort(key=lambda item: item.get("created_at", ""), reverse=True)
    return found


def directory_size(path: Path) -> int:
    total = 0
    for item in path.rglob("*"):
        try:
            if item.is_file() and not item.is_symlink():
                total += item.stat().st_size
        except OSError:
            pass
    return total


def trash_state() -> dict[str, Any]:
    items: list[dict[str, Any]] = []
    if TRASH.exists():
        for manifest_path in TRASH.glob("*/trash.json"):
            try:
                items.append(json.loads(manifest_path.read_text(encoding="utf-8")))
            except (OSError, ValueError):
                pass
    items.sort(key=lambda item: item.get("deleted_at", ""), reverse=True)
    return {"items": items, "count": len(items), "bytes": sum(int(item.get("bytes", 0)) for item in items)}


def _existing_result(run_id: str) -> Path | None:
    results_root = ROOT / "results"
    if not results_root.exists():
        return None
    matches = [
        report.parent for report in results_root.glob("*/gut_microbiome_report.html")
        if f"existing-{safe_slug(report.parent.name)}" == run_id
    ]
    return matches[0] if len(matches) == 1 else None


def trash_run(run_id: str) -> dict[str, Any]:
    """Move a completed/failed run to reversible Studio trash."""
    with PROCESS_LOCK:
        active = PROCESSES.get(run_id)
    if active and active.poll() is None:
        raise ValueError("Cancel the running analysis before removing it.")

    if run_id.startswith("existing-"):
        source = _existing_result(run_id)
        if source is None:
            raise FileNotFoundError(run_id)
        kind = "existing_result"
        relative = source.name
        name = source.name
    else:
        source = safe_child(RUNS, run_id)
        if source is None or source.parent != RUNS.resolve() or not source.is_dir():
            raise FileNotFoundError(run_id)
        state = read_state(run_id)
        if state.get("status") in {"running", "starting"}:
            raise ValueError("Cancel the running analysis before removing it.")
        kind = "studio_run"
        relative = run_id
        name = str(state.get("name") or run_id)

    token = f"{datetime.now():%Y%m%d-%H%M%S-%f}-{safe_slug(run_id)}"
    entry = TRASH / token
    entry.mkdir(parents=True, exist_ok=False)
    manifest = {
        "token": token, "run_id": run_id, "name": name, "kind": kind,
        "relative": relative, "deleted_at": utc_now(), "bytes": directory_size(source),
    }
    try:
        shutil.move(str(source), str(entry / "payload"))
        (entry / "trash.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    except Exception:
        if (entry / "payload").exists() and not source.exists():
            shutil.move(str(entry / "payload"), str(source))
        shutil.rmtree(entry, ignore_errors=True)
        raise
    return manifest


def restore_trashed(token: str) -> dict[str, Any]:
    entry = safe_child(TRASH, token)
    if entry is None or entry.parent != TRASH.resolve() or not entry.is_dir():
        raise FileNotFoundError(token)
    manifest = json.loads((entry / "trash.json").read_text(encoding="utf-8"))
    if manifest.get("token") != token:
        raise ValueError("Trash record is invalid.")
    if manifest.get("kind") == "studio_run":
        destination = safe_child(RUNS, str(manifest.get("relative", "")))
        allowed_parent = RUNS.resolve()
    elif manifest.get("kind") == "existing_result":
        destination = safe_child(ROOT / "results", str(manifest.get("relative", "")))
        allowed_parent = (ROOT / "results").resolve()
    else:
        raise ValueError("Trash record has an unsupported run type.")
    if destination is None or destination.parent != allowed_parent:
        raise ValueError("Trash restore destination is unsafe.")
    if destination.exists():
        raise ValueError("A run with this identifier already exists.")
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.move(str(entry / "payload"), str(destination))
    (entry / "trash.json").unlink()
    entry.rmdir()
    return manifest


def empty_trash() -> dict[str, Any]:
    summary = trash_state()
    if TRASH.exists():
        for entry in list(TRASH.iterdir()):
            candidate = safe_child(TRASH, entry.name)
            if candidate is not None and candidate.parent == TRASH.resolve() and candidate.is_dir():
                shutil.rmtree(candidate)
    return {"deleted": summary["count"], "bytes_reclaimed": summary["bytes"]}


def download_state_path(download_id: str) -> Path:
    return DOWNLOADS / download_id / "download.json"


def write_download_state(download_id: str, state: dict[str, Any]) -> None:
    path = download_state_path(download_id)
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".tmp")
    temp.write_text(json.dumps(state, indent=2), encoding="utf-8")
    temp.replace(path)


def read_download_state(download_id: str) -> dict[str, Any]:
    path = download_state_path(download_id)
    if not path.exists():
        raise FileNotFoundError(download_id)
    state = json.loads(path.read_text(encoding="utf-8"))
    log_path = path.parent / "download.log"
    log_text = log_path.read_text(encoding="utf-8", errors="replace") if log_path.exists() else ""
    state["log_tail"] = "\n".join(log_text.splitlines()[-60:])
    state["completed_files"] = len(re.findall(r"^\[complete\]|^\[verified\]", log_text, flags=re.MULTILINE))
    match = re.search(r"ENA resolved (\d+) FASTQ file", log_text)
    state["total_files"] = int(match.group(1)) if match else 0
    paths_file = Path(state["output_dir"]) / "paths-for-studio.txt"
    if state.get("status") == "completed" and paths_file.exists():
        state["paths"] = [line.strip() for line in paths_file.read_text(encoding="utf-8").splitlines() if line.strip()]
    return state


def monitor_download(download_id: str, process: subprocess.Popen[str], log_handle: Any) -> None:
    exit_code = process.wait()
    log_handle.close()
    try:
        state = json.loads(download_state_path(download_id).read_text(encoding="utf-8"))
        state.update({
            "status": "completed" if exit_code == 0 else "failed",
            "exit_code": exit_code, "finished_at": utc_now(),
        })
        write_download_state(download_id, state)
    finally:
        with PROCESS_LOCK:
            DOWNLOAD_PROCESSES.pop(download_id, None)


PREFLIGHT = STATE / "preflight"
PREFLIGHT_PROCESSES: dict[str, subprocess.Popen[str]] = {}


def qiime_environment() -> Path | None:
    """Return the bin directory of a Conda environment that has q2-feature-classifier."""
    override = os.environ.get("ANTRADRISHTI_QIIME_BIN", "").strip()
    candidates = [Path(override)] if override else []
    cache = Path.home() / ".cache" / "gut-microbiome-pipeline" / "conda"
    candidates += sorted(cache.glob("*/bin")) + sorted((ROOT / "work" / "conda").glob("*/bin"))
    for bin_dir in candidates:
        if (bin_dir / "python").exists() and list(bin_dir.parent.glob("lib/python3.*/site-packages/q2_feature_classifier")):
            return bin_dir
    return None


def preflight_entries(payload: dict[str, Any]) -> list[dict[str, str]]:
    """One entry per library that will actually run, with the pool role the pipeline will use.

    Validation drops incomplete combined-panel pairs, so its library list (not the
    raw samplesheet) is used: the check covers exactly what the analysis will see.
    """
    entries = []
    for row in validate_payload(payload, check_files=False)["libraries"]:
        path = row.get("r1") or row.get("bam") or ""
        if not path:
            continue
        marker = row.get("marker_type", "")
        role = "16s" if marker == "16s" else "target" if marker == "target_species" else "unknown"
        entries.append({"library_id": row["library_id"], "sample_id": row["sample_id"], "role": role, "path": path})
    return entries


def preflight_state(check_id: str) -> dict[str, Any]:
    if not re.fullmatch(r"[A-Za-z0-9._-]+", check_id):
        raise FileNotFoundError(check_id)
    path = PREFLIGHT / check_id / "preflight.json"
    if not path.exists():
        raise FileNotFoundError(check_id)
    state = json.loads(path.read_text(encoding="utf-8"))
    with PROCESS_LOCK:
        process = PREFLIGHT_PROCESSES.get(check_id)
    if state.get("state") != "complete" and (process is None or process.poll() is not None):
        log = path.parent / "preflight.log"
        tail = log.read_text(encoding="utf-8", errors="replace").splitlines()[-5:] if log.exists() else []
        state.update(state="failed", error="The check stopped before finishing. " + " ".join(tail)[-400:])
    state["id"] = check_id
    return state


def launch_preflight(payload: dict[str, Any]) -> dict[str, Any]:
    """Start the pre-run identity, pairing and depth check in the background."""
    payload, _ = apply_automatic_defaults(payload)
    entries = preflight_entries(payload)
    if not entries:
        raise ValueError("Add FASTQ or FASTA files before running the data check (BAM files are not sampled).")
    check_id = f"{datetime.now():%Y%m%d-%H%M%S}-{safe_slug(str(payload.get('project_name') or 'check'))}"
    job_dir = PREFLIGHT / check_id
    job_dir.mkdir(parents=True, exist_ok=True)
    (job_dir / "libraries.json").write_text(json.dumps(entries, indent=2), encoding="utf-8")
    output = job_dir / "preflight.json"
    output.write_text(json.dumps({"state": "starting", "done": 0, "total": len(entries)}), encoding="utf-8")
    bin_dir = qiime_environment()
    classifier = str(payload.get("silva_classifier") or "").strip()
    python = str(bin_dir / "python") if bin_dir else sys.executable
    command = [python, str(ROOT / "bin" / "gmp_preflight.py"), "--libraries", str(job_dir / "libraries.json"),
               "--output", str(output), "--jobs", "2"]
    if bin_dir and classifier:
        command += ["--classifier", str(native_path(classifier))]
    environment = dict(os.environ)
    if bin_dir:
        # QIIME 2 plugins (for example R-based ones) expect the environment's tools on PATH.
        environment["PATH"] = f"{bin_dir}{os.pathsep}{environment.get('PATH', '')}"
    log_handle = (job_dir / "preflight.log").open("w", encoding="utf-8")
    process = subprocess.Popen(command, cwd=str(job_dir), stdout=log_handle, stderr=subprocess.STDOUT,
                               text=True, env=environment)
    log_handle.close()
    with PROCESS_LOCK:
        PREFLIGHT_PROCESSES[check_id] = process
    return {"id": check_id, "libraries": len(entries), "identity_check": bool(bin_dir and classifier)}


def launch_accession_download(payload: dict[str, Any]) -> dict[str, Any]:
    raw_accessions = payload.get("accessions") or []
    if isinstance(raw_accessions, str):
        raw_accessions = raw_accessions.splitlines()
    accessions = [str(value).strip().upper() for value in raw_accessions if str(value).strip()]
    invalid = [value for value in accessions if not re.fullmatch(r"(?:SRR|ERR|DRR)\d+", value)]
    if not accessions:
        raise ValueError("Enter at least one SRR, ERR or DRR run accession.")
    if invalid:
        raise ValueError("Invalid run accessions: " + ", ".join(invalid))
    if len(accessions) != len(set(accessions)):
        raise ValueError("Remove duplicate run accessions.")
    project = safe_slug(str(payload.get("project_name") or "public-import"))
    download_id = f"{datetime.now():%Y%m%d-%H%M%S}-{project}"
    output_dir = ROOT / "project_input" / "public_imports" / project
    output_dir.mkdir(parents=True, exist_ok=True)
    job_dir = DOWNLOADS / download_id
    job_dir.mkdir(parents=True, exist_ok=True)
    accessions_file = job_dir / "accessions.txt"
    accessions_file.write_text("\n".join(accessions) + "\n", encoding="utf-8")
    command = [
        sys.executable, str(ROOT / "bin" / "gmp_ena_download.py"),
        "--accessions-file", str(accessions_file), "--output", str(output_dir),
        "--workers", str(max(1, min(int(payload.get("workers", 3)), 6))),
    ]
    state = {
        "id": download_id, "project_name": project, "status": "starting",
        "created_at": utc_now(), "accessions": accessions, "output_dir": str(output_dir),
    }
    write_download_state(download_id, state)
    log_handle = (job_dir / "download.log").open("w", encoding="utf-8", buffering=1)
    process = subprocess.Popen(
        command, stdout=log_handle, stderr=subprocess.STDOUT, text=True,
        cwd=str(ROOT), start_new_session=(os.name != "nt"),
        creationflags=(subprocess.CREATE_NEW_PROCESS_GROUP if os.name == "nt" else 0),
    )
    state.update({"status": "running", "pid": process.pid, "started_at": utc_now()})
    write_download_state(download_id, state)
    with PROCESS_LOCK:
        DOWNLOAD_PROCESSES[download_id] = process
    threading.Thread(target=monitor_download, args=(download_id, process, log_handle), daemon=True).start()
    return state


def safe_child(base: Path, relative: str) -> Path | None:
    try:
        candidate = (base / urllib.parse.unquote(relative)).resolve()
        candidate.relative_to(base.resolve())
        return candidate
    except Exception:
        return None


MIME = {
    ".html": "text/html; charset=utf-8", ".css": "text/css; charset=utf-8",
    ".js": "application/javascript; charset=utf-8", ".json": "application/json",
    ".csv": "text/csv; charset=utf-8", ".tsv": "text/tab-separated-values; charset=utf-8",
    ".svg": "image/svg+xml", ".png": "image/png", ".pdf": "application/pdf",
    ".zip": "application/zip", ".gz": "application/gzip", ".qzv": "application/zip",
    ".ico": "image/x-icon", ".webmanifest": "application/manifest+json",
}
UPLOAD_SUFFIXES = (".fastq.gz", ".fq.gz", ".fasta.gz", ".fa.gz", ".fastq", ".fq", ".fasta", ".fa", ".bam")
TABLE_UPLOAD_SUFFIXES = (".csv", ".tsv", ".txt", ".xlsx", ".xls")
FOLDER_SCAN_LIMIT = 5000
FOLDER_SCAN_MAX_DEPTH = 4
FOLDER_SCAN_SKIP = {"work", ".nextflow", "studio-data", "node_modules", ".git", "__pycache__"}


def scan_sequence_folder(folder: str, recursive: bool = True) -> dict:
    """List sequence files in a folder so they are used in place, never copied.

    Paths are returned in the notation the user typed (a Windows ``C:\\`` path
    stays a Windows path) because validation already converts them with
    ``native_path``. Pipeline caches and run outputs are skipped.
    """
    text = folder.strip().strip('"').strip("'")
    if not text:
        raise ValueError("Enter a folder path that contains the sequence files.")
    root = native_path(text)
    if not root.is_dir():
        raise ValueError(f"Folder not found or not readable: {text}")
    windows = bool(re.match(r"^[A-Za-z]:[\\/]", text))
    display_root = text.rstrip("\\/")
    files: list[dict] = []
    skipped_partial = 0
    truncated = False
    for current, dirs, names in os.walk(root):
        depth = len(Path(current).relative_to(root).parts)
        dirs[:] = sorted(d for d in dirs if d not in FOLDER_SCAN_SKIP and not d.startswith("."))
        if not recursive or depth >= FOLDER_SCAN_MAX_DEPTH:
            dirs[:] = []
        for name in sorted(names):
            lower = name.lower()
            if lower.endswith(".part"):
                skipped_partial += 1
                continue
            if not lower.endswith(UPLOAD_SUFFIXES):
                continue
            full = Path(current) / name
            try:
                size = full.stat().st_size
            except OSError:
                continue
            if size <= 0:
                continue
            relative = full.relative_to(root).parts
            shown = (display_root + "\\" + "\\".join(relative)) if windows else str(full)
            files.append({"path": shown, "name": name, "bytes": size})
            if len(files) >= FOLDER_SCAN_LIMIT:
                truncated = True
                break
        if truncated:
            break
    return {
        "folder": text, "files": files, "total_bytes": sum(item["bytes"] for item in files),
        "truncated": truncated, "skipped_partial": skipped_partial,
    }


def existing_uploads(project: str, files: list) -> dict:
    """Report files already fully copied into a project (same name and size)."""
    upload_dir = ROOT / "project_input" / "studio_uploads" / safe_slug(project or "studio-import")
    found = {}
    for item in files if isinstance(files, list) else []:
        name = Path(str(item.get("name", "")).replace("\\", "/")).name
        try:
            size = int(item.get("size", -1))
        except (TypeError, ValueError):
            continue
        candidate = upload_dir / name
        if name and candidate.is_file() and candidate.stat().st_size == size:
            found[name] = str(candidate.resolve())
    return {"existing": found}


class StudioHandler(BaseHTTPRequestHandler):
    server_version = "AntraDrishtiStudio/0.7.1"

    def log_message(self, fmt: str, *args: Any) -> None:
        print(f"[{self.log_date_time_string()}] {fmt % args}")

    def send_json(self, value: Any, status: int = 200) -> None:
        data = json.dumps(value, ensure_ascii=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def read_json(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        if length > 2_000_000:
            raise ValueError("Request is too large.")
        return json.loads(self.rfile.read(length) or b"{}")

    def receive_upload(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        query = urllib.parse.parse_qs(parsed.query)
        original = urllib.parse.unquote((query.get("name") or [""])[0])
        project = safe_slug((query.get("project") or ["studio-import"])[0])
        kind = (query.get("kind") or ["sequence"])[0]
        filename = Path(original.replace("\\", "/")).name
        if not filename or filename in {".", ".."}:
            raise ValueError("The selected file has no valid name.")
        allowed_suffixes = TABLE_UPLOAD_SUFFIXES if kind == "table" else UPLOAD_SUFFIXES
        if kind not in {"sequence", "table"}:
            raise ValueError("Unsupported upload type.")
        if not filename.lower().endswith(allowed_suffixes):
            raise ValueError(f"Unsupported {'table' if kind == 'table' else 'sequence'} file: {filename}")
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0:
            raise ValueError(f"Selected file is empty: {filename}")
        upload_dir = ROOT / "project_input" / ("studio_tables" if kind == "table" else "studio_uploads") / project
        upload_dir.mkdir(parents=True, exist_ok=True)
        if shutil.disk_usage(upload_dir).free < length * 1.02:
            raise ValueError("Insufficient free disk space for this file.")
        destination = upload_dir / filename
        part = destination.with_suffix(destination.suffix + ".part")
        remaining = length
        try:
            with part.open("wb") as handle:
                while remaining:
                    block = self.rfile.read(min(8 * 1024 * 1024, remaining))
                    if not block:
                        raise ConnectionError("Upload ended before the complete file was received.")
                    handle.write(block)
                    remaining -= len(block)
        except BaseException:
            # Cancelled or interrupted copy: never leave a partial file behind.
            part.unlink(missing_ok=True)
            raise
        part.replace(destination)
        self.send_json({
            "name": filename, "bytes": length, "path": str(destination.resolve()),
            "message": "File copied into the AntraDrishti project workspace.",
        }, 201)

    def send_file(self, path: Path) -> None:
        if not path.is_file():
            self.send_error(404)
            return
        data = path.read_bytes()
        self.send_response(200)
        self.send_header("Content-Type", MIME.get(path.suffix.lower(), "application/octet-stream"))
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-cache")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        path = parsed.path
        try:
            if path == "/api/health":
                distros = available_wsl_distros()
                self.send_json({
                    "status": "ok", "version": "0.7.1", "root": str(ROOT),
                    "features": ["resume_run", "stale_run_reconciliation", "trash_runs", "mock_community_quality", "ancombc2", "smart_metadata", "supervised_recovery", "optional_ai_diagnostics"],
                    "platform": os.name, "nextflow": bool(shutil.which("nextflow")),
                    "wsl_distros": distros,
                    "recovery": {
                        "enabled": True,
                        "ai_enabled": recovery_ai_enabled(),
                        "max_attempts": MAX_RECOVERY_ATTEMPTS,
                        "arbitrary_commands_allowed": False,
                    },
                })
            elif path == "/api/config":
                classifier = ROOT / "references" / "silva_classifier.qza"
                ion_reference = ROOT / "references" / "ion_target_species" / "Microbiome_health_panel_reference.fasta"
                ion_metadata = ROOT / "references" / "ion_target_species" / "target_reference_metadata.tsv"
                ion_function_database = ROOT / "references" / "ion_target_function" / "target_function_reference.tsv"
                self.send_json({
                    "modes": sorted(PUBLIC_MODES), "root": str(ROOT),
                    "defaults": {
                        "silva_classifier": str(classifier) if classifier.exists() else "",
                        "ion_target_reference": str(ion_reference) if ion_reference.exists() else "",
                        "ion_target_reference_metadata": str(ion_metadata) if ion_metadata.exists() else "",
                        "ion_target_function_database": str(ion_function_database) if ion_function_database.exists() else "",
                        "database_manifest": str(ROOT / "config" / "databases.yml"),
                        **memory_defaults(),
                    },
                    "machine_limits": machine_limits(),
                    "databases": database_catalogue(),
                })
            elif path == "/api/databases":
                self.send_json(database_catalogue())
            elif path == "/api/gmrepo":
                refresh = urllib.parse.parse_qs(parsed.query).get("refresh", [""])[0] == "1"
                self.send_json(gmrepo_state(refresh))
            elif path == "/api/runs":
                self.send_json({"runs": list_runs()})
            elif path == "/api/trash":
                self.send_json(trash_state())
            elif re.fullmatch(r"/api/preflight/[A-Za-z0-9._-]+", path):
                self.send_json(preflight_state(path.rsplit("/", 1)[-1]))
            elif re.fullmatch(r"/api/downloads/[A-Za-z0-9._-]+", path):
                download_id = path.rsplit("/", 1)[-1]
                self.send_json(read_download_state(download_id))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/recovery", path):
                run_id = path.split("/")[-2]
                self.send_json(recovery_state(run_id))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/comparisons", path):
                self.send_json(comparison_state(path.split("/")[-2]))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+", path):
                run_id = path.rsplit("/", 1)[-1]
                self.send_json(enriched_state(run_id))
            elif path.startswith("/reports/"):
                self.send_file(safe_child(ROOT / "results", path[len("/reports/"):]) or Path("__invalid__"))
            elif re.match(r"^/runs/[A-Za-z0-9._-]+/report/", path):
                parts = path.split("/", 4)
                run_id, relative = parts[2], parts[4]
                self.send_file(safe_child(RUNS / run_id / "results", relative) or Path("__invalid__"))
            elif path in {"/", "/index.html"}:
                self.send_file(STATIC / "index.html")
            elif path == "/favicon.ico":
                # Browsers (and Edge/Chrome app windows on the taskbar) ask for this path directly.
                self.send_file(STATIC / "favicon.ico")
            elif path.startswith("/static/"):
                self.send_file(safe_child(STATIC, path[len("/static/"):]) or Path("__invalid__"))
            else:
                self.send_error(404)
        except FileNotFoundError:
            self.send_json({"error": "Run not found"}, 404)
        except Exception as exc:
            self.send_json({"error": str(exc)}, 500)

    def do_POST(self) -> None:
        parsed = urllib.parse.urlparse(self.path)
        try:
            payload = self.read_json()
            if parsed.path == "/api/validate":
                self.send_json(validate_payload(payload, check_files=True))
            elif parsed.path == "/api/metadata/import":
                table = native_path(str(payload.get("path", ""))).resolve()
                if not table.is_file() or not table.name.lower().endswith(TABLE_UPLOAD_SUFFIXES):
                    raise ValueError("Select a readable CSV, TSV, XLSX or XLS metadata file.")
                files = payload.get("sequence_files") or []
                if not isinstance(files, list) or not files:
                    raise ValueError("Detect or select sequence files before importing metadata.")
                self.send_json(import_metadata(
                    table, files, str(payload.get("analysis_mode", "")), str(payload.get("group_column", "") or "")
                ))
            elif parsed.path == "/api/preflight":
                self.send_json(launch_preflight(payload), 201)
            elif parsed.path == "/api/scan-folder":
                self.send_json(scan_sequence_folder(str(payload.get("folder", "")), bool(payload.get("recursive", True))))
            elif parsed.path == "/api/uploads/existing":
                self.send_json(existing_uploads(str(payload.get("project", "")), payload.get("files") or []))
            elif parsed.path == "/api/detect-primers":
                self.send_json(detect_primers(payload))
            elif parsed.path == "/api/downloads":
                self.send_json(launch_accession_download(payload), 201)
            elif parsed.path == "/api/gmrepo/fetch":
                self.send_json(fetch_gmrepo(payload), 201)
            elif parsed.path == "/api/gmrepo/suggest":
                self.send_json(gmrepo_suggest(payload))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/comparisons", parsed.path):
                self.send_json(launch_comparison_update(parsed.path.split("/")[-2], payload), 202)
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/comparisons/metadata", parsed.path):
                self.send_json(import_run_metadata(parsed.path.split("/")[-3], payload))
            elif parsed.path == "/api/databases/install":
                self.send_json(launch_database_install(payload), 201)
            elif parsed.path == "/api/runs":
                self.send_json(launch_run(payload), 201)
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/resume", parsed.path):
                run_id = parsed.path.split("/")[-2]
                self.send_json(resume_run(run_id))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/recovery", parsed.path):
                run_id = parsed.path.split("/")[-2]
                self.send_json(execute_recovery_action(
                    run_id,
                    str(payload.get("action_id", "")),
                    approved=bool(payload.get("approved", False)),
                ))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/trash", parsed.path):
                run_id = parsed.path.split("/")[-2]
                self.send_json(trash_run(run_id))
            elif re.fullmatch(r"/api/trash/[A-Za-z0-9._-]+/restore", parsed.path):
                token = parsed.path.split("/")[-2]
                self.send_json(restore_trashed(token))
            elif re.fullmatch(r"/api/runs/[A-Za-z0-9._-]+/cancel", parsed.path):
                run_id = parsed.path.split("/")[-2]
                with PROCESS_LOCK:
                    process = PROCESSES.get(run_id)
                if not process or process.poll() is not None:
                    self.send_json({"error": "Run is not active"}, 409)
                    return
                if os.name == "nt":
                    process.send_signal(signal.CTRL_BREAK_EVENT)
                else:
                    os.killpg(process.pid, signal.SIGTERM)
                self.send_json({"status": "cancelling"})
            else:
                self.send_error(404)
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except FileNotFoundError:
            self.send_json({"error": "Run or trash item not found"}, 404)
        except Exception as exc:
            traceback.print_exc()
            self.send_json({"error": str(exc)}, 500)

    def do_DELETE(self) -> None:
        try:
            if urllib.parse.urlparse(self.path).path == "/api/trash":
                self.send_json(empty_trash())
            else:
                self.send_error(404)
        except Exception as exc:
            traceback.print_exc()
            self.send_json({"error": str(exc)}, 500)

    def do_PUT(self) -> None:
        try:
            if urllib.parse.urlparse(self.path).path == "/api/uploads":
                self.receive_upload()
            else:
                self.send_error(404)
        except ValueError as exc:
            self.send_json({"error": str(exc)}, 400)
        except Exception as exc:
            traceback.print_exc()
            self.send_json({"error": str(exc)}, 500)


def main() -> int:
    parser = argparse.ArgumentParser(description="AntraDrishti Studio local web application")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8080)
    args = parser.parse_args()
    RUNS.mkdir(parents=True, exist_ok=True)
    server = ThreadingHTTPServer((args.host, args.port), StudioHandler)
    print(f"AntraDrishti Studio ready at http://{args.host}:{args.port}", flush=True)
    print(f"Pipeline root: {ROOT}", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
