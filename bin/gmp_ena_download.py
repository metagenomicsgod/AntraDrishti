#!/usr/bin/env python3
"""Resolve SRA/ENA runs, download FASTQ files, verify MD5, and build AntraDrishti inputs."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import shutil
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any


ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"
FIELDS = [
    "run_accession", "study_accession", "sample_accession", "scientific_name",
    "instrument_platform", "instrument_model", "library_layout", "library_strategy",
    "library_source", "library_selection", "fastq_ftp", "fastq_md5", "fastq_bytes",
]
SAMPLESHEET_FIELDS = [
    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode", "marker_type",
    "read_type", "layout", "platform", "barcode", "run_id", "chip_type", "primer_set",
    "region", "primer_status", "control_type",
]
PRINT_LOCK = threading.Lock()


def log(message: str) -> None:
    with PRINT_LOCK:
        print(message, flush=True)


def retry_urlopen(request: urllib.request.Request, attempts: int = 4, timeout: int = 60):
    last_error: Exception | None = None
    for attempt in range(1, attempts + 1):
        try:
            return urllib.request.urlopen(request, timeout=timeout)
        except (urllib.error.URLError, TimeoutError, ConnectionError) as exc:
            last_error = exc
            if attempt == attempts:
                break
            delay = 2 ** (attempt - 1)
            log(f"Network retry {attempt}/{attempts} in {delay}s: {exc}")
            time.sleep(delay)
    raise RuntimeError(f"Network request failed after {attempts} attempts: {last_error}")


def query_run(accession: str) -> dict[str, Any]:
    query = urllib.parse.urlencode({
        "accession": accession, "result": "read_run", "fields": ",".join(FIELDS),
        "format": "json", "download": "false",
    })
    request = urllib.request.Request(
        f"{ENA_API}?{query}", headers={"User-Agent": "AntraDrishti/0.1 public-data-import"}
    )
    with retry_urlopen(request) as response:
        rows = json.load(response)
    if not rows:
        raise ValueError(f"ENA returned no read-run record for {accession}")
    record = rows[0]
    if record.get("run_accession") != accession:
        raise ValueError(f"ENA resolved {accession} to an unexpected run")
    urls = [value.strip() for value in str(record.get("fastq_ftp", "")).split(";") if value.strip()]
    md5s = [value.strip().lower() for value in str(record.get("fastq_md5", "")).split(";") if value.strip()]
    sizes = [int(value) for value in str(record.get("fastq_bytes", "")).split(";") if value.strip()]
    if not urls:
        raise ValueError(f"No submitted FASTQ files are available from ENA for {accession}")
    if not (len(urls) == len(md5s) == len(sizes)):
        raise ValueError(f"Incomplete FASTQ checksum/size metadata for {accession}")
    record["files"] = [
        {
            "url": url if "://" in url else f"https://{url}",
            "name": Path(urllib.parse.urlparse(url if "://" in url else f"https://{url}").path).name,
            "md5": md5, "bytes": size, "run_accession": accession,
        }
        for url, md5, size in zip(urls, md5s, sizes)
    ]
    return record


def md5sum(path: Path, block_size: int = 8 * 1024 * 1024) -> str:
    digest = hashlib.md5()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(block_size), b""):
            digest.update(block)
    return digest.hexdigest()


def download_file(item: dict[str, Any], reads_dir: Path) -> dict[str, Any]:
    destination = reads_dir / item["name"]
    part = destination.with_suffix(destination.suffix + ".part")
    expected_size = int(item["bytes"])
    expected_md5 = item["md5"]
    if destination.exists() and destination.stat().st_size == expected_size:
        observed = md5sum(destination)
        if observed == expected_md5:
            log(f"[verified] {destination.name}")
            return {**item, "path": str(destination.resolve()), "status": "verified"}
        destination.rename(part)

    for attempt in range(1, 5):
        existing = part.stat().st_size if part.exists() else 0
        headers = {"User-Agent": "AntraDrishti/0.1 public-data-import"}
        if existing:
            headers["Range"] = f"bytes={existing}-"
        request = urllib.request.Request(item["url"], headers=headers)
        try:
            with retry_urlopen(request, attempts=3, timeout=120) as response:
                append = existing > 0 and getattr(response, "status", 200) == 206
                if existing and not append:
                    existing = 0
                mode = "ab" if append else "wb"
                downloaded = existing
                last_report = time.monotonic()
                with part.open(mode) as handle:
                    while True:
                        chunk = response.read(4 * 1024 * 1024)
                        if not chunk:
                            break
                        handle.write(chunk)
                        downloaded += len(chunk)
                        now = time.monotonic()
                        if now - last_report >= 8:
                            pct = downloaded * 100 / expected_size if expected_size else 0
                            log(f"[downloading] {item['name']} {pct:5.1f}%")
                            last_report = now
            if part.stat().st_size != expected_size:
                raise IOError(f"size {part.stat().st_size} does not match expected {expected_size}")
            observed = md5sum(part)
            if observed != expected_md5:
                raise IOError(f"MD5 {observed} does not match expected {expected_md5}")
            part.replace(destination)
            log(f"[complete] {destination.name} ({expected_size / 1_073_741_824:.2f} GiB)")
            return {**item, "path": str(destination.resolve()), "status": "verified"}
        except Exception as exc:
            if attempt == 4:
                raise RuntimeError(f"Failed to download {item['name']}: {exc}") from exc
            log(f"Retrying {item['name']} ({attempt}/4): {exc}")
            time.sleep(2 ** attempt)
    raise AssertionError("unreachable")


def write_tsv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def write_csv(path: Path, fields: list[str], rows: list[dict[str, Any]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def build_antradrishti_inputs(records: list[dict[str, Any]], downloaded: list[dict[str, Any]], output: Path) -> None:
    paths_by_run: dict[str, list[str]] = {}
    for item in downloaded:
        paths_by_run.setdefault(item["run_accession"], []).append(item["path"])
    samplesheet: list[dict[str, Any]] = []
    metadata: list[dict[str, Any]] = []
    for record in records:
        accession = record["run_accession"]
        paths = sorted(paths_by_run.get(accession, []))
        strategy = str(record.get("library_strategy", "")).upper()
        if strategy not in {"AMPLICON", "16S"}:
            raise ValueError(
                f"{accession} has library strategy {strategy or 'UNKNOWN'}; "
                "AntraDrishti public import supports 16S amplicon runs only."
            )
        mode = "generic_16s"
        marker = "16s"
        layout = str(record.get("library_layout", "SINGLE")).lower()
        row = {field: "" for field in SAMPLESHEET_FIELDS}
        row.update({
            "sample_id": accession, "library_id": f"{accession}_{marker.upper()}",
            "r1": paths[0] if paths else "", "r2": paths[1] if len(paths) > 1 else "", "bam": "",
            "analysis_mode": mode, "marker_type": marker, "read_type": "short", "layout": layout,
            "platform": str(record.get("instrument_platform", "")).lower(), "run_id": record.get("study_accession", ""),
            "primer_status": "unknown", "control_type": "sample",
        })
        samplesheet.append(row)
        metadata.append({
            "sample_id": accession, "group": "", "subject_id": record.get("sample_accession", accession),
            "timepoint": "", "control_type": "sample", "scientific_name": record.get("scientific_name", ""),
            "study_accession": record.get("study_accession", ""), "notes": "Imported from ENA",
        })
    write_csv(output / "samplesheet.csv", SAMPLESHEET_FIELDS, samplesheet)
    metadata_fields = ["sample_id", "group", "subject_id", "timepoint", "control_type", "scientific_name", "study_accession", "notes"]
    write_csv(output / "metadata.csv", metadata_fields, metadata)
    (output / "paths-for-studio.txt").write_text(
        "\n".join(item["path"] for item in sorted(downloaded, key=lambda x: (x["run_accession"], x["name"]))) + "\n",
        encoding="utf-8",
    )


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--accessions-file", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=3)
    parser.add_argument("--metadata-only", action="store_true")
    args = parser.parse_args()
    accessions = [line.strip().upper() for line in args.accessions_file.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith("#")]
    invalid = [value for value in accessions if not value.startswith(("SRR", "ERR", "DRR")) or not value[3:].isdigit()]
    if invalid:
        parser.error("Invalid run accessions: " + ", ".join(invalid))
    if len(accessions) != len(set(accessions)):
        parser.error("The accession list contains duplicates")
    args.output.mkdir(parents=True, exist_ok=True)
    reads_dir = args.output / "reads"
    reads_dir.mkdir(exist_ok=True)

    log(f"Resolving {len(accessions)} run accessions through the ENA Portal API...")
    records = [query_run(accession) for accession in accessions]
    files = [item for record in records for item in record["files"]]
    total_bytes = sum(item["bytes"] for item in files)
    manifest_rows = []
    for record in records:
        for item in record["files"]:
            manifest_rows.append({
                "run_accession": record["run_accession"], "sample_accession": record.get("sample_accession", ""),
                "study_accession": record.get("study_accession", ""), "library_strategy": record.get("library_strategy", ""),
                "library_layout": record.get("library_layout", ""), "instrument_platform": record.get("instrument_platform", ""),
                "file_name": item["name"], "bytes": item["bytes"], "md5": item["md5"], "url": item["url"],
            })
    manifest_fields = ["run_accession", "sample_accession", "study_accession", "library_strategy", "library_layout", "instrument_platform", "file_name", "bytes", "md5", "url"]
    write_tsv(args.output / "download_manifest.tsv", manifest_fields, manifest_rows)
    (args.output / "ena_records.json").write_text(json.dumps(records, indent=2), encoding="utf-8")
    log(f"ENA resolved {len(files)} FASTQ file(s), total {total_bytes / 1_073_741_824:.2f} GiB")
    if args.metadata_only:
        return 0
    free = shutil.disk_usage(args.output).free
    if free < total_bytes * 1.05:
        raise RuntimeError(f"Insufficient disk space: need about {total_bytes * 1.05 / 1_073_741_824:.1f} GiB, have {free / 1_073_741_824:.1f} GiB")
    downloaded: list[dict[str, Any]] = []
    with ThreadPoolExecutor(max_workers=max(1, min(args.workers, 6))) as executor:
        futures = {executor.submit(download_file, item, reads_dir): item for item in files}
        for future in as_completed(futures):
            downloaded.append(future.result())
    build_antradrishti_inputs(records, downloaded, args.output)
    log(f"All {len(downloaded)} FASTQ files passed MD5 verification.")
    log(f"AntraDrishti samplesheet: {args.output / 'samplesheet.csv'}")
    log(f"Studio path list:   {args.output / 'paths-for-studio.txt'}")
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except KeyboardInterrupt:
        print("Download interrupted; rerun the same command to resume.", file=sys.stderr)
        raise SystemExit(130)
