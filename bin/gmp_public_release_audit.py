#!/usr/bin/env python3
"""Fail when a proposed public source release contains local or sensitive files."""

from __future__ import annotations

import re
import sys
from pathlib import Path, PurePosixPath


ROOT = Path(__file__).resolve().parents[1]
MAX_PUBLIC_FILE_BYTES = 5 * 1024 * 1024
FORBIDDEN_PARTS = {
    ".nextflow", "work", "results", "studio-data", "project_input",
    "validation_package", "database_readiness", "diagnostics", "__pycache__",
}
SEQUENCE_SUFFIXES = (
    ".fastq", ".fastq.gz", ".fq", ".fq.gz", ".fasta", ".fasta.gz",
    ".fa", ".fa.gz", ".bam", ".cram", ".qza", ".qzv",
)
ALLOWED_SYNTHETIC_PREFIXES = (
    "tests/functional/generic_16s/reads/",
    "tests/functional/ion/reads/",
)
ALLOWED_SYNTHETIC_FILES = {"tests/smoke/reads.fastq"}
LOCAL_PATH_PATTERNS = (
    re.compile(r"[A-Za-z]:\\Users\\[^\\\s]+", re.IGNORECASE),
    re.compile(r"/mnt/[a-z]/Users/[^/\s]+", re.IGNORECASE),
    # Require a path boundary so URLs such as ncbi.nlm.nih.gov/home/about/ are
    # not mistaken for Linux home directories.
    re.compile(r"(?<![A-Za-z0-9._-])/home/(?!USER\b|user\b)[A-Za-z0-9._-]+/"),
)
SECRET_PATTERNS = (
    re.compile(r"-----BEGIN (?:RSA |OPENSSH |EC )?PRIVATE KEY-----"),
    re.compile(r"\bsk-[A-Za-z0-9_-]{20,}\b"),
    re.compile(r"\bgh[pousr]_[A-Za-z0-9]{20,}\b"),
)
TEXT_SUFFIXES = {
    ".cff", ".csv", ".groovy", ".html", ".js", ".json", ".md", ".nf",
    ".py", ".r", ".sh", ".tsv", ".txt", ".yml", ".yaml", ".ps1", ".cmd",
}


def audit(paths: list[str]) -> list[str]:
    findings: list[str] = []
    for raw in paths:
        relative = raw.strip().replace("\\", "/")
        if not relative:
            continue
        pure = PurePosixPath(relative)
        if any(part in FORBIDDEN_PARTS for part in pure.parts):
            findings.append(f"forbidden generated/local path: {relative}")
            continue
        lower = relative.lower()
        if lower.endswith(SEQUENCE_SUFFIXES):
            allowed = relative in ALLOWED_SYNTHETIC_FILES or relative.startswith(ALLOWED_SYNTHETIC_PREFIXES)
            if not allowed:
                findings.append(f"sequence or binary reference file: {relative}")
        path = ROOT / Path(*pure.parts)
        if not path.is_file():
            findings.append(f"tracked path is missing locally: {relative}")
            continue
        if path.stat().st_size > MAX_PUBLIC_FILE_BYTES:
            findings.append(f"file exceeds 5 MiB public-source limit: {relative}")
        suffix = path.suffix.lower()
        if suffix not in TEXT_SUFFIXES and not relative.endswith(".cff"):
            continue
        try:
            content = path.read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            findings.append(f"could not inspect {relative}: {exc}")
            continue
        for pattern in LOCAL_PATH_PATTERNS:
            if pattern.search(content):
                findings.append(f"machine-specific absolute path in {relative}")
                break
        for pattern in SECRET_PATTERNS:
            if pattern.search(content):
                findings.append(f"possible credential or private key in {relative}")
                break
    return sorted(set(findings))


def main() -> int:
    paths = [line for line in sys.stdin.read().splitlines() if line.strip()]
    if not paths:
        print("No tracked paths were supplied. Use: git ls-files | python bin/gmp_public_release_audit.py", file=sys.stderr)
        return 2
    findings = audit(paths)
    if findings:
        print("Public-release audit failed:", file=sys.stderr)
        for finding in findings:
            print(f"- {finding}", file=sys.stderr)
        return 1
    print(f"Public-release audit passed for {len(paths)} tracked files.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

