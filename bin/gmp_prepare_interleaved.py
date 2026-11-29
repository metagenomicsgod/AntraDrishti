#!/usr/bin/env python3
"""Split paired interleaved FASTQ/FASTA into audited R1/R2 FASTQ files."""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
from pathlib import Path


def opener(path: Path, mode: str):
    return gzip.open(path, mode, encoding="utf-8") if path.suffix == ".gz" else path.open(mode, encoding="utf-8")


def spot_id(header: str) -> str:
    return header[1:].split()[0].removesuffix("/1").removesuffix("/2")


def fastq_records(path: Path):
    with opener(path, "rt") as handle:
        while True:
            header = handle.readline().rstrip("\n\r")
            if not header:
                return
            sequence = handle.readline().rstrip("\n\r")
            plus = handle.readline().rstrip("\n\r")
            quality = handle.readline().rstrip("\n\r")
            if not header.startswith("@") or not plus.startswith("+") or len(sequence) != len(quality):
                raise ValueError(f"{path}: malformed FASTQ record beginning {header!r}")
            yield header, sequence, quality


def fasta_records(path: Path, quality_score: int):
    quality_char = chr(quality_score + 33)
    with opener(path, "rt") as handle:
        header = None
        sequence = []
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(sequence)
                    yield "@" + header[1:], seq, quality_char * len(seq)
                header, sequence = line, []
            elif line:
                sequence.append(line)
        if header is not None:
            seq = "".join(sequence)
            yield "@" + header[1:], seq, quality_char * len(seq)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def split(source: Path, output_dir: Path, sample_id: str, fasta_quality: int | None) -> dict:
    output_dir.mkdir(parents=True, exist_ok=True)
    is_fasta = source.name.endswith((".fasta", ".fasta.gz", ".fa", ".fa.gz"))
    if is_fasta and fasta_quality is None:
        raise ValueError("FASTA input requires an explicit --fasta-quality score")
    records = fasta_records(source, fasta_quality) if is_fasta else fastq_records(source)
    outputs = [output_dir / f"{sample_id}_R1.fastq.gz", output_dir / f"{sample_id}_R2.fastq.gz"]
    pairs = 0
    lengths = [[], []]
    with gzip.open(outputs[0], "wt", encoding="utf-8") as r1, gzip.open(outputs[1], "wt", encoding="utf-8") as r2:
        iterator = iter(records)
        while True:
            try:
                first = next(iterator)
            except StopIteration:
                break
            try:
                second = next(iterator)
            except StopIteration as exc:
                raise ValueError(f"{source}: odd number of interleaved records") from exc
            if spot_id(first[0]) != spot_id(second[0]):
                raise ValueError(f"{source}: pair mismatch {first[0]!r} versus {second[0]!r}")
            for mate, (header, sequence, quality), destination in ((1, first, r1), (2, second, r2)):
                base = spot_id(header)
                destination.write(f"@{base}/{mate}\n{sequence}\n+\n{quality}\n")
                lengths[mate - 1].append(len(sequence))
            pairs += 1
    report = {
        "sample_id": sample_id,
        "source": str(source.resolve()),
        "source_sha256": sha256(source),
        "source_format": "FASTA" if is_fasta else "FASTQ",
        "pairs": pairs,
        "r1": str(outputs[0]), "r2": str(outputs[1]),
        "r1_length_range": [min(lengths[0]), max(lengths[0])],
        "r2_length_range": [min(lengths[1]), max(lengths[1])],
        "quality_reconstructed": is_fasta,
        "reconstructed_phred": fasta_quality if is_fasta else None,
    }
    (output_dir / f"{sample_id}.preparation_audit.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--sample-id", required=True)
    parser.add_argument("--fasta-quality", type=int, choices=range(0, 42))
    args = parser.parse_args()
    print(json.dumps(split(args.input, args.output_dir, args.sample_id, args.fasta_quality), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
