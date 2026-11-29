#!/usr/bin/env python3
"""Generate deterministic paired-end 16S reads with removable primers."""

from __future__ import annotations

import argparse
import csv
import gzip
import random
from pathlib import Path

from generate_ion_functional_fixture import METADATA_COLUMNS, SAMPLESHEET_COLUMNS


FORWARD_PRIMER = "ACGTACGTACGTACGTA"
REVERSE_PRIMER = "TGCATGCATGCATGCAT"


def reverse_complement(sequence: str) -> str:
    return sequence.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def template(seed: int, length: int = 360) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


TEMPLATES = [template(101), template(211), template(307)]


def observed_read(true_sequence: str, rng: random.Random, read_number: int) -> tuple[str, str]:
    quality_levels = (38, 35, 30, 25)
    observed, qualities = [], []
    for position, base in enumerate(true_sequence):
        quality = quality_levels[(position + read_number) % len(quality_levels)]
        if rng.random() < 10 ** (-quality / 10):
            base = rng.choice([candidate for candidate in "ACGT" if candidate != base])
        observed.append(base)
        qualities.append(chr(quality + 33))
    return "".join(observed), "".join(qualities)


def write_pair(r1: Path, r2: Path, sample: str, counts: list[int]) -> None:
    rng = random.Random(f"{sample}-paired-error-model")
    with gzip.open(r1, "wt", encoding="ascii") as forward, gzip.open(r2, "wt", encoding="ascii") as reverse:
        read_number = 0
        for template_index, count in enumerate(counts):
            internal = TEMPLATES[template_index]
            forward_true = internal[:233]
            reverse_true = reverse_complement(internal[-233:])
            for _ in range(count):
                read_number += 1
                forward_observed, forward_quality = observed_read(forward_true, rng, read_number)
                reverse_observed, reverse_quality = observed_read(reverse_true, rng, read_number + 7)
                name = f"@{sample}_{read_number}"
                forward.write(
                    f"{name}/1\n{FORWARD_PRIMER}{forward_observed}\n+\n"
                    f"{'I' * len(FORWARD_PRIMER)}{forward_quality}\n"
                )
                reverse.write(
                    f"{name}/2\n{REVERSE_PRIMER}{reverse_observed}\n+\n"
                    f"{'I' * len(REVERSE_PRIMER)}{reverse_quality}\n"
                )


def generate(output: Path) -> None:
    reads = output / "reads"
    reads.mkdir(parents=True, exist_ok=True)
    samplesheet_rows, metadata_rows = [], []
    for index in range(1, 7):
        sample = f"GEN{index:03d}"
        group = "Group_A" if index <= 3 else "Group_B"
        counts = [700, 200, 100] if group == "Group_A" else [100, 200, 700]
        r1 = reads / f"{sample}_R1.fastq.gz"
        r2 = reads / f"{sample}_R2.fastq.gz"
        write_pair(r1, r2, sample, counts)
        samplesheet_rows.append([
            sample, f"{sample}_16S", r1.as_posix(), r2.as_posix(), "",
            "generic_16s", "16s", "short", "paired", "illumina", "",
            "GENERIC_FUNCTIONAL_RUN", "NA", "synthetic_primers", "V3-V4",
            "present", "sample",
        ])
        metadata_rows.append([
            sample, group, sample, "Baseline", "sample", "Synthetic", "NA",
            "NA", "NA", "No", str(25 + index), "Female" if index % 2 else "Male",
            "22.0", "2026-07-12", "-80C", "SyntheticKit", "EXT01", "LIB01",
            "GENERIC_FUNCTIONAL_RUN", "Deterministic paired-end functional fixture",
        ])
    with (output / "samplesheet.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle); writer.writerow(SAMPLESHEET_COLUMNS); writer.writerows(samplesheet_rows)
    with (output / "metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle); writer.writerow(METADATA_COLUMNS); writer.writerows(metadata_rows)
    (output / "primers.txt").write_text(
        f"primer_forward={FORWARD_PRIMER}\nprimer_reverse={REVERSE_PRIMER}\n", encoding="utf-8"
    )
    print(f"Generated 6 paired generic 16S libraries under {output}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default="tests/functional/generic_16s")
    args = parser.parse_args()
    generate(Path(args.output_dir))


if __name__ == "__main__":
    main()
