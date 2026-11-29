#!/usr/bin/env python3
"""Generate a deterministic dual-pool Ion fixture for full workflow testing."""

from __future__ import annotations

import argparse
import csv
import gzip
import random
from pathlib import Path


SAMPLESHEET_COLUMNS = [
    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode",
    "marker_type", "read_type", "layout", "platform", "barcode", "run_id",
    "chip_type", "primer_set", "region", "primer_status", "control_type",
]
METADATA_COLUMNS = [
    "sample_id", "group", "subject_id", "timepoint", "control_type",
    "disease_stage", "drug_sensitivity", "treatment_phase", "regimen",
    "antibiotic_history", "age", "sex", "bmi", "collection_date",
    "storage_temperature", "extraction_kit", "extraction_batch",
    "library_batch", "sequencing_run", "notes",
]


def sequence(seed: int, length: int = 250) -> str:
    rng = random.Random(seed)
    return "".join(rng.choice("ACGT") for _ in range(length))


ASVS = [sequence(17), sequence(29), sequence(43)]


def write_fastq(path: Path, sample: str, counts: list[int]) -> None:
    rng = random.Random(f"{sample}-ion-error-model")
    quality_levels = (38, 35, 30, 25)
    with gzip.open(path, "wt", encoding="ascii") as handle:
        read_number = 0
        for asv_index, count in enumerate(counts):
            for _ in range(count):
                read_number += 1
                observed = []
                qualities = []
                for position, base in enumerate(ASVS[asv_index]):
                    quality = quality_levels[(position + read_number) % len(quality_levels)]
                    if rng.random() < 10 ** (-quality / 10):
                        base = rng.choice([candidate for candidate in "ACGT" if candidate != base])
                    observed.append(base)
                    qualities.append(chr(quality + 33))
                seq = "".join(observed)
                qual = "".join(qualities)
                handle.write(f"@{sample}_{read_number}\n{seq}\n+\n{qual}\n")


def write_target_fastq(path: Path, sample: str) -> None:
    with gzip.open(path, "wt", encoding="ascii") as handle:
        seq = ASVS[0][:150]
        for index in range(1, 101):
            handle.write(f"@{sample}_target_{index}\n{seq}\n+\n{'I' * len(seq)}\n")


def generate(output: Path) -> None:
    reads = output / "reads"
    reads.mkdir(parents=True, exist_ok=True)
    samplesheet_rows = []
    metadata_rows = []
    target_rows = []
    for index in range(1, 7):
        sample = f"ION{index:03d}"
        group = "Group_A" if index <= 3 else "Group_B"
        counts = [700, 200, 100] if group == "Group_A" else [100, 200, 700]
        path_16s = reads / f"{sample}_16S.fastq.gz"
        path_target = reads / f"{sample}_TARGET.fastq.gz"
        write_fastq(path_16s, sample, counts)
        write_target_fastq(path_target, sample)
        for marker, path, suffix, region in (
            ("16s", path_16s, "16S", "multi_region"),
            ("target_species", path_target, "TARGET", "target_panel"),
        ):
            samplesheet_rows.append([
                sample, f"{sample}_{suffix}", path.as_posix(), "", "",
                "ion_ampliseq_microbiome_health", marker, "short", "single",
                "iontorrent", f"IonCode_{index:04d}_{suffix}", "FUNCTIONAL_RUN",
                "Ion540", "kit_pool", region, "already_trimmed", "sample",
            ])
        metadata_rows.append([
            sample, group, sample, "Baseline", "sample", "Synthetic", "NA",
            "NA", "NA", "No", str(30 + index), "Female" if index % 2 else "Male",
            "22.0", "2026-07-12", "-80C", "SyntheticKit", "EXT01", "LIB01",
            "FUNCTIONAL_RUN", "Deterministic functional-test fixture",
        ])
        target_rows.extend([
            [sample, "Bacteroides fragilis", 500 if group == "Group_A" else 50,
             0.50 if group == "Group_A" else 0.05, "Detected"],
            [sample, "Faecalibacterium prausnitzii", 100 if group == "Group_A" else 600,
             0.10 if group == "Group_A" else 0.60, "Detected"],
            [sample, "Escherichia coli", 20, 0.02, "Detected"],
        ])
    with (output / "samplesheet.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle); writer.writerow(SAMPLESHEET_COLUMNS); writer.writerows(samplesheet_rows)
    with (output / "metadata.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle); writer.writerow(METADATA_COLUMNS); writer.writerows(metadata_rows)
    with (output / "ion_target_results.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Sample Name", "Species Name", "Read Count", "Normalized Read Count", "Detected"])
        writer.writerows(target_rows)
    print(f"Generated {len(samplesheet_rows)} libraries for 6 samples under {output}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", default="tests/functional/ion")
    args = parser.parse_args()
    generate(Path(args.output_dir))


if __name__ == "__main__":
    main()
