#!/usr/bin/env python3
"""Input/template utility for AntraDrishti."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

from gmp_modes import ACCEPTED_MODES, COMBINED_PANEL_MODE, PUBLIC_MODES, canonical_analysis_mode


MODES = PUBLIC_MODES
READ_TYPES = {"short", "long", "hybrid"}
LAYOUTS = {"single", "paired"}
CONTROL_TYPES = {
    "sample", "no_template_control", "extraction_blank", "library_blank",
    "positive_control", "technical_replicate",
}
MARKERS = {"16s", "target_species", "none"}
PRIMER_STATUSES = {"present", "already_trimmed", "absent", "unknown"}

COMMON_COLUMNS = [
    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode",
    "marker_type", "read_type", "layout", "platform", "barcode", "run_id",
    "chip_type", "primer_set", "region", "primer_status", "control_type",
]

TEMPLATES = {
    "generic_16s": [[
        "EXAMPLE001", "EXAMPLE001_16S", "/path/sample_R1.fastq.gz",
        "/path/sample_R2.fastq.gz", "", "generic_16s", "16s", "short",
        "paired", "illumina", "", "", "NA", "341F_806R", "V3-V4",
        "present", "sample",
    ]],
    COMBINED_PANEL_MODE: [
        ["EXAMPLE002", "EXAMPLE002_16S", "/path/community_16s.fastq.gz", "", "",
         COMBINED_PANEL_MODE, "16s", "short", "single",
         "iontorrent", "IonCode_0101", "RUN001", "Ion540", "kit_pool",
         "multi_region", "already_trimmed", "sample"],
        ["EXAMPLE002", "EXAMPLE002_TARGET", "/path/target_panel.fastq.gz", "", "",
         COMBINED_PANEL_MODE, "target_species", "short", "single",
         "iontorrent", "IonCode_0102", "RUN001", "Ion540", "kit_pool",
         "target_panel", "already_trimmed", "sample"],
    ],
}

METADATA_COLUMNS = [
    "sample_id", "group", "subject_id", "timepoint", "control_type",
    "disease_stage", "drug_sensitivity", "treatment_phase", "regimen",
    "antibiotic_history", "age", "sex", "bmi", "collection_date",
    "storage_temperature", "extraction_kit", "extraction_batch",
    "library_batch", "sequencing_run", "notes",
]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError("file has no header")
        rows = [{k: (v or "").strip() for k, v in row.items()} for row in reader]
        return list(reader.fieldnames), rows


def check_fastq(path: Path, records: int = 1000) -> tuple[bool, str]:
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            checked = 0
            while checked < records:
                block = [handle.readline() for _ in range(4)]
                if not block[0]:
                    break
                if any(line == "" for line in block):
                    return False, "truncated FASTQ record"
                if not block[0].startswith("@") or not block[2].startswith("+"):
                    return False, f"invalid FASTQ structure near record {checked + 1}"
                seq, qual = block[1].rstrip(), block[3].rstrip()
                if len(seq) != len(qual):
                    return False, f"sequence/quality length mismatch near record {checked + 1}"
                checked += 1
        if checked == 0:
            return False, "empty FASTQ"
        return True, f"validated {checked} records"
    except (OSError, EOFError) as exc:
        return False, f"cannot read FASTQ/gzip: {exc}"


# DADA2 learns its error model from how errors vary with the quality score. Files that carry
# only a flat placeholder (for example SRA "Lite" downloads: Q30 for every base, Q3 for
# rejected ones) give it nothing to fit, and learnErrors stops with "Error matrix is NULL".
# Coarse binning (Illumina NovaSeq: 4 values) still runs but fits the model less well.
FLAT_QUALITY_MAX_VALUES = 3
BINNED_QUALITY_MAX_VALUES = 7


def quality_values(path: Path, records: int = 1000) -> list[int]:
    """Distinct Phred+33 quality scores in the first records of a FASTQ."""
    seen: set[str] = set()
    try:
        with path.open("rb") as raw:
            opener = gzip.open if raw.read(2) == b"\x1f\x8b" else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
            for index, line in enumerate(handle):
                if index >= records * 4:
                    break
                if index % 4 == 3:
                    seen.update(line.rstrip("\r\n"))
    except (OSError, EOFError):
        return []
    return sorted(ord(char) - 33 for char in seen)


def quality_issues(manifest: list[dict], denoiser: str) -> list[dict]:
    """Stop DADA2 runs on FASTQs without per-base quality scores; warn on coarse binning."""
    if denoiser != "dada2":
        return []
    flat, binned, values_seen = [], [], set()
    for row in manifest:
        if row.get("analysis_mode") != "generic_16s":
            continue
        for info in row.get("files", []):
            values = info.get("quality_values")
            if not values:
                continue
            name = Path(info.get("source_path") or info.get("path", "")).name
            if len(values) <= FLAT_QUALITY_MAX_VALUES:
                flat.append(name)
                values_seen.update(values)
            elif len(values) <= BINNED_QUALITY_MAX_VALUES:
                binned.append(name)
    issues = []
    if flat:
        examples = ", ".join(flat[:3]) + (f" and {len(flat) - 3} more" if len(flat) > 3 else "")
        scores = ", ".join(f"Q{value}" for value in sorted(values_seen))
        issues.append({"level": "ERROR", "row": 0, "field": "quality_scores", "message": (
            f"{len(flat)} FASTQ file(s) carry only {len(values_seen)} distinct quality score(s) ({scores}): {examples}. "
            "DADA2 learns its error model from real per-base quality scores and cannot run on these "
            "(SRA 'Lite' downloads replace them with a flat Q30). Choose Deblur (--amplicon_denoiser deblur), "
            "or download the reads with their original quality scores, for example as FASTQ from ENA.")})
    if binned:
        examples = ", ".join(binned[:3]) + (f" and {len(binned) - 3} more" if len(binned) > 3 else "")
        issues.append({"level": "WARNING", "row": 0, "field": "quality_scores", "message": (
            f"{len(binned)} FASTQ file(s) use binned quality scores (at most {BINNED_QUALITY_MAX_VALUES} distinct "
            f"values): {examples}. DADA2 will run but its error model fits binned scores less well; "
            "compare with Deblur if the results matter.")})
    return issues


def check_bam(path: Path) -> tuple[bool, str]:
    try:
        with path.open("rb") as raw:
            prefix = raw.read(2)
        opener = gzip.open if prefix == b"\x1f\x8b" else open
        with opener(path, "rb") as handle:
            magic = handle.read(4)
        if magic != b"BAM\x01":
            return False, "invalid BAM magic; expected BAM\\x01 after BGZF decompression"
        return True, "BAM magic validated"
    except (OSError, EOFError) as exc:
        return False, f"cannot read BAM/BGZF: {exc}"


def validate_samplesheet(path: Path, base_dir: Path | None = None) -> tuple[list[dict], list[dict]]:
    header, rows = read_csv(path)
    base_dir = (base_dir or path.parent).expanduser().resolve()
    errors, manifest = [], []
    missing = [col for col in COMMON_COLUMNS if col not in header]
    if missing:
        return ([{"level": "ERROR", "row": 1, "field": "header",
                  "message": f"missing columns: {', '.join(missing)}"}], [])

    seen_libraries, seen_paths = set(), set()
    ion_pairs: dict[str, list[dict]] = {}
    for idx, row in enumerate(rows, 2):
        if row["sample_id"].startswith("EXAMPLE"):
            continue
        row["analysis_mode"] = canonical_analysis_mode(row["analysis_mode"])
        def problem(field: str, message: str, level: str = "ERROR") -> None:
            errors.append({"level": level, "row": idx, "field": field, "message": message})

        for field in ("sample_id", "library_id", "analysis_mode", "marker_type",
                      "read_type", "layout", "platform", "control_type"):
            if not row[field]:
                problem(field, "required value is empty")
        if row["analysis_mode"] not in MODES:
            problem("analysis_mode", f"must be one of {sorted(MODES)}")
        if row["marker_type"] not in MARKERS:
            problem("marker_type", f"must be one of {sorted(MARKERS)}")
        if row["read_type"] not in READ_TYPES:
            problem("read_type", f"must be one of {sorted(READ_TYPES)}")
        if row["layout"] not in LAYOUTS:
            problem("layout", f"must be one of {sorted(LAYOUTS)}")
        if row["control_type"] not in CONTROL_TYPES:
            problem("control_type", f"must be one of {sorted(CONTROL_TYPES)}")
        if row["primer_status"] not in PRIMER_STATUSES:
            problem("primer_status", f"must be one of {sorted(PRIMER_STATUSES)}")
        if row["library_id"] in seen_libraries:
            problem("library_id", "duplicate library_id")
        seen_libraries.add(row["library_id"])

        supplied = [field for field in ("r1", "bam") if row[field]]
        if len(supplied) != 1:
            problem("r1/bam", "supply exactly one primary input: r1 or bam")
        if row["layout"] == "paired" and row["r1"] and not row["r2"]:
            problem("r2", "paired libraries require r2")
        if row["layout"] == "single" and row["r2"]:
            problem("r2", "single-end libraries must not define r2")
        if row["bam"] and row["r2"]:
            problem("r2", "BAM input must not also define r2; pairing is read from the BAM flags")

        if row["analysis_mode"] == "generic_16s" and row["marker_type"] != "16s":
            problem("marker_type", "generic_16s requires marker_type=16s")
        if row["marker_type"] == "16s" and row["primer_status"] == "unknown":
            problem("primer_status", "16S analysis requires present, already_trimmed, or absent")
        if row["analysis_mode"] == COMBINED_PANEL_MODE:
            if row["read_type"] != "short" or row["layout"] != "single":
                problem("read_type/layout", "Combined panel currently requires short, single-end data")
            if row["platform"].lower() != "iontorrent":
                problem("platform", "Combined panel currently requires platform=iontorrent")
            if not row["barcode"]:
                problem("barcode", "Combined-panel libraries require a barcode")
            if row["marker_type"] not in {"16s", "target_species"}:
                problem("marker_type", "Combined-panel marker must be 16s or target_species")
            ion_pairs.setdefault(row["sample_id"], []).append(row)

        inputs = [row[x] for x in ("r1", "r2", "bam") if row[x]]
        file_info = []
        for raw in inputs:
            input_path = Path(raw).expanduser()
            if not input_path.is_absolute():
                input_path = base_dir / input_path
            normalized = str(input_path.resolve()) if input_path.exists() else str(input_path)
            if normalized in seen_paths:
                problem("input", f"input file reused by another library: {raw}")
            seen_paths.add(normalized)
            info = {"path": str(input_path.resolve()), "source_path": raw,
                    "exists": input_path.is_file()}
            if not input_path.is_file():
                problem("input", f"file does not exist: {raw}")
            else:
                info.update({"size_bytes": input_path.stat().st_size, "sha256": sha256(input_path)})
                if re.search(r"\.(fastq|fq)(\.gz)?$", input_path.name, re.I):
                    valid, message = check_fastq(input_path)
                    info.update({"fastq_valid": valid, "fastq_message": message})
                    if not valid:
                        problem("input", f"{raw}: {message}")
                    else:
                        info["quality_values"] = quality_values(input_path)
                elif input_path.suffix.lower() == ".bam":
                    valid, message = check_bam(input_path)
                    info.update({"bam_valid": valid, "bam_message": message})
                    if not valid:
                        problem("input", f"{raw}: {message}")
            file_info.append(info)
        canonical = dict(row)
        for field in ("r1", "r2", "bam"):
            if canonical[field]:
                candidate = Path(canonical[field]).expanduser()
                if not candidate.is_absolute():
                    candidate = base_dir / candidate
                canonical[field] = str(candidate.resolve())
        manifest.append({**canonical, "files": file_info})

    for sample_id, pair_rows in ion_pairs.items():
        biological = [r for r in pair_rows if r["control_type"] == "sample"]
        if biological:
            markers = {r["marker_type"] for r in biological}
            barcodes = [r["barcode"] for r in biological]
            if markers != {"16s", "target_species"}:
                errors.append({"level": "ERROR", "row": 0, "field": "marker_type",
                               "message": f"Combined-panel sample {sample_id} requires one 16s and one target_species library"})
            if len(barcodes) != len(set(barcodes)):
                errors.append({"level": "ERROR", "row": 0, "field": "barcode",
                               "message": f"Combined-panel sample {sample_id} must use distinct barcodes"})
    return errors, manifest


def validate_metadata(path: Path, sample_ids: set[str]) -> tuple[list[dict], list[dict]]:
    header, rows = read_csv(path)
    # Only identity and control classification are universally required.
    # Group, longitudinal and batch columns improve statistical interpretation
    # but are optional; an absent optional field must not block profiling.
    required = {"sample_id", "control_type"}
    errors = []
    if missing := sorted(required - set(header)):
        errors.append({"level": "ERROR", "row": 1, "field": "header",
                       "message": f"missing columns: {', '.join(missing)}"})
        return errors, rows
    seen = set()
    for idx, row in enumerate(rows, 2):
        sid = row["sample_id"]
        if sid.startswith("EXAMPLE"):
            continue
        if not sid:
            errors.append({"level": "ERROR", "row": idx, "field": "sample_id", "message": "empty sample_id"})
        if sid in seen:
            errors.append({"level": "ERROR", "row": idx, "field": "sample_id", "message": "duplicate sample_id"})
        seen.add(sid)
        if sid not in sample_ids:
            errors.append({"level": "WARNING", "row": idx, "field": "sample_id",
                           "message": "metadata sample is absent from samplesheet"})
        if row["control_type"] not in CONTROL_TYPES:
            errors.append({"level": "ERROR", "row": idx, "field": "control_type",
                           "message": f"must be one of {sorted(CONTROL_TYPES)}"})
    for sid in sorted(sample_ids - seen):
        errors.append({"level": "ERROR", "row": 0, "field": "sample_id",
                       "message": f"samplesheet sample is absent from metadata: {sid}"})
    return errors, rows


def write_csv(path: Path, columns: list[str], rows: list[list[str]]) -> None:
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow(columns)
        writer.writerows(rows)


def create_templates(mode: str, output: Path) -> None:
    mode = canonical_analysis_mode(mode)
    output.mkdir(parents=True, exist_ok=True)
    write_csv(output / "samplesheet.csv", COMMON_COLUMNS, TEMPLATES[mode])
    example_sample_id = TEMPLATES[mode][0][0]
    write_csv(output / "metadata.csv", METADATA_COLUMNS, [[
        example_sample_id, "Healthy", "S001", "Baseline", "sample", "Healthy",
        "NA", "NA", "NA", "No", "35", "Female", "23.4", "2026-01-10",
        "-80C", "MagMAX", "EXT01", "LIB01", "RUN001", "Replace example row",
    ]])
    params = f'''input: samplesheet.csv
metadata: metadata.csv
outdir: results
database_manifest: null
analysis_mode: {mode}
read_type: short
validate_only: false
memory_low: 4 GB
memory_medium: 12 GB
memory_high: 14 GB
run_picrust2: true
picrust2_min_feature_count: 10
picrust2_min_prevalence: 2
picrust2_max_features: 2000
qiime2_environment: https://raw.githubusercontent.com/qiime2/distributions/refs/heads/dev/2026.1/amplicon/released/qiime2-amplicon-ubuntu-latest-conda.yml
silva_classifier: null
gtdb_ssu_classifier: null
greengenes2_classifier: null
ncbi_16s_classifier: null
taxonomy_min_confidence: 0.7
primer_forward: null
primer_reverse: null
cutadapt_error_rate: 0.1
cutadapt_min_length: 50
qiime_sampling_depth: 0
qiime_trunc_len_f: 0
qiime_trunc_len_r: 0
qiime_trim_left_f: 0
qiime_trim_left_r: 0
ion_target_results: null
ion_target_reference: null
ion_target_reference_metadata: null
ion_target_strategy: vendor
ion_target_min_reads: 10
ion_target_min_fraction: 0.0001
ion_target_min_mapq: 20
ion_trim_left: 0
ion_trunc_len: 0
statistics_group_column: group
statistics_permutations: 999
statistics_seed: 17
statistics_min_group_size: 3
remove_contaminants: false
contaminant_prevalence_ratio: 2.0
contaminant_abundance_ratio: 10.0
contaminant_min_control_prevalence: 0.5
'''
    (output / "params.yml").write_text(params, encoding="utf-8")
    shutil.copyfile(Path(__file__).resolve().parents[1] / "templates" / "metadata_dictionary.tsv",
                    output / "metadata_dictionary.tsv")
    if mode == COMBINED_PANEL_MODE:
        shutil.copyfile(Path(__file__).resolve().parents[1] / "templates" / "target_reference_metadata.tsv",
                        output / "target_reference_metadata.tsv")
    (output / "README.md").write_text(
        f"# Input templates: {mode}\n\nReplace all EXAMPLE rows, then validate with `gmp_input.py validate`.\n",
        encoding="utf-8",
    )


def command_validate(args: argparse.Namespace) -> int:
    output = Path(args.output_dir)
    output.mkdir(parents=True, exist_ok=True)
    base_dir = Path(args.base_dir) if args.base_dir else None
    errors, manifest = validate_samplesheet(Path(args.samplesheet), base_dir)
    requested_mode = canonical_analysis_mode(args.analysis_mode)
    if requested_mode:
        for row_number, row in enumerate(manifest, 2):
            if row["analysis_mode"] != requested_mode:
                errors.append({"level": "ERROR", "row": row_number, "field": "analysis_mode",
                               "message": f"samplesheet value {row['analysis_mode']} does not match requested {requested_mode}"})
    if args.read_type:
        for row_number, row in enumerate(manifest, 2):
            if row["read_type"] != args.read_type:
                errors.append({"level": "ERROR", "row": row_number, "field": "read_type",
                               "message": f"samplesheet value {row['read_type']} does not match requested {args.read_type}"})
    errors.extend(quality_issues(manifest, args.denoiser or ""))
    sample_ids = {row["sample_id"] for row in manifest}
    metadata_rows = []
    if args.metadata:
        meta_errors, metadata_rows = validate_metadata(Path(args.metadata), sample_ids)
        errors.extend(meta_errors)
    with (output / "validation_issues.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["level", "row", "field", "message"], delimiter="\t")
        writer.writeheader(); writer.writerows(errors)
    (output / "validated_manifest.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    with (output / "validated_samplesheet.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=COMMON_COLUMNS)
        writer.writeheader()
        for row in manifest:
            writer.writerow({field: row.get(field, "") for field in COMMON_COLUMNS})
    (output / "metadata.json").write_text(json.dumps(metadata_rows, indent=2), encoding="utf-8")
    error_count = sum(issue["level"] == "ERROR" for issue in errors)
    summary = {"libraries": len(manifest), "samples": len(sample_ids),
               "errors": error_count, "warnings": len(errors) - error_count,
               "status": "FAIL" if error_count else "PASS"}
    (output / "validation_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))
    return 1 if error_count else 0


def parser() -> argparse.ArgumentParser:
    root = argparse.ArgumentParser(description=__doc__)
    sub = root.add_subparsers(dest="command", required=True)
    create = sub.add_parser("create-templates", help="write ready-to-fill input templates")
    create.add_argument("--mode", choices=sorted(ACCEPTED_MODES), required=True)
    create.add_argument("--output-dir", required=True)
    validate = sub.add_parser("validate", help="validate files and build an internal manifest")
    validate.add_argument("--samplesheet", required=True)
    validate.add_argument("--metadata")
    validate.add_argument("--base-dir", help="resolve relative sequence paths from this directory")
    validate.add_argument("--output-dir", required=True)
    validate.add_argument("--analysis-mode", choices=sorted(ACCEPTED_MODES))
    validate.add_argument("--read-type", choices=sorted(READ_TYPES))
    validate.add_argument("--denoiser", choices=("dada2", "deblur", "unoise3"),
                          help="planned 16S denoiser; DADA2 is refused for FASTQs without real quality scores")
    return root


def main() -> int:
    args = parser().parse_args()
    if args.command == "create-templates":
        create_templates(args.mode, Path(args.output_dir))
        return 0
    return command_validate(args)


if __name__ == "__main__":
    sys.exit(main())
