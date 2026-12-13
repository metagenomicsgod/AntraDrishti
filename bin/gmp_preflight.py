#!/usr/bin/env python3
"""Pre-run sequence identity check for 16S and Target Species libraries.

Before a full analysis starts, a small sample of reads from every library is
classified with the configured SILVA classifier. A 16S library should be
dominated by bacterial 16S rRNA; a Target Species library is a targeted panel
and is expected to be mostly *not* classifiable as bacterial 16S. The check
also compares the two pools of each sample (a 16S-like Target library next to
a non-16S "16S" library suggests the barcodes are swapped) and flags libraries
whose read length or read count is far from the rest of the chip.

This is a screening check on a read sample. It does not replace the full
analysis and does not establish biological identity of any organism.

The classification step needs the QIIME 2 environment (qiime2,
q2-feature-classifier); the sampling, length and depth checks do not.
"""

from __future__ import annotations

import argparse
import gzip
import json
import os
import statistics
import sys
import tempfile
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gmp_bam_reader import is_bam, sample_bam_sequences  # noqa: E402
from gmp_input import FLAT_QUALITY_MAX_VALUES, quality_values  # noqa: E402

DEFAULT_READS = 300
SKIP_READS = 2000          # skip run-start reads, which are often lower quality
LENGTH_SAMPLE = 2000
MIN_LENGTH = 80
PASS_BACTERIAL = 0.5
FAIL_BACTERIAL = 0.2
TARGET_16S_LIKE = 0.5
LOW_DEPTH_READS = 1000
SHORT_LENGTH_RATIO = 0.6

CLASSES = ("bacteria", "archaea", "eukaryota", "organelle", "unassigned")


def open_text(path: Path):
    with path.open("rb") as handle:
        magic = handle.read(2)
    if magic == b"\x1f\x8b":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")
    return path.open(encoding="utf-8", errors="replace")


def iter_sequences(path: Path):
    """Yield sequences from FASTQ or FASTA (plain or gzip)."""
    with open_text(path) as handle:
        first = handle.readline()
        if not first:
            return
        if first.startswith("@"):
            while first:
                sequence = handle.readline().strip()
                handle.readline()
                handle.readline()
                yield sequence
                first = handle.readline()
        elif first.startswith(">"):
            parts: list[str] = []
            for line in handle:
                if line.startswith(">"):
                    yield "".join(parts)
                    parts = []
                else:
                    parts.append(line.strip())
            yield "".join(parts)
        else:
            raise ValueError("not a FASTQ or FASTA file")


def sample_library(path: Path, reads: int = DEFAULT_READS, skip: int = SKIP_READS) -> dict:
    """Take a read sample after the run-start reads, plus a length profile.

    Small libraries are topped up from their first reads so they are still
    checked. ``complete_scan`` tells whether the whole file was read, in which
    case ``total_reads`` is exact.
    """
    if is_bam(path):
        # Ion BAM exports are often sorted by genome position, so the first reads
        # come from a few genomes only; sample evenly across the whole file.
        sample, total = sample_bam_sequences(path, max(reads, LENGTH_SAMPLE))
        lengths = [len(sequence) for sequence in sample[:LENGTH_SAMPLE]]
        long_enough = [sequence for sequence in sample if len(sequence) >= MIN_LENGTH]
        return {"reads": long_enough[:reads], "lengths": lengths, "total_reads": total, "complete_scan": True}
    early: list[str] = []
    chosen: list[str] = []
    lengths: list[int] = []
    total = 0
    complete = True
    for sequence in iter_sequences(path):
        total += 1
        if len(lengths) < LENGTH_SAMPLE:
            lengths.append(len(sequence))
        if len(sequence) >= MIN_LENGTH:
            if total <= skip:
                if len(early) < reads:
                    early.append(sequence)
            else:
                chosen.append(sequence)
        if len(chosen) >= reads and len(lengths) >= LENGTH_SAMPLE:
            complete = False
            break
    if len(chosen) < reads:
        chosen += early[: reads - len(chosen)]
    return {
        "reads": chosen,
        "lengths": lengths,
        "total_reads": total if complete else None,
        "complete_scan": complete,
    }


def taxon_class(taxon: str) -> str:
    ranks = [part.strip() for part in str(taxon).split(";") if part.strip()]
    if not ranks or ranks[0].lower() in {"unassigned", "unclassified"}:
        return "unassigned"
    names = {part[:3].lower(): part[3:].strip().lower() for part in ranks if len(part) > 3 and part[1:3] == "__"}
    if names.get("f__") == "mitochondria" or names.get("o__") == "chloroplast":
        return "organelle"
    domain = names.get("d__") or names.get("k__") or ""
    if domain in {"bacteria", "archaea", "eukaryota"}:
        return domain
    return "unassigned"


def classify(reads_by_library: dict[str, list[str]], classifier: Path, jobs: int = 2) -> dict[str, dict[str, float]]:
    """Classify read samples with the SILVA classifier; return class fractions."""
    from qiime2 import Artifact
    from q2_types.feature_data import DNAFASTAFormat
    from q2_feature_classifier.classifier import classify_sklearn
    from sklearn.pipeline import Pipeline

    with tempfile.TemporaryDirectory(prefix="gmp_preflight_") as tmp:
        fasta = Path(tmp) / "reads.fasta"
        with fasta.open("w") as handle:
            for library, reads in reads_by_library.items():
                for index, sequence in enumerate(reads):
                    clean = "".join(base if base in "ACGT" else "N" for base in sequence.upper())
                    handle.write(f">{index}|{library}\n{clean}\n")
        pipeline = Artifact.load(str(classifier)).view(Pipeline)
        # Libraries in one batch differ in orientation (Ion reads come from both strands),
        # so each read is classified both ways and the more confident call kept.
        table = classify_sklearn(
            DNAFASTAFormat(str(fasta), mode="r"), pipeline, n_jobs=jobs, confidence=0.7, read_orientation="both"
        )
    counts: dict[str, dict[str, int]] = {library: {name: 0 for name in CLASSES} for library in reads_by_library}
    for feature_id, taxon in table["Taxon"].items():
        library = str(feature_id).split("|", 1)[1]
        counts[library][taxon_class(taxon)] += 1
    fractions = {}
    for library, values in counts.items():
        total = sum(values.values())
        fractions[library] = {name: (value / total if total else 0.0) for name, value in values.items()}
    return fractions


def _median(values: list[int]) -> float:
    return float(statistics.median(values)) if values else 0.0


def assess(libraries: list[dict], fractions: dict[str, dict[str, float]] | None) -> dict:
    """Turn measurements into per-library and per-pair findings.

    ``libraries`` items carry library_id, sample_id, role ("16s", "target" or
    "unknown"), median_length, total_reads and sampled reads.
    """
    findings: list[dict] = []
    by_role: dict[str, list[float]] = {}
    for item in libraries:
        if item["median_length"]:
            by_role.setdefault(item["role"], []).append(item["median_length"])
    role_median = {role: _median(values) for role, values in by_role.items()}

    for item in libraries:
        status, notes = "PASS", []
        library = item["library_id"]
        share = (fractions or {}).get(library)
        if share is not None:
            bacterial = share["bacteria"] + share["archaea"]
            item["bacterial_fraction"] = round(bacterial, 4)
            item["class_fractions"] = {name: round(value, 4) for name, value in share.items()}
            if item["role"] == "16s":
                if bacterial < FAIL_BACTERIAL:
                    status = "FAIL"
                    notes.append(f"only {bacterial:.0%} of sampled reads classify as bacterial 16S; this does not look like a 16S library")
                elif bacterial < PASS_BACTERIAL:
                    status = "WARN"
                    notes.append(f"only {bacterial:.0%} of sampled reads classify as bacterial 16S")
            elif item["role"] == "target" and bacterial >= TARGET_16S_LIKE:
                status = "WARN"
                notes.append(
                    f"{bacterial:.0%} of sampled reads classify as bacterial 16S, which is unusual for a Target library; "
                    "check that this barcode belongs to the Target pool"
                )
        if item["sampled_reads"] == 0:
            status = "FAIL"
            notes.append("no reads of usable length were found")
        elif item.get("total_reads") is not None and item["total_reads"] < LOW_DEPTH_READS:
            status = "FAIL" if status == "FAIL" else "WARN"
            notes.append(f"only {item['total_reads']} reads in the file")
        scores = item.get("quality_values") or []
        if 0 < len(scores) <= FLAT_QUALITY_MAX_VALUES:
            status = "FAIL" if status == "FAIL" else "WARN"
            notes.append(
                f"only {len(scores)} distinct quality score(s) ({', '.join(f'Q{v}' for v in scores)}), as in SRA 'Lite' "
                "downloads: DADA2 cannot learn error rates from this file, so choose Deblur or download the reads "
                "with their original quality scores")
        reference = role_median.get(item["role"], 0)
        if reference and item["median_length"] and item["median_length"] < reference * SHORT_LENGTH_RATIO:
            status = "FAIL" if status == "FAIL" else "WARN"
            notes.append(f"median read length {item['median_length']:.0f} bp is far below this pool's typical {reference:.0f} bp")
        item["status"] = status
        item["notes"] = notes

    pairs: dict[str, dict[str, dict]] = {}
    for item in libraries:
        if item["role"] in {"16s", "target"}:
            pairs.setdefault(item["sample_id"], {})[item["role"]] = item
    for sample_id, pair in sorted(pairs.items()):
        sixteen, target = pair.get("16s"), pair.get("target")
        if not sixteen or not target:
            continue
        s_value, t_value = sixteen.get("bacterial_fraction"), target.get("bacterial_fraction")
        if s_value is None or t_value is None:
            continue
        if t_value >= TARGET_16S_LIKE and s_value < PASS_BACTERIAL and t_value - s_value >= 0.3:
            findings.append({
                "sample_id": sample_id, "status": "FAIL", "kind": "swapped_pair",
                "message": (
                    f"{sample_id}: the Target library ({target['library_id']}) looks like 16S ({t_value:.0%} bacterial) "
                    f"and the 16S library ({sixteen['library_id']}) does not ({s_value:.0%}). The two barcodes are probably swapped."
                ),
            })
        elif s_value < FAIL_BACTERIAL and t_value < FAIL_BACTERIAL:
            findings.append({
                "sample_id": sample_id, "status": "FAIL", "kind": "no_16s_in_pair",
                "message": (
                    f"{sample_id}: neither library contains recognisable bacterial 16S "
                    f"(16S {s_value:.0%}, Target {t_value:.0%}). Confirm the barcode-to-sample sheet and assay chemistry."
                ),
            })

    statuses = [item["status"] for item in libraries] + [finding["status"] for finding in findings]
    overall = "FAIL" if "FAIL" in statuses else "WARN" if "WARN" in statuses else "PASS"
    return {
        "status": overall,
        "identity_checked": fractions is not None,
        "libraries": libraries,
        "pair_findings": findings,
        "counts": {name: statuses.count(name) for name in ("PASS", "WARN", "FAIL")},
        "thresholds": {
            "pass_bacterial_fraction": PASS_BACTERIAL, "fail_bacterial_fraction": FAIL_BACTERIAL,
            "target_16s_like_fraction": TARGET_16S_LIKE, "low_depth_reads": LOW_DEPTH_READS,
        },
    }


def write_progress(path: Path | None, data: dict) -> None:
    if not path:
        return
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(data, indent=2), encoding="utf-8")
    os.replace(temporary, path)


def run(entries: list[dict], classifier: Path | None, reads: int, jobs: int, output: Path | None) -> dict:
    started = time.time()
    progress = {"state": "sampling", "done": 0, "total": len(entries), "started": started}
    write_progress(output, progress)
    libraries, reads_by_library = [], {}
    for index, entry in enumerate(entries):
        path = Path(entry["path"])
        record = {
            "library_id": entry["library_id"], "sample_id": entry.get("sample_id", entry["library_id"]),
            "role": entry.get("role", "unknown"), "path": str(path),
        }
        try:
            sample = sample_library(path, reads)
            record.update({
                "sampled_reads": len(sample["reads"]), "median_length": _median(sample["lengths"]),
                "total_reads": sample["total_reads"],
            })
            if sample["reads"]:
                reads_by_library[entry["library_id"]] = sample["reads"]
            if not is_bam(path):
                with open_text(path) as handle:
                    is_fastq = handle.read(1) == "@"
                if is_fastq:
                    record["quality_values"] = quality_values(path)
        except (OSError, ValueError, EOFError) as exc:
            record.update({"sampled_reads": 0, "median_length": 0.0, "total_reads": None, "error": str(exc)})
        libraries.append(record)
        progress.update(done=index + 1)
        write_progress(output, progress)

    fractions = None
    classifier_note = ""
    if classifier and classifier.is_file() and reads_by_library:
        progress.update(state="classifying")
        write_progress(output, progress)
        try:
            fractions = classify(reads_by_library, classifier, jobs)
        except ImportError:
            classifier_note = "QIIME 2 is not available, so read identity was not checked."
    elif not classifier or not classifier.is_file():
        classifier_note = "No SILVA classifier is configured, so read identity was not checked."

    result = assess(libraries, fractions)
    result.update({
        "state": "complete", "reads_per_library": reads, "seconds": round(time.time() - started, 1),
        "classifier": str(classifier) if classifier else "", "note": classifier_note,
    })
    write_progress(output, result)
    return result


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--libraries", type=Path, required=True,
                        help="JSON list of {library_id, sample_id, role, path}")
    parser.add_argument("--classifier", type=Path)
    parser.add_argument("--reads", type=int, default=DEFAULT_READS)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    entries = json.loads(args.libraries.read_text(encoding="utf-8"))
    result = run(entries, args.classifier, args.reads, args.jobs, args.output)
    print(json.dumps({key: result[key] for key in ("status", "counts", "seconds", "identity_checked")}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
