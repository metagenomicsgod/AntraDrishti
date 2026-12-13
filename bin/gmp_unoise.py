#!/usr/bin/env python3
"""UNOISE3 denoising with vsearch for QIIME 2 FASTQ manifests.

Follows the UNOISE3 workflow (Edgar 2016, bioRxiv 081257) as implemented in vsearch:

1. merge read pairs (paired-end manifests only);
2. quality-filter by maximum expected errors and dereplicate;
3. denoise with ``--cluster_unoise`` (abundance threshold ``--minsize``, ``--unoise_alpha``);
4. remove chimeras with ``--uchime3_denovo``;
5. map every merged read (not only the filtered ones) back to the variants at 97 % identity
   to count reads per sample.

Variant IDs are the MD5 digest of the upper-case sequence, the convention QIIME 2 uses for
DADA2 features. Outputs: ``feature_table.tsv`` (classic OTU-table text, convertible to BIOM),
``rep_seqs.fasta``, ``unoise_stats.tsv`` and ``unoise_summary.json``.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import subprocess
from pathlib import Path


def read_manifest(path: Path) -> list[list[str]]:
    if not path.is_file() or path.stat().st_size == 0:
        return []
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    return [[cell.strip() for cell in row] for row in rows[1:] if row and row[0].strip()]


def fastq_records(path: Path):
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            sequence = handle.readline().strip()
            handle.readline()
            handle.readline()
            yield sequence


def fasta_records(path: Path):
    name, chunks = None, []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name, chunks = line[1:], []
            elif line:
                chunks.append(line)
    if name is not None:
        yield name, "".join(chunks)


def vsearch(binary: str, *args: str) -> None:
    subprocess.run([binary, *args, "--quiet"], check=True)


def write_labelled_fasta(sequences, sample: str, handle) -> int:
    count = 0
    for sequence in sequences:
        if sequence:
            count += 1
            handle.write(f">{sample}.{count};sample={sample};\n{sequence}\n")
    return count


def run(args: argparse.Namespace) -> dict:
    work = Path(args.output_dir)
    work.mkdir(parents=True, exist_ok=True)
    qiime_dir = Path(args.qiime_dir)
    paired = read_manifest(qiime_dir / "paired_end_manifest.tsv")
    single = read_manifest(qiime_dir / "single_end_manifest.tsv")
    if not paired and not single:
        raise SystemExit("UNOISE3: no samples in the QIIME 2 manifests")
    threads = str(args.threads)
    stats: dict[str, dict[str, int]] = {}
    all_reads = work / "all_reads.fasta"
    filtered = work / "filtered_reads.fasta"
    with all_reads.open("w", encoding="utf-8") as all_handle, filtered.open("w", encoding="utf-8") as filtered_handle:
        for sample, *files in paired + single:
            sample_dir = work / "samples" / hashlib.md5(sample.encode("utf-8")).hexdigest()[:12]
            sample_dir.mkdir(parents=True, exist_ok=True)
            reads = Path(files[0])
            input_reads = sum(1 for _ in fastq_records(reads))
            if len(files) > 1 and files[1]:
                merged = sample_dir / "merged.fastq"
                vsearch(args.vsearch, "--fastq_mergepairs", files[0], "--reverse", files[1],
                        "--fastqout", str(merged), "--threads", threads)
                reads = merged
            sample_filtered = sample_dir / "filtered.fasta"
            vsearch(args.vsearch, "--fastq_filter", str(reads), "--fastq_maxee", str(args.maxee),
                    "--fastq_maxns", "0", "--fastaout", str(sample_filtered))
            merged_count = write_labelled_fasta(fastq_records(reads), sample, all_handle)
            filtered_count = write_labelled_fasta((s for _, s in fasta_records(sample_filtered)), sample,
                                                  filtered_handle)
            stats[sample] = {"input_reads": input_reads, "merged_reads": merged_count,
                             "filtered_reads": filtered_count, "mapped_reads": 0}

    uniques = work / "uniques.fasta"
    denoised = work / "denoised.fasta"
    nonchimeric = work / "nonchimeric.fasta"
    vsearch(args.vsearch, "--derep_fulllength", str(filtered), "--sizeout", "--output", str(uniques))
    vsearch(args.vsearch, "--cluster_unoise", str(uniques), "--sizein", "--sizeout",
            "--minsize", str(args.minsize), "--unoise_alpha", str(args.alpha),
            "--centroids", str(denoised), "--threads", threads)
    if not denoised.is_file() or denoised.stat().st_size == 0:
        raise SystemExit(
            f"UNOISE3 found no sequence variants: no unique read reached --unoise_minsize {args.minsize} "
            "after quality filtering. Check read depth and quality, or lower --unoise_minsize.")
    vsearch(args.vsearch, "--uchime3_denovo", str(denoised), "--sizein", "--nonchimeras", str(nonchimeric))

    rep_seqs = Path(args.output_dir) / "rep_seqs.fasta"
    variants = 0
    with rep_seqs.open("w", encoding="utf-8") as handle:
        for _, sequence in fasta_records(nonchimeric):
            sequence = sequence.upper()
            handle.write(f">{hashlib.md5(sequence.encode('ascii')).hexdigest()}\n{sequence}\n")
            variants += 1
    if variants == 0:
        raise SystemExit("UNOISE3: every denoised variant was flagged as chimeric; no variants remain.")

    raw_table = work / "otutab_raw.tsv"
    vsearch(args.vsearch, "--usearch_global", str(all_reads), "--db", str(rep_seqs), "--id", "0.97",
            "--strand", "plus", "--otutabout", str(raw_table), "--threads", threads)

    # Keep every sample as a column, including any whose reads all failed to map.
    counts: dict[str, dict[str, int]] = {}
    with raw_table.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t"))
    header = rows[0][1:] if rows else []
    for row in rows[1:]:
        counts[row[0]] = {sample: int(float(value)) for sample, value in zip(header, row[1:])}
    samples = list(stats)
    # Keep the sequences and the table in step: drop variants no read mapped to.
    kept = [(name, sequence) for name, sequence in fasta_records(rep_seqs) if name in counts]
    with rep_seqs.open("w", encoding="utf-8") as handle:
        handle.writelines(f">{name}\n{sequence}\n" for name, sequence in kept)
    variants = len(kept)
    if variants == 0:
        raise SystemExit("UNOISE3: no reads mapped to the denoised variants at 97 % identity.")
    table = Path(args.output_dir) / "feature_table.tsv"
    with table.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["#OTU ID", *samples])
        for feature, by_sample in counts.items():
            writer.writerow([feature, *[by_sample.get(sample, 0) for sample in samples]])
            for sample in samples:
                stats[sample]["mapped_reads"] += by_sample.get(sample, 0)

    with (Path(args.output_dir) / "unoise_stats.tsv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["sample-id", "input_reads", "merged_reads", "filtered_reads", "mapped_reads"])
        for sample in samples:
            s = stats[sample]
            writer.writerow([sample, s["input_reads"], s["merged_reads"], s["filtered_reads"], s["mapped_reads"]])
    summary = {
        "method": "UNOISE3 (vsearch --cluster_unoise + --uchime3_denovo)",
        "parameters": {"fastq_maxee": args.maxee, "minsize": args.minsize, "unoise_alpha": args.alpha,
                       "map_identity": 0.97},
        "samples": len(samples),
        "paired_samples": len(paired),
        "single_samples": len(single),
        "variants": variants,
        "samples_without_mapped_reads": [s for s in samples if stats[s]["mapped_reads"] == 0],
    }
    (Path(args.output_dir) / "unoise_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    return summary


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--qiime-dir", required=True, help="folder with the QIIME 2 FASTQ manifests")
    parser.add_argument("--output-dir", required=True)
    parser.add_argument("--vsearch", default="vsearch")
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--maxee", type=float, default=1.0)
    parser.add_argument("--minsize", type=int, default=8)
    parser.add_argument("--alpha", type=float, default=2.0)
    args = parser.parse_args()
    print(json.dumps(run(args), indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
