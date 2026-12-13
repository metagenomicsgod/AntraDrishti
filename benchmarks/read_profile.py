#!/usr/bin/env python3
"""Read-quality profile of a paired-end mock dataset, to support choosing DADA2 truncation lengths.

Samples the first N read pairs and reports, per position, the median and lower-quartile quality
for R1 and R2; the number of distinct quality values; read lengths; whether the V4 primers
(515F/806R, with IUPAC codes) are still at the read starts; and, for each candidate truncation
pair, the overlap left for merging. The suggested lengths follow nf-core/ampliseq's default
quality rule (truncate where the median quality first drops below 25) and are only a suggestion:
the chosen values are recorded in benchmarks/settings.tsv.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import statistics
import sys
from pathlib import Path

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
         "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "[ACGT]"}
PRIMERS = {"515F": "GTGYCAGCMGCCGCGGTAA", "806R": "GGACTACNVGGGTWTCTAAT"}
AMPLICON_WITHOUT_PRIMERS = 253   # V4 515F-806R, typical
MIN_OVERLAP = 12                 # DADA2 mergePairs default


def primer_regex(primer: str) -> re.Pattern:
    return re.compile("".join(IUPAC[base] for base in primer))


def sample(path: Path, pairs: int) -> tuple[list[str], list[str]]:
    seqs, quals = [], []
    with gzip.open(path, "rt") as handle:
        for index, line in enumerate(handle):
            if index % 4 == 1:
                seqs.append(line.strip())
            elif index % 4 == 3:
                quals.append(line.strip())
                if len(quals) >= pairs:
                    break
    return seqs, quals


def profile(seqs: list[str], quals: list[str]) -> dict:
    length = max(len(q) for q in quals)
    medians, lower = [], []
    for pos in range(length):
        values = sorted(ord(q[pos]) - 33 for q in quals if len(q) > pos)
        medians.append(statistics.median(values))
        lower.append(values[len(values) // 4])
    distinct = sorted({ord(c) - 33 for q in quals for c in q})
    lengths = sorted(len(s) for s in seqs)
    return {"reads": len(seqs), "max_length": length, "median_length": lengths[len(lengths) // 2],
            "distinct_quality_values": len(distinct), "quality_values": distinct,
            "median_quality": medians, "lower_quartile_quality": lower}


def suggest(prof: dict, qmin: int = 25) -> int:
    cut = prof["max_length"]
    for pos, value in enumerate(prof["median_quality"]):
        if value < qmin:
            cut = pos
            break
    return cut


def primer_rate(seqs: list[str], primer: str) -> float:
    pattern = primer_regex(primer)
    window = len(primer) + 4
    return sum(1 for s in seqs if pattern.search(s[:window])) / len(seqs) if seqs else 0.0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--forward", required=True)
    parser.add_argument("--reverse", required=True)
    parser.add_argument("--pairs", type=int, default=20000)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    f_seqs, f_quals = sample(Path(args.forward), args.pairs)
    r_seqs, r_quals = sample(Path(args.reverse), args.pairs)
    forward, reverse = profile(f_seqs, f_quals), profile(r_seqs, r_quals)
    primers = {"515F_on_R1": round(primer_rate(f_seqs, PRIMERS["515F"]), 4),
               "806R_on_R2": round(primer_rate(r_seqs, PRIMERS["806R"]), 4)}
    primers_present = primers["515F_on_R1"] > 0.5 and primers["806R_on_R2"] > 0.5
    trim_f = len(PRIMERS["515F"]) if primers_present else 0
    trim_r = len(PRIMERS["806R"]) if primers_present else 0
    tf, tr = suggest(forward), suggest(reverse)
    overlap = (tf - trim_f) + (tr - trim_r) - AMPLICON_WITHOUT_PRIMERS
    result = {"forward": forward, "reverse": reverse, "primers": primers, "primers_present": primers_present,
              "suggested": {"trunc_len_f": tf, "trunc_len_r": tr, "rule": "median quality >= 25 (nf-core/ampliseq default)",
                            "expected_overlap_bp": overlap, "min_overlap_bp": MIN_OVERLAP,
                            "overlap_ok": overlap >= MIN_OVERLAP}}
    Path(args.output).write_text(json.dumps(result, indent=1), encoding="utf-8")
    for label, prof in (("R1", forward), ("R2", reverse)):
        m = prof["median_quality"]
        marks = ", ".join(f"{p + 1}:{m[p]:.0f}" for p in range(0, len(m), 25)) + f", {len(m)}:{m[-1]:.0f}"
        print(f"  {label}: {prof['reads']} reads, length {prof['median_length']}, "
              f"{prof['distinct_quality_values']} quality values; median Q by position {marks}")
    print(f"  primers on reads: {primers}  -> present: {primers_present}")
    s = result["suggested"]
    print(f"  suggested truncation R1 {s['trunc_len_f']}, R2 {s['trunc_len_r']}; overlap {s['expected_overlap_bp']} bp "
          f"({'OK' if s['overlap_ok'] else 'TOO SHORT'})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
