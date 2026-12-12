"""16S primer sites across V1-V9: catalogue, region naming and trimmed-primer evidence.

Two kinds of evidence are scored from sampled read starts:

* primer present - the catalogued primer itself is found near the read start;
* primer already trimmed - the read starts with the conserved 16S sequence that
  lies immediately next to a catalogued primer site (the primer was removed).

The second needs to know what sequence lies next to each primer site. That is
learnt once from a public 16S reference alignment (``python3 studio/primer_sites.py
build <reference.fasta>``) and stored in ``primer_sites.json`` as short "anchor"
k-mers: the most frequent k bases immediately 3' of each primer in the read's
direction. Only these short consensus motifs and their frequencies are stored,
together with the reference's name and checksum.

Positions use E. coli 16S numbering as in the primer names; variable regions
follow Chakravorty et al. 2007 (J Microbiol Methods 69:330-339).
"""

from __future__ import annotations

import collections
import hashlib
import json
import re
import sys
from pathlib import Path
from typing import Any, Iterable

IUPAC = {
    "A": "A", "C": "C", "G": "G", "T": "T", "M": "[AC]", "R": "[AG]",
    "W": "[AT]", "S": "[CG]", "Y": "[CT]", "K": "[GT]", "V": "[ACG]",
    "H": "[ACT]", "D": "[AGT]", "B": "[CGT]", "N": "[ACGT]",
}
COMPLEMENT = str.maketrans("ACGTMRWSYKVHDBN", "TGCAKYWSRMBDHVN")

# Widely used 16S primers. position = E. coli position the name refers to.
PRIMER_CATALOGUE: list[dict[str, Any]] = [
    {"name": "27F", "sequence": "AGAGTTTGATCMTGGCTCAG", "direction": "forward", "position": 27},
    {"name": "338F", "sequence": "ACTCCTACGGGAGGCAGCAG", "direction": "forward", "position": 338},
    {"name": "341F", "sequence": "CCTACGGGNGGCWGCAG", "direction": "forward", "position": 341},
    {"name": "515F", "sequence": "GTGYCAGCMGCCGCGGTAA", "direction": "forward", "position": 515},
    {"name": "784F", "sequence": "AGGATTAGATACCCTGGTA", "direction": "forward", "position": 784},
    {"name": "799F", "sequence": "AACMGGATTAGATACCCKG", "direction": "forward", "position": 799},
    {"name": "939F", "sequence": "GAATTGACGGGGGCCCGCACAAG", "direction": "forward", "position": 939},
    {"name": "967F", "sequence": "CAACGCGAAGAACCTTACC", "direction": "forward", "position": 967},
    {"name": "1115F", "sequence": "CAACGAGCGCAACCCT", "direction": "forward", "position": 1115},
    {"name": "338R", "sequence": "GCTGCCTCCCGTAGGAGT", "direction": "reverse", "position": 338},
    {"name": "534R", "sequence": "ATTACCGCGGCTGCTGG", "direction": "reverse", "position": 534},
    {"name": "785R", "sequence": "GACTACHVGGGTATCTAATCC", "direction": "reverse", "position": 785},
    {"name": "806R", "sequence": "GGACTACHVGGGTWTCTAAT", "direction": "reverse", "position": 806},
    {"name": "926R", "sequence": "CCGYCAATTYMTTTRAGTTT", "direction": "reverse", "position": 926},
    {"name": "1061R", "sequence": "CRRCACGAGCTGACGAC", "direction": "reverse", "position": 1061},
    {"name": "1193R", "sequence": "ACGTCATCCCCACCTTCC", "direction": "reverse", "position": 1193},
    {"name": "1391R", "sequence": "GACGGGCGGTGWGTRCA", "direction": "reverse", "position": 1391},
    {"name": "1492R", "sequence": "TACGGYTACCTTGTTACGACTT", "direction": "reverse", "position": 1492},
]

# E. coli boundaries of the nine hypervariable regions (Chakravorty et al. 2007).
VARIABLE_REGIONS = [
    ("V1", 69, 99), ("V2", 137, 242), ("V3", 433, 497), ("V4", 576, 682), ("V5", 822, 879),
    ("V6", 986, 1043), ("V7", 1117, 1173), ("V8", 1243, 1294), ("V9", 1435, 1465),
]

ANCHOR_LENGTH = 12
SITES_FILE = Path(__file__).with_name("primer_sites.json")


def revcomp(sequence: str) -> str:
    return sequence.upper().translate(COMPLEMENT)[::-1]


def primer_regex(sequence: str) -> re.Pattern[str]:
    return re.compile("".join(IUPAC[base] for base in sequence.upper()))


def amplicon_region(forward_position: int | None, reverse_position: int | None) -> str:
    """Name the variable regions between two primer positions, e.g. 'V1-V2' or 'V4'."""
    if forward_position is None and reverse_position is None:
        return ""
    start = forward_position if forward_position is not None else 0
    end = reverse_position if reverse_position is not None else 1600
    covered = [name for name, low, high in VARIABLE_REGIONS if low >= start and high <= end]
    if not covered:
        covered = [name for name, low, high in VARIABLE_REGIONS if low < end and high > start]
    if not covered:
        return ""
    if reverse_position is None:
        return f"from {covered[0]}"
    if forward_position is None:
        return f"up to {covered[-1]}"
    return covered[0] if len(covered) == 1 else f"{covered[0]}-{covered[-1]}"


# ---------------------------------------------------------------- building

def _fasta_records(path: Path) -> Iterable[str]:
    current: list[str] = []
    with path.open("r", encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if line.startswith(">"):
                if current:
                    yield "".join(current)
                current = []
            else:
                current.append(line.strip())
    if current:
        yield "".join(current)


def build_sites(reference: Path, every: int = 1, top: int = 60, coverage: float = 0.95) -> dict[str, Any]:
    """Learn anchor k-mers next to each catalogued primer site from a 16S reference."""
    patterns = {}
    for primer in PRIMER_CATALOGUE:
        site = primer["sequence"] if primer["direction"] == "forward" else revcomp(primer["sequence"])
        patterns[primer["name"]] = primer_regex(site)
    counts = {primer["name"]: collections.Counter() for primer in PRIMER_CATALOGUE}
    found = collections.Counter()
    sequences = 0
    for index, record in enumerate(_fasta_records(reference)):
        if index % every:
            continue
        sequence = re.sub(r"[^ACGTN]", "", record.upper().replace("U", "T"))
        if len(sequence) < 1200:
            continue  # partial sequences cannot show every site
        sequences += 1
        for primer in PRIMER_CATALOGUE:
            match = patterns[primer["name"]].search(sequence)
            if not match:
                continue
            if primer["direction"] == "forward":
                anchor = sequence[match.end(): match.end() + ANCHOR_LENGTH]
            else:
                anchor = revcomp(sequence[max(0, match.start() - ANCHOR_LENGTH): match.start()])
            if len(anchor) == ANCHOR_LENGTH and "N" not in anchor:
                found[primer["name"]] += 1
                counts[primer["name"]][anchor] += 1
    sites = []
    for primer in PRIMER_CATALOGUE:
        total = found[primer["name"]]
        kept, cumulative = [], 0
        for anchor, count in counts[primer["name"]].most_common(top):
            kept.append([anchor, round(count / total, 5)])
            cumulative += count
            if cumulative / total >= coverage:
                break
        sites.append({
            **primer, "reference_sequences_with_site": total,
            "site_frequency": round(total / sequences, 4) if sequences else 0.0,
            "anchor_coverage": round(cumulative / total, 4) if total else 0.0,
            "anchors": kept,
        })
    digest = hashlib.sha256()
    with reference.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return {
        "anchor_length": ANCHOR_LENGTH,
        "reference": {"file": reference.name, "sha256": digest.hexdigest(), "sequences_used": sequences,
                      "sampling": f"every {every} sequence(s), length >= 1200"},
        "sites": sites,
    }


# ---------------------------------------------------------------- scoring

_SITES: dict[str, Any] | None = None


def load_sites() -> dict[str, Any]:
    global _SITES
    if _SITES is None:
        _SITES = json.loads(SITES_FILE.read_text(encoding="utf-8")) if SITES_FILE.is_file() else {"sites": []}
    return _SITES


def _within_one(a: str, b: str) -> bool:
    return len(a) == len(b) and sum(x != y for x, y in zip(a, b)) <= 1


def score_trimmed_sites(reads: list[str], direction: str, max_offset: int = 2) -> list[dict[str, Any]]:
    """Fraction of reads that start (within max_offset bases) with the anchor of each primer site."""
    data = load_sites()
    k = int(data.get("anchor_length", ANCHOR_LENGTH))
    if not reads:
        return []
    starts = [read[: k + max_offset].upper() for read in reads]
    results = []
    for site in data.get("sites", []):
        if site["direction"] != direction or not site.get("anchors"):
            continue
        anchors = [anchor for anchor, _ in site["anchors"]]
        exact = set(anchors)
        hits = 0
        for start in starts:
            windows = [start[offset: offset + k] for offset in range(max_offset + 1)]
            if any(window in exact for window in windows) or any(
                _within_one(window, anchor) for window in windows[:1] for anchor in anchors
            ):
                hits += 1
        results.append({"name": site["name"], "sequence": site["sequence"], "position": site["position"],
                        "hits": hits, "reads": len(reads), "confidence": hits / len(reads)})
    return sorted(results, key=lambda item: item["confidence"], reverse=True)


def score_present_primers(reads: list[str], direction: str, window: int = 40) -> list[dict[str, Any]]:
    """Fraction of reads that contain the catalogued primer near the read start."""
    if not reads:
        return []
    scored = []
    for primer in PRIMER_CATALOGUE:
        if primer["direction"] != direction:
            continue
        pattern = primer_regex(primer["sequence"])
        matches = [pattern.search(read[:window].upper()) for read in reads]
        offsets = [match.start() for match in matches if match]
        hits = len(offsets)
        mean_offset = sum(offsets) / hits if hits else float(window)
        scored.append({**primer, "region": amplicon_region(primer["position"], None) if direction == "forward"
                       else amplicon_region(None, primer["position"]),
                       "hits": hits, "reads": len(reads), "confidence": hits / len(reads),
                       "mean_start_offset": mean_offset,
                       # Prefer a true read-start primer over a shorter nested catalogue motif.
                       "score": hits / len(reads) - min(mean_offset, 10.0) * 0.01})
    return sorted(scored, key=lambda item: (item["score"], len(item["sequence"])), reverse=True)


if __name__ == "__main__":
    if len(sys.argv) < 3 or sys.argv[1] != "build":
        sys.exit("usage: primer_sites.py build <16S reference FASTA (aligned or not)> [every-Nth]")
    result = build_sites(Path(sys.argv[2]), every=int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    SITES_FILE.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    for site in result["sites"]:
        print(f"{site['name']:6s} site in {site['site_frequency']:.1%} of references; "
              f"{len(site['anchors'])} anchors cover {site['anchor_coverage']:.1%}")
