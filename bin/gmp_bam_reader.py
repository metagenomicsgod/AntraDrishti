#!/usr/bin/env python3
"""Read read sequences from a BAM file using only the Python standard library.

Ion Torrent servers often export unaligned BAM files instead of FASTQ.  The
pipeline converts them with samtools, but the Studio pre-run checks (primer
detection and the read-identity check) only need the first few thousand read
sequences, so they read BAM directly here.  BAM is BGZF, a series of standard
gzip members, which :mod:`gzip` decompresses transparently.

Reads flagged as reverse-strand (0x10) are stored reverse-complemented in BAM;
they are returned in their original sequencing orientation.  Secondary and
supplementary alignments are skipped so each read is counted once.
"""

from __future__ import annotations

import gzip
import struct
from pathlib import Path
from typing import Iterator

_BASES = "=ACMGRSVTWYHKDBN"
_COMPLEMENT = str.maketrans("ACGTRYKMBDHVNacgtrykmbdhvn", "TGCAYRMKVHDBNtgcayrmkvhdbn")
_SKIP_FLAGS = 0x100 | 0x800  # secondary, supplementary


def is_bam(path: str | Path) -> bool:
    """True when the file is BGZF-compressed and starts with the BAM magic."""
    try:
        with gzip.open(path, "rb") as handle:
            return handle.read(4) == b"BAM\x01"
    except (OSError, EOFError):
        return False


def _read_exact(handle, size: int) -> bytes:
    data = handle.read(size)
    if len(data) != size:
        raise EOFError
    return data


def iter_bam_sequences(path: str | Path) -> Iterator[str]:
    """Yield the read sequence of every primary record in a BAM file."""
    with gzip.open(path, "rb") as handle:
        if handle.read(4) != b"BAM\x01":
            raise ValueError(f"{path} is not a BAM file")
        (header_length,) = struct.unpack("<i", _read_exact(handle, 4))
        _read_exact(handle, header_length)
        (references,) = struct.unpack("<i", _read_exact(handle, 4))
        for _ in range(references):
            (name_length,) = struct.unpack("<i", _read_exact(handle, 4))
            _read_exact(handle, name_length + 4)
        while True:
            block = handle.read(4)
            if len(block) < 4:
                return
            (block_size,) = struct.unpack("<i", block)
            record = _read_exact(handle, block_size)
            name_length = record[8]
            cigar_ops, flag, sequence_length = struct.unpack_from("<HHi", record, 12)
            if flag & _SKIP_FLAGS:
                continue
            start = 32 + name_length + 4 * cigar_ops
            packed = record[start:start + (sequence_length + 1) // 2]
            bases = []
            for byte in packed:
                bases.append(_BASES[byte >> 4])
                bases.append(_BASES[byte & 0x0F])
            sequence = "".join(bases[:sequence_length])
            if flag & 0x10:
                sequence = sequence.translate(_COMPLEMENT)[::-1]
            yield sequence


def sample_bam_sequences(path: str | Path, reads: int, seed: int = 7) -> tuple[list[str], int]:
    """Reservoir-sample ``reads`` sequences evenly from the whole BAM.

    Coordinate-sorted BAM files list reads genome by genome, so the first reads
    are not representative of the library.  Returns the sample and the total
    number of primary reads.
    """
    import random
    rng = random.Random(seed)
    sample: list[str] = []
    total = 0
    for sequence in iter_bam_sequences(path):
        total += 1
        if len(sample) < reads:
            sample.append(sequence)
        else:
            slot = rng.randrange(total)
            if slot < reads:
                sample[slot] = sequence
    return sample, total


def read_bam_sequences(path: str | Path, limit: int = 5000) -> list[str]:
    sequences = []
    for sequence in iter_bam_sequences(path):
        sequences.append(sequence)
        if len(sequences) >= limit:
            break
    return sequences
