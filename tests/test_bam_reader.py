import gzip
import struct
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from gmp_bam_reader import is_bam, read_bam_sequences, sample_bam_sequences  # noqa: E402

_CODES = {base: index for index, base in enumerate("=ACMGRSVTWYHKDBN")}


def _record(name: str, sequence: str, flag: int = 4) -> bytes:
    packed = bytearray()
    padded = sequence + ("=" if len(sequence) % 2 else "")
    for first, second in zip(padded[0::2], padded[1::2]):
        packed.append(_CODES[first] << 4 | _CODES[second])
    read_name = name.encode() + b"\0"
    body = struct.pack("<iiBBHHHiiii", -1, -1, len(read_name), 0, 4680, 0, flag, len(sequence), -1, -1, 0)
    body += read_name + bytes(packed) + bytes([0xFF] * len(sequence))
    return struct.pack("<i", len(body)) + body


def write_bam(path: Path, reads: list[tuple[str, str, int]]) -> None:
    header = b"@HD\tVN:1.6\tSO:unsorted\n"
    data = b"BAM\x01" + struct.pack("<i", len(header)) + header
    data += struct.pack("<i", 1) + struct.pack("<i", 4) + b"chr\0" + struct.pack("<i", 1000)
    for name, sequence, flag in reads:
        data += _record(name, sequence, flag)
    with gzip.open(path, "wb") as handle:
        handle.write(data)


class BamReaderTests(unittest.TestCase):
    def test_reads_sequences_in_sequencing_orientation_and_skips_secondary(self):
        with tempfile.TemporaryDirectory() as tmp:
            bam = Path(tmp) / "IonCode_0133.bam"
            write_bam(bam, [
                ("r1", "ACGTACGTN", 4),          # unmapped, odd length
                ("r2", "AACCGG", 0x10),          # stored reverse-complemented
                ("r2s", "TTTTTT", 0x100),        # secondary copy: skipped
                ("r3", "GATTACA", 0x800 | 0x10),  # supplementary: skipped
            ])
            self.assertTrue(is_bam(bam))
            self.assertEqual(read_bam_sequences(bam), ["ACGTACGTN", "CCGGTT"])
            self.assertEqual(read_bam_sequences(bam, limit=1), ["ACGTACGTN"])

    def test_sampling_covers_the_whole_file_and_counts_reads(self):
        with tempfile.TemporaryDirectory() as tmp:
            bam = Path(tmp) / "sorted.bam"
            write_bam(bam, [(f"r{i}", "A" * 20 if i < 500 else "C" * 20, 4) for i in range(1000)])
            sample, total = sample_bam_sequences(bam, 100)
            self.assertEqual(total, 1000)
            self.assertEqual(len(sample), 100)
            # A first-N read would only see the "A" block; an even sample sees both.
            self.assertTrue(any(seq.startswith("C") for seq in sample))
            self.assertTrue(any(seq.startswith("A") for seq in sample))

    def test_fastq_is_not_mistaken_for_bam(self):
        with tempfile.TemporaryDirectory() as tmp:
            fastq = Path(tmp) / "reads.fastq.gz"
            with gzip.open(fastq, "wt") as handle:
                handle.write("@r1\nACGT\n+\nIIII\n")
            self.assertFalse(is_bam(fastq))


if __name__ == "__main__":
    unittest.main()
