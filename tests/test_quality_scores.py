import gzip
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import gmp_input  # noqa: E402
import gmp_preflight  # noqa: E402

SEQ = "TACGGAGGGTGCAAGCGTTAATCGGAATTACTGGGCGTAAAGCGCACGCAGGCGGTTTGTTAAGTCAGATGTGAAATCCCCGGGCTCAACCTGGGAACTGCATCTGATACTGGCAAGC"


def write_fastq(path: Path, quality_chars: str, records: int = 50) -> None:
    lines = []
    for index in range(records):
        quality = "".join(quality_chars[(index + i) % len(quality_chars)] for i in range(len(SEQ)))
        lines += [f"@read{index}", SEQ, "+", quality]
    data = ("\n".join(lines) + "\n").encode()
    if path.suffix == ".gz":
        path.write_bytes(gzip.compress(data))
    else:
        path.write_bytes(data)


def write_samplesheet(folder: Path, r1: Path, r2: Path) -> Path:
    sheet = folder / "samplesheet.csv"
    header = ",".join(gmp_input.COMMON_COLUMNS)
    values = {column: "" for column in gmp_input.COMMON_COLUMNS}
    values.update({"sample_id": "S1", "library_id": "S1_16S", "analysis_mode": "generic_16s", "marker_type": "16s",
                   "read_type": "short", "layout": "paired", "platform": "illumina", "control_type": "sample",
                   "primer_status": "already_trimmed", "r1": str(r1), "r2": str(r2)})
    sheet.write_text(header + "\n" + ",".join(values[c] for c in gmp_input.COMMON_COLUMNS) + "\n", encoding="utf-8")
    return sheet


def validate(folder: Path, quality_chars: str, denoiser: str) -> tuple[int, dict, list[str]]:
    r1, r2 = folder / "S1_R1.fastq.gz", folder / "S1_R2.fastq.gz"
    write_fastq(r1, quality_chars)
    write_fastq(r2, quality_chars)
    sheet = write_samplesheet(folder, r1, r2)
    out = folder / f"out_{denoiser}"
    args = gmp_input.parser().parse_args(["validate", "--samplesheet", str(sheet), "--output-dir", str(out),
                                          "--denoiser", denoiser])
    code = gmp_input.command_validate(args)
    summary = json.loads((out / "validation_summary.json").read_text())
    issues = (out / "validation_issues.tsv").read_text().splitlines()[1:]
    return code, summary, issues


SRA_LITE = "?$"           # Q30 and Q3 only
NOVASEQ = "#-8F"          # Q2, Q12, Q23, Q37
FULL = "".join(chr(33 + q) for q in range(2, 41))


class QualityValuesTest(unittest.TestCase):
    def test_reads_distinct_scores_from_gzip_and_plain(self):
        with tempfile.TemporaryDirectory() as directory:
            gz, plain = Path(directory) / "a.fastq.gz", Path(directory) / "b.fq"
            write_fastq(gz, SRA_LITE)
            write_fastq(plain, NOVASEQ)
            self.assertEqual(gmp_input.quality_values(gz), [3, 30])
            self.assertEqual(gmp_input.quality_values(plain), [2, 12, 23, 37])


class ValidationTest(unittest.TestCase):
    def test_flat_scores_stop_dada2(self):
        with tempfile.TemporaryDirectory() as directory:
            code, summary, issues = validate(Path(directory), SRA_LITE, "dada2")
            self.assertEqual(code, 1)
            self.assertEqual(summary["status"], "FAIL")
            self.assertTrue(any("ERROR" in line and "Deblur" in line and "Q3, Q30" in line for line in issues))

    def test_flat_scores_allowed_for_deblur(self):
        with tempfile.TemporaryDirectory() as directory:
            code, summary, issues = validate(Path(directory), SRA_LITE, "deblur")
            self.assertEqual(code, 0)
            self.assertEqual(summary["status"], "PASS")
            self.assertEqual(issues, [])

    def test_binned_scores_warn_only(self):
        with tempfile.TemporaryDirectory() as directory:
            code, summary, issues = validate(Path(directory), NOVASEQ, "dada2")
            self.assertEqual(code, 0)
            self.assertEqual(summary["warnings"], 1)
            self.assertTrue(issues[0].startswith("WARNING"))

    def test_full_scores_pass(self):
        with tempfile.TemporaryDirectory() as directory:
            code, summary, issues = validate(Path(directory), FULL, "dada2")
            self.assertEqual((code, summary["status"], issues), (0, "PASS", []))


class PreflightTest(unittest.TestCase):
    def test_flat_scores_flagged_in_data_check(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            flat, good = folder / "flat.fastq.gz", folder / "good.fastq.gz"
            write_fastq(flat, SRA_LITE, records=200)
            write_fastq(good, FULL, records=200)
            entries = [{"library_id": "L1", "sample_id": "S1", "role": "16s", "path": str(flat)},
                       {"library_id": "L2", "sample_id": "S2", "role": "16s", "path": str(good)}]
            result = gmp_preflight.run(entries, None, 50, 1, None)
            by_id = {item["library_id"]: item for item in result["libraries"]}
            self.assertEqual(by_id["L1"]["quality_values"], [3, 30])
            self.assertEqual(by_id["L1"]["status"], "WARN")
            self.assertTrue(any("DADA2" in note for note in by_id["L1"]["notes"]))
            self.assertFalse(any("DADA2" in note for note in by_id["L2"]["notes"]))


if __name__ == "__main__":
    unittest.main()
