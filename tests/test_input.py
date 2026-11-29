import csv
import gzip
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "bin" / "gmp_input.py"
ROUTER = ROOT / "bin" / "gmp_route.py"
sys.path.insert(0, str(ROOT / "bin"))
from gmp_input import validate_metadata


class InputValidationTests(unittest.TestCase):
    def make_fastq(self, path: Path):
        with gzip.open(path, "wt") as handle:
            handle.write("@read1\nACGT\n+\nIIII\n")

    def test_minimal_metadata_does_not_require_optional_batch_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            metadata = Path(tmp) / "metadata.csv"
            metadata.write_text("sample_id,group,control_type\nS1,A,sample\n")
            errors, rows = validate_metadata(metadata, {"S1"})
            self.assertEqual(errors, [])
            self.assertEqual(rows[0]["group"], "A")

    def test_ion_pair_passes(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for marker in ("16s", "target"):
                self.make_fastq(tmp / f"s1_{marker}.fastq.gz")
            template = tmp / "template"
            subprocess.run([sys.executable, SCRIPT, "create-templates", "--mode",
                            "ion_ampliseq_microbiome_health", "--output-dir", template], check=True)
            params_text = (template / "params.yml").read_text()
            self.assertIn("analysis_mode: combined_16s_target_panel", params_text)
            self.assertNotIn("analysis:", params_text)
            for parameter in ("qiime_trunc_len_f", "ion_trunc_len", "silva_classifier",
                              "ion_target_reference", "ion_target_min_mapq"):
                self.assertIn(f"{parameter}:", params_text)
            with (template / "metadata.csv").open(newline="") as handle:
                metadata_example = next(csv.DictReader(handle))
            self.assertEqual(metadata_example["sample_id"], "EXAMPLE002")
            self.assertTrue((template / "target_reference_metadata.tsv").is_file())
            rows = [
                ["S1", "S1_16S", str(tmp / "s1_16s.fastq.gz"), "", "", "ion_ampliseq_microbiome_health", "16s", "short", "single", "iontorrent", "BC01", "RUN1", "Ion540", "kit_pool", "multi_region", "already_trimmed", "sample"],
                ["S1", "S1_TARGET", str(tmp / "s1_target.fastq.gz"), "", "", "ion_ampliseq_microbiome_health", "target_species", "short", "single", "iontorrent", "BC02", "RUN1", "Ion540", "kit_pool", "target_panel", "already_trimmed", "sample"],
            ]
            with (template / "samplesheet.csv").open("w", newline="") as handle:
                writer = csv.writer(handle); writer.writerow([
                    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode", "marker_type", "read_type", "layout", "platform", "barcode", "run_id", "chip_type", "primer_set", "region", "primer_status", "control_type"]); writer.writerows(rows)
            with (template / "metadata.csv").open("w", newline="") as handle:
                writer = csv.writer(handle); writer.writerow([
                    "sample_id", "group", "subject_id", "timepoint", "control_type", "disease_stage", "drug_sensitivity", "treatment_phase", "regimen", "antibiotic_history", "age", "sex", "bmi", "collection_date", "storage_temperature", "extraction_kit", "extraction_batch", "library_batch", "sequencing_run", "notes"])
                writer.writerow(["S1", "TB", "P1", "Baseline", "sample", "Active", "NA", "NA", "NA", "No", "40", "Female", "22", "2026-01-01", "-80C", "Kit", "E1", "L1", "RUN1", ""])
            result = subprocess.run([sys.executable, SCRIPT, "validate", "--samplesheet", template / "samplesheet.csv", "--metadata", template / "metadata.csv", "--output-dir", tmp / "validation"])
            self.assertEqual(result.returncode, 0)
            summary = json.loads((tmp / "validation" / "validation_summary.json").read_text())
            self.assertEqual(summary["status"], "PASS")
            self.assertTrue((tmp / "validation" / "validated_samplesheet.csv").is_file())
            subprocess.run([sys.executable, ROUTER, "--manifest",
                            tmp / "validation" / "validated_manifest.json",
                            "--output-dir", tmp / "routing"], check=True)
            route_summary = json.loads((tmp / "routing" / "routing_summary.json").read_text())
            self.assertEqual(route_summary["branches"]["ion_16s_pool"], 1)
            self.assertEqual(route_summary["branches"]["ion_target_species_pool"], 1)

    def test_missing_input_fails(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            template = tmp / "template"
            subprocess.run([sys.executable, SCRIPT, "create-templates", "--mode",
                            "generic_16s", "--output-dir", template], check=True)
            rows = [["S1", "S1_16S", str(tmp / "missing.fastq.gz"), "", "", "generic_16s",
                     "16s", "short", "single", "illumina", "", "RUN1", "NA", "NA",
                     "V4", "already_trimmed", "sample"]]
            with (template / "samplesheet.csv").open("w", newline="") as handle:
                writer = csv.writer(handle); writer.writerow([
                    "sample_id", "library_id", "r1", "r2", "bam", "analysis_mode", "marker_type", "read_type", "layout", "platform", "barcode", "run_id", "chip_type", "primer_set", "region", "primer_status", "control_type"]); writer.writerows(rows)
            result = subprocess.run([sys.executable, SCRIPT, "validate", "--samplesheet",
                                     template / "samplesheet.csv", "--output-dir", tmp / "validation"])
            self.assertNotEqual(result.returncode, 0)
            summary = json.loads((tmp / "validation" / "validation_summary.json").read_text())
            self.assertEqual(summary["status"], "FAIL")

    def test_paired_bam_does_not_require_r2(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            bam = tmp / "paired.bam"
            with gzip.open(bam, "wb") as handle:
                handle.write(b"BAM\x01minimal-placeholder")
            template = tmp / "template"
            subprocess.run([sys.executable, SCRIPT, "create-templates", "--mode",
                            "generic_16s", "--output-dir", template], check=True)
            with (template / "samplesheet.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["sample_id", "library_id", "r1", "r2", "bam", "analysis_mode",
                                 "marker_type", "read_type", "layout", "platform", "barcode", "run_id",
                                 "chip_type", "primer_set", "region", "primer_status", "control_type"])
                writer.writerow(["S1", "L1", "", "", str(bam), "generic_16s", "16s", "short",
                                 "paired", "illumina", "", "R1", "NA", "NA", "V4", "already_trimmed", "sample"])
            result = subprocess.run([sys.executable, SCRIPT, "validate", "--samplesheet",
                                     template / "samplesheet.csv", "--output-dir", tmp / "validation"])
            self.assertEqual(result.returncode, 0)

    def test_requested_analysis_mode_must_match_samplesheet(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            template = tmp / "template"
            subprocess.run([sys.executable, SCRIPT, "create-templates", "--mode", "generic_16s",
                            "--output-dir", template], check=True)
            fastq = tmp / "reads.fastq.gz"; self.make_fastq(fastq)
            rows = [["S1", "L1", str(fastq), "", "", "generic_16s", "16s", "short", "single",
                     "illumina", "", "R1", "NA", "NA", "V4", "already_trimmed", "sample"]]
            with (template / "samplesheet.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["sample_id", "library_id", "r1", "r2", "bam", "analysis_mode",
                                 "marker_type", "read_type", "layout", "platform", "barcode", "run_id",
                                 "chip_type", "primer_set", "region", "primer_status", "control_type"])
                writer.writerows(rows)
            result = subprocess.run([sys.executable, SCRIPT, "validate", "--samplesheet",
                                     template / "samplesheet.csv", "--analysis-mode", "combined_16s_target_panel",
                                     "--output-dir", tmp / "validation"])
            self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    unittest.main()
