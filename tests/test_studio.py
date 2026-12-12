import gzip
import json
import sys
import tempfile
import threading
import unittest
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

import studio.server as studio_server
from studio.server import METADATA_FIELDS, StudioHandler, build_samplesheet, create_params, detect_primers, parse_nextflow_progress, regenerate_report, sample_and_mate, score_primer_catalogue, validate_payload


class StudioHelpersTest(unittest.TestCase):
    def test_studio_metadata_export_includes_optional_batch_fields(self):
        for field in ("extraction_batch", "library_batch", "sequencing_run"):
            self.assertIn(field, METADATA_FIELDS)

    def test_pairs_r1_and_r2(self):
        payload = {
            "project_name": "pair-test",
            "analysis_mode": "generic_16s",
            "read_type": "short",
            "sequence_files": [
                {"path": "/data/patient-01_R1.fastq.gz"},
                {"path": "/data/patient-01_R2.fastq.gz"},
            ],
        }
        rows, issues = build_samplesheet(payload)
        self.assertEqual(issues, [])
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["sample_id"], "patient-01")
        self.assertEqual(rows[0]["layout"], "paired")
        self.assertEqual(rows[0]["primer_status"], "absent")

    def test_detects_single_accession(self):
        self.assertEqual(sample_and_mate("DRR912079.fastq.gz"), ("DRR912079", None))

    def test_barcode_fastqs_are_independent_single_end_libraries(self):
        sample, mate = sample_and_mate("run.Chip01.IonCode_0102.fastq")
        self.assertEqual(sample, "run.Chip01.IonCode_0102")
        self.assertIsNone(mate)

    def test_combined_panel_autopairs_consecutive_barcodes(self):
        payload = {
            "project_name": "automatic-pairing",
            "analysis_mode": "combined_16s_target_panel",
            "read_type": "short",
            "primer_status": "already_trimmed",
            "silva_classifier": "/data/silva-classifier.qza",
            "ion_target_results": "/data/target-species-results.tsv",
            "sequence_files": [
                {"path": "/data/run.IonCode_0101.fastq"},
                {"path": "/data/run.IonCode_0102.fastq"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertEqual(result["samples"], ["BC101-BC102"])
        self.assertEqual({row["marker_type"] for row in result["libraries"]}, {"16s", "target_species"})
        self.assertTrue(any("automatically paired" in warning for warning in result["warnings"]))

    def test_combined_panel_prefers_workspace_copy_over_duplicate_source_path(self):
        payload = {
            "project_name": "uploaded-pairing",
            "analysis_mode": "combined_16s_target_panel",
            "read_type": "short",
            "primer_status": "already_trimmed",
            "silva_classifier": "/data/silva-classifier.qza",
            "ion_target_results": "/data/target-species-results.tsv",
            "sequence_files": [
                {"path": "/mnt/e/source/run.IonCode_0103.fastq"},
                {"path": "/mnt/e/source/run.IonCode_0104.fastq"},
                {"path": "/workspace/uploads/run.IonCode_0103.fastq"},
                {"path": "/workspace/uploads/run.IonCode_0104.fastq"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertEqual(result["samples"], ["BC103-BC104"])
        self.assertEqual(len(result["libraries"]), 2)
        self.assertTrue(all("/workspace/uploads/" in row["r1"] for row in result["libraries"]))

    def test_combined_panel_deduplicates_files_after_metadata_assignment(self):
        payload = {
            "project_name": "metadata-duplicate-pairing",
            "analysis_mode": "combined_16s_target_panel",
            "read_type": "short",
            "primer_status": "already_trimmed",
            "silva_classifier": "/data/silva-classifier.qza",
            "ion_target_results": "/data/target-species-results.tsv",
            "sequence_files": [
                {
                    "path": "/mnt/e/source/run.IonCode_0103.fastq",
                    "sample_id": "AIIMS_SAMPLE_01", "barcode": "103", "marker_type": "target_species",
                },
                {
                    "path": "/mnt/e/source/run.IonCode_0104.fastq",
                    "sample_id": "AIIMS_SAMPLE_01", "barcode": "104", "marker_type": "16s",
                },
                {
                    "path": "/workspace/uploads/run.IonCode_0103.fastq",
                    "sample_id": "AIIMS_SAMPLE_01", "barcode": "103", "marker_type": "target_species",
                },
                {
                    "path": "/workspace/uploads/run.IonCode_0104.fastq",
                    "sample_id": "AIIMS_SAMPLE_01", "barcode": "104", "marker_type": "16s",
                },
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"], result["issues"])
        self.assertEqual(result["samples"], ["AIIMS_SAMPLE_01"])
        self.assertEqual(len(result["libraries"]), 2)
        self.assertTrue(all("/workspace/uploads/" in row["r1"] for row in result["libraries"]))

    def test_combined_panel_deduplicates_repeated_explicit_paths(self):
        target = {
            "path": "/mnt/e/source/run.IonCode_0103.fastq",
            "sample_id": "AIIMS_SAMPLE_01", "barcode": "103", "marker_type": "target_species",
        }
        marker = {
            "path": "/mnt/e/source/run.IonCode_0104.fastq",
            "sample_id": "AIIMS_SAMPLE_01", "barcode": "104", "marker_type": "16s",
        }
        payload = {
            "project_name": "repeated-explicit-paths",
            "analysis_mode": "combined_16s_target_panel",
            "read_type": "short",
            "primer_status": "already_trimmed",
            "silva_classifier": "/data/silva-classifier.qza",
            "ion_target_results": "/data/target-species-results.tsv",
            "sequence_files": [target, marker, dict(target), dict(marker)],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"], result["issues"])
        self.assertEqual(len(result["libraries"]), 2)

    def test_combined_panel_pairs_reused_barcodes_within_each_run(self):
        payload = {
            "project_name": "multi-run-pairing",
            "analysis_mode": "combined_16s_target_panel",
            "read_type": "short",
            "primer_status": "already_trimmed",
            "silva_classifier": "/data/silva-classifier.qza",
            "ion_target_results": "/data/target-species-results.tsv",
            "sequence_files": [
                {"path": "/data/R_2026_07_10_Run01_Chip01.IonCode_0103.fastq"},
                {"path": "/data/R_2026_07_10_Run01_Chip01.IonCode_0104.fastq"},
                {"path": "/data/R_2026_11_03_Run02_Chip01.IonCode_0103.fastq"},
                {"path": "/data/R_2026_11_03_Run02_Chip01.IonCode_0104.fastq"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertEqual(len(result["samples"]), 2)
        self.assertEqual(len(result["libraries"]), 4)
        self.assertEqual({row["marker_type"] for row in result["libraries"]}, {"16s", "target_species"})
        self.assertEqual(len({row["sample_id"] for row in result["libraries"]}), 2)

    def test_ion_requires_both_pools_or_imported_results(self):
        payload = {
            "project_name": "ion-test",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short",
            "silva_classifier": "classifier.qza",
            "sequence_files": [{"path": "/data/ION01.fastq.gz", "marker_type": "16s"}],
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(result["valid"])
        self.assertTrue(any("Target Species" in issue for issue in result["issues"]))

    def test_studio_excludes_incomplete_ion_pair_and_runs_complete_pairs(self):
        payload = {
            "project_name": "ion-pair-test",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "ion_target_results": "/data/ion-reporter-results.csv",
            "sequence_files": [
                {"path": "/data/sample1-target.IonCode_0101.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.IonCode_0102.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
                {"path": "/data/sample2-16s.IonCode_0104.fastq", "sample_id": "2", "barcode": "104", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertEqual(result["samples"], ["1"])
        self.assertEqual(len(result["libraries"]), 2)
        self.assertFalse(any(row["sample_id"] == "2" for row in result["libraries"]))
        self.assertTrue(any("Excluded incomplete combined-panel sample 2" in warning for warning in result["warnings"]))

    def test_studio_does_not_run_ion_when_no_complete_pair_remains(self):
        payload = {
            "project_name": "ion-no-complete-pair",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "ion_target_results": "/data/ion-reporter-results.csv",
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample2-16s.fastq", "sample_id": "2", "barcode": "102", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(result["valid"])
        self.assertTrue(any("at least one complete" in issue for issue in result["issues"]))
        self.assertEqual(result["libraries"], [])

    def test_omitted_ion_sample_metadata_is_not_a_blocking_error(self):
        payload = {
            "project_name": "ion-pair-metadata",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "ion_target_results": "/data/ion-reporter-results.csv",
            "metadata_enabled": True,
            "metadata": [
                {"sample_id": "1", "group": "A"},
                {"sample_id": "2", "group": "A"},
            ],
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
                {"path": "/data/sample2-16s.fastq", "sample_id": "2", "barcode": "104", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertEqual([row["sample_id"] for row in result["metadata"]], ["1"])
        self.assertFalse(any("Metadata contains samples" in issue for issue in result["issues"]))
        self.assertTrue(any("at least two metadata groups" in warning for warning in result["warnings"]))

    def test_combined_panel_automatically_uses_installed_mapping_source(self):
        payload = {
            "project_name": "ion-reference-gate",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
            ],
        }
        with tempfile.TemporaryDirectory() as tmpdir:
            temporary_root = Path(tmpdir)
            reference_dir = temporary_root / "references" / "ion_target_species"
            reference_dir.mkdir(parents=True)
            (reference_dir / "Microbiome_health_panel_reference.fasta").write_text(
                ">synthetic_target\nACGTACGTACGT\n", encoding="utf-8"
            )
            (reference_dir / "target_reference_metadata.tsv").write_text(
                "reference_id\tspecies\nsynthetic_target\tSynthetic target\n", encoding="utf-8"
            )
            with patch.object(studio_server, "ROOT", temporary_root):
                result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertFalse(any("cannot be mapped yet" in issue for issue in result["issues"]))
        self.assertIn("ion_target_reference", result["option_overrides"])
        self.assertIn("ion_target_reference_metadata", result["option_overrides"])

    def test_ion_target_reference_requires_fasta_and_metadata_as_a_pair(self):
        payload = {
            "project_name": "ion-reference-pair",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "ion_target_reference": "/data/reference.fasta",
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(any("requires both" in issue for issue in result["issues"]))

    def test_target_function_falls_back_when_annotation_database_is_unavailable(self):
        payload = {
            "project_name": "ion-target-function", "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed", "silva_classifier": "classifier.qza",
            "ion_target_results": "/data/results.tsv", "run_target_function": True,
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertFalse(any("species-to-function" in issue for issue in result["issues"]))
        self.assertTrue(any("reference-functional profiling was disabled" in warning for warning in result["warnings"]))
        self.assertFalse(result["option_overrides"]["run_target_function"])
        payload["ion_target_function_database"] = "/data/functions.tsv"
        result = validate_payload(payload, check_files=False)
        self.assertFalse(any("reference-functional profiling was disabled" in warning for warning in result["warnings"]))
        self.assertEqual(result["option_overrides"], {})

    def test_ion_16s_panel_screen_is_explicitly_allowed_and_warned(self):
        payload = {
            "project_name": "ion-panel-screen",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short", "primer_status": "already_trimmed",
            "silva_classifier": "classifier.qza",
            "ion_target_strategy": "16s_panel_screen",
            "sequence_files": [
                {"path": "/data/sample1-target.fastq", "sample_id": "1", "barcode": "101", "marker_type": "target_species"},
                {"path": "/data/sample1-16s.fastq", "sample_id": "1", "barcode": "102", "marker_type": "16s"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertTrue(result["valid"])
        self.assertTrue(any("not equivalent" in warning for warning in result["warnings"]))

    def test_studio_forwards_ion_target_strategy(self):
        payload = {
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "ion_target_strategy": "16s_panel_screen",
        }
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertEqual(params["ion_target_strategy"], "16s_panel_screen")

    def test_metadata_is_optional_in_nextflow_parameters(self):
        payload = {"analysis_mode": "generic_16s", "read_type": "short", "metadata_enabled": False}
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertNotIn("metadata", params)

    def test_studio_forwards_mock_community_quality_settings(self):
        payload = {
            "analysis_mode": "generic_16s", "read_type": "short", "metadata_enabled": False,
            "mock_expected_composition": "/data/mock.csv", "mock_taxonomy_depth": 6,
            "mock_min_taxon_detection_rate": 0.85, "mock_max_bray_curtis": 0.25,
            "mock_min_observed_relative_abundance": 0.002,
        }
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertEqual(params["mock_expected_composition"], "/data/mock.csv")
        self.assertEqual(params["mock_taxonomy_depth"], 6)
        self.assertEqual(params["mock_max_bray_curtis"], 0.25)

    def test_studio_forwards_ancombc2_settings(self):
        payload = {
            "analysis_mode": "generic_16s", "read_type": "short", "metadata_enabled": True,
            "run_ancombc2": True, "ancombc2_min_group_size": 6,
            "ancombc2_prevalence_cutoff": 0.15, "ancombc2_alpha": 0.01,
            "ancombc2_reference_level": "control",
            "ancombc2_contrasts": "control:treated,control2:recovered",
        }
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertTrue(params["run_ancombc2"])
        self.assertEqual(params["ancombc2_min_group_size"], 6)
        self.assertEqual(params["ancombc2_reference_level"], "control")
        self.assertEqual(params["ancombc2_contrasts"], "control:treated,control2:recovered")

    def test_studio_forwards_diversity_visualization_defaults(self):
        payload = {
            "analysis_mode": "generic_16s", "read_type": "short", "metadata_enabled": False,
            "diversity_alpha_view": "raincloud", "diversity_beta_view": "heatmap",
        }
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertEqual(params["diversity_alpha_view"], "raincloud")
        self.assertEqual(params["diversity_beta_view"], "heatmap")

    def test_studio_forwards_picrust2_stability_cap(self):
        payload = {
            "analysis_mode": "generic_16s", "read_type": "short",
            "metadata_enabled": False, "picrust2_max_features": 1500,
        }
        with tempfile.TemporaryDirectory() as tmp:
            params = create_params(payload, Path(tmp))
        self.assertEqual(params["picrust2_max_features"], 1500)

    def test_ancombc2_requires_metadata(self):
        payload = {
            "project_name": "ancom-test", "analysis_mode": "generic_16s", "read_type": "short",
            "primer_status": "absent", "silva_classifier": "classifier.qza",
            "sequence_files": [{"path": "/data/sample.fastq.gz"}],
            "metadata_enabled": False, "run_ancombc2": True,
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(result["valid"])
        self.assertTrue(any("ANCOM-BC2 requires" in issue for issue in result["issues"]))

    def test_ancombc2_accepts_prespecified_multigroup_contrasts(self):
        metadata = []
        for group in ("control", "treated", "control2", "recovered"):
            metadata.extend({"sample_id": f"{group}-{index}", "group": group}
                            for index in range(1, 7))
        payload = {
            "project_name": "ancom-contrasts", "analysis_mode": "generic_16s", "read_type": "short",
            "primer_status": "absent", "silva_classifier": "classifier.qza",
            "sequence_files": [{"path": f"/data/{row['sample_id']}.fastq.gz"} for row in metadata],
            "metadata_enabled": True, "metadata": metadata, "run_ancombc2": True,
            "ancombc2_contrasts": "control:treated,control2:recovered",
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(any("exactly two groups" in warning for warning in result["warnings"]))
        self.assertFalse(any("ANCOM-BC2 contrast" in issue for issue in result["issues"]))

    def test_ancombc2_rejects_contrast_with_absent_group(self):
        metadata = [{"sample_id": f"control-{index}", "group": "control"} for index in range(1, 7)]
        payload = {
            "project_name": "ancom-contrast-error", "analysis_mode": "generic_16s", "read_type": "short",
            "primer_status": "absent", "silva_classifier": "classifier.qza",
            "sequence_files": [{"path": f"/data/{row['sample_id']}.fastq.gz"} for row in metadata],
            "metadata_enabled": True,
            "metadata": metadata,
            "run_ancombc2": True, "ancombc2_contrasts": "control:missing",
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(result["valid"])
        self.assertTrue(any("absent group" in issue for issue in result["issues"]))

    def test_primer_catalogue_detects_338f_and_degenerate_806r(self):
        forward = score_primer_catalogue(["ACTCCTACGGGAGGCAGCAGAAAA"] * 9 + ["TTTT"], "forward")[0]
        reverse = score_primer_catalogue(["CGGACTACCGGGGTTTCTAATCC"] * 8 + ["TTTT"] * 2, "reverse")[0]
        self.assertEqual(forward["name"], "338F")
        self.assertEqual(reverse["name"], "806R")
        self.assertGreater(forward["confidence"], 0.8)
        self.assertGreater(reverse["confidence"], 0.7)

    def test_primer_catalogue_spans_v1_to_v9_with_reference_anchors(self):
        from studio.primer_sites import PRIMER_CATALOGUE, amplicon_region, load_sites
        self.assertEqual(amplicon_region(27, 338), "V1-V2")
        self.assertEqual(amplicon_region(27, 534), "V1-V3")
        self.assertEqual(amplicon_region(341, 785), "V3-V4")
        self.assertEqual(amplicon_region(515, 806), "V4")
        self.assertEqual(amplicon_region(515, 926), "V4-V5")
        self.assertEqual(amplicon_region(799, 1193), "V5-V7")
        self.assertEqual(amplicon_region(967, 1391), "V6-V8")
        self.assertEqual(amplicon_region(27, 1492), "V1-V9")
        sites = load_sites()
        self.assertEqual({site["name"] for site in sites["sites"]}, {primer["name"] for primer in PRIMER_CATALOGUE})
        self.assertTrue(all(site["anchors"] for site in sites["sites"]))
        self.assertTrue(sites["reference"]["file"] and len(sites["reference"]["sha256"]) == 64)

    def _interleaved(self, path, pairs, first, second, mismatch_at=None):
        import random
        rng = random.Random(7)
        with gzip.open(path, "wt") as handle:
            for index in range(pairs):
                tail = "".join(rng.choice("ACGT") for _ in range(120))
                mate = f"r{index}" if index != mismatch_at else f"other{index}"
                handle.write(f"@SRX.{index} {index} length=132\n{first}{tail}\n+\n{'I' * (len(first) + 120)}\n")
                handle.write(f"@SRX.{index if mate.startswith('r') else 'x'} {index} length=132\n{second}{tail}\n+\n{'I' * (len(second) + 120)}\n")

    def test_interleaved_trimmed_reads_are_split_and_primer_sites_suggested(self):
        from unittest import mock
        from studio.primer_sites import load_sites
        anchors = {site["name"]: site["anchors"][0][0] for site in load_sites()["sites"]}
        with tempfile.TemporaryDirectory() as tmp, mock.patch("studio.server.INTERLEAVED_DIR", Path(tmp) / "interleaved"):
            source = Path(tmp) / "SRR000001.fastq.gz"
            self._interleaved(source, 300, anchors["27F"], anchors["338R"])
            original = source.read_bytes()
            payload = {"project_name": "sra", "analysis_mode": "generic_16s", "read_type": "short",
                       "primer_status": "auto", "sequence_files": [{"path": str(source)}]}
            rows, issues = build_samplesheet(payload)
            # Only the unconfirmed primer choice blocks launch; the split itself raised no problem.
            self.assertEqual([issue for issue in issues if "primer" not in issue], [])
            self.assertEqual(rows[0]["layout"], "paired")
            self.assertTrue(rows[0]["r1"].endswith("SRR000001_R1.fastq.gz"))
            with gzip.open(rows[0]["r2"], "rt") as handle:
                self.assertTrue(handle.readlines()[1].startswith(anchors["338R"]))
            self.assertEqual(source.read_bytes(), original)  # original untouched
            result = detect_primers(payload)
            validation = validate_payload(payload, check_files=False)
            build_samplesheet(payload)  # reuses the existing split copies
        self.assertFalse(result["detected"])
        self.assertEqual(result["primer_status"], "auto")  # suggested, never chosen silently
        self.assertEqual(result["suggestion"]["label"], "Already trimmed (V1-V2, 27F/338R)")
        self.assertIn("27F", result["suggestion"]["evidence"])
        self.assertTrue(any("interleaved" in warning for warning in validation["warnings"]))

    def test_unrelated_reads_get_no_primer_suggestion_and_single_files_stay_single(self):
        from unittest import mock
        import random
        rng = random.Random(3)
        with tempfile.TemporaryDirectory() as tmp, mock.patch("studio.server.INTERLEAVED_DIR", Path(tmp) / "interleaved"):
            source = Path(tmp) / "sample.fastq"
            source.write_text("".join(
                f"@read{i}\n{''.join(rng.choice('ACGT') for _ in range(150))}\n+\n{'I' * 150}\n" for i in range(300)
            ), encoding="utf-8")
            payload = {"analysis_mode": "generic_16s", "read_type": "short", "primer_status": "auto",
                       "sequence_files": [{"path": str(source)}]}
            rows, _ = build_samplesheet(payload)
            result = detect_primers(payload)
            self.assertFalse((Path(tmp) / "interleaved").exists())
        self.assertEqual(rows[0]["layout"], "single")
        self.assertIsNone(result["suggestion"])
        self.assertIn("inconclusive", result["message"])

    def test_windows_run_files_get_wsl_paths_for_nextflow(self):
        # Studio on Windows hands the run to Nextflow inside Ubuntu, which cannot open C:\ paths.
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            (run_dir / "params.json").write_text(json.dumps({
                "input": "C:\\Users\\me\\AntraDrishti\\studio-data\\runs\\r1\\samplesheet.csv",
                "silva_classifier": "C:\\Users\\me\\AntraDrishti\\references\\silva.qza",
                "analysis_mode": "generic_16s", "qiime_sampling_depth": 6000, "statistics_group_column": "group",
            }), encoding="utf-8")
            (run_dir / "samplesheet.csv").write_text(
                "sample_id,r1,r2,bam,primer_status\n"
                "S1,E:\\data\\S1_R1.fastq.gz,E:\\data\\S1_R2.fastq.gz,,already_trimmed\n", encoding="utf-8")
            (run_dir / "databases.yml").write_text(
                'silva:\n  release: "138"\n  path: "C:\\\\Users\\\\me\\\\AntraDrishti\\\\references\\\\silva.qza"\n',
                encoding="utf-8")
            changed = studio_server.convert_run_files_for_wsl(run_dir, backup=True)
            params = json.loads((run_dir / "params.json").read_text(encoding="utf-8"))
            sheet = (run_dir / "samplesheet.csv").read_text(encoding="utf-8")
            manifest = (run_dir / "databases.yml").read_text(encoding="utf-8")
            backups = sorted(path.name for path in run_dir.glob("*.windows-paths.bak"))
            original_params = json.loads((run_dir / "params.json.windows-paths.bak").read_text(encoding="utf-8"))
            again = studio_server.convert_run_files_for_wsl(run_dir, backup=True)
        self.assertEqual(sorted(changed), ["databases.yml", "params.json", "samplesheet.csv"])
        self.assertEqual(params["input"], "/mnt/c/Users/me/AntraDrishti/studio-data/runs/r1/samplesheet.csv")
        self.assertEqual(params["silva_classifier"], "/mnt/c/Users/me/AntraDrishti/references/silva.qza")
        self.assertEqual(params["qiime_sampling_depth"], 6000)
        self.assertEqual(params["statistics_group_column"], "group")
        self.assertIn("/mnt/e/data/S1_R1.fastq.gz,/mnt/e/data/S1_R2.fastq.gz", sheet)
        self.assertIn('path: "/mnt/c/Users/me/AntraDrishti/references/silva.qza"', manifest)
        self.assertIn('release: "138"', manifest)
        self.assertEqual(backups, ["databases.yml.windows-paths.bak", "params.json.windows-paths.bak",
                                   "samplesheet.csv.windows-paths.bak"])
        self.assertTrue(original_params["input"].startswith("C:\\"))
        self.assertEqual(again, [])  # already converted: nothing changes, backups untouched

    def test_parallel_requests_split_an_interleaved_file_once(self):
        # The page sends validation and primer detection together; both must get the same copies.
        from concurrent.futures import ThreadPoolExecutor
        from unittest import mock
        with tempfile.TemporaryDirectory() as tmp, mock.patch("studio.server.INTERLEAVED_DIR", Path(tmp) / "interleaved"):
            sources = []
            for number in range(3):
                source = Path(tmp) / f"SRR00001{number}.fastq.gz"
                self._interleaved(source, 400, "ACGTACGTAC", "TTGGCCAATT")
                sources.append(str(source))
            with ThreadPoolExecutor(max_workers=8) as pool:
                results = list(pool.map(studio_server.split_interleaved_fastq, sources * 6))
            leftovers = list((Path(tmp) / "interleaved").rglob("*.part"))
            with gzip.open(results[0][0], "rt") as handle:
                r1_reads = handle.read().count("\n") // 4
        for index, pair in enumerate(results):
            self.assertEqual(pair, results[index % 3])
        self.assertEqual(r1_reads, 400)
        self.assertEqual(leftovers, [])

    def test_interleaved_file_with_broken_pairing_is_reported_not_split(self):
        from unittest import mock
        with tempfile.TemporaryDirectory() as tmp, mock.patch("studio.server.INTERLEAVED_DIR", Path(tmp) / "interleaved"):
            source = Path(tmp) / "SRR000002.fastq.gz"
            self._interleaved(source, 300, "ACGT", "TGCA", mismatch_at=250)
            rows, issues = build_samplesheet({"analysis_mode": "generic_16s", "read_type": "short",
                                              "primer_status": "absent", "sequence_files": [{"path": str(source)}]})
            leftovers = list((Path(tmp) / "interleaved").rglob("*.part"))
        self.assertEqual(rows[0]["layout"], "single")
        self.assertTrue(any("splitting it failed" in issue and "not mates" in issue for issue in issues))
        self.assertEqual(leftovers, [])

    def test_inconclusive_auto_primer_mode_blocks_launch(self):
        payload = {
            "project_name": "auto-primer", "analysis_mode": "generic_16s", "read_type": "short",
            "primer_status": "auto", "silva_classifier": "classifier.qza",
            "sequence_files": [{"path": "/data/sample.fastq.gz"}],
        }
        result = validate_payload(payload, check_files=False)
        self.assertFalse(result["valid"])
        self.assertTrue(any("inconclusive" in issue for issue in result["issues"]))

    def test_ion_health_trimmed_reads_are_recognized_without_inventing_primers(self):
        with tempfile.TemporaryDirectory() as tmp:
            target = Path(tmp) / "sample1-T.IonCode_0103.fastq"
            marker = Path(tmp) / "sample1-S.IonCode_0104.fastq"
            target_sequence = "ACTCCTACGGGAGGCAGCAG" + "A" * 60
            trimmed_sequence = "ACACACCGTGTGTTGACGGTACCTTGTTACGACTTCACCCCAGACACACCGTGTGTTGACGGTACCTTGTTA"
            target.write_text("".join(
                f"@t{i}\n{target_sequence}\n+\n{'I' * len(target_sequence)}\n" for i in range(300)
            ), encoding="utf-8")
            marker.write_text("".join(
                f"@s{i}\n{trimmed_sequence}\n+\n{'I' * len(trimmed_sequence)}\n" for i in range(300)
            ), encoding="utf-8")
            result = detect_primers({
                "analysis_mode": "ion_ampliseq_microbiome_health",
                "read_type": "short", "primer_status": "absent",
                "sequence_files": [
                    {"path": str(target), "marker_type": "target_species"},
                    {"path": str(marker), "marker_type": "16s"},
                ],
            })
        self.assertFalse(result["detected"])
        self.assertTrue(result["already_trimmed"])
        self.assertEqual(result["primer_status"], "already_trimmed")
        self.assertEqual(result["reads_inspected"], 300)
        self.assertEqual(result["max_primer_confidence"], 0.0)

    def test_sample_identifiers_use_natural_numeric_order(self):
        payload = {
            "project_name": "natural-order", "analysis_mode": "generic_16s",
            "read_type": "short", "primer_status": "absent",
            "sequence_files": [
                {"path": "/data/10.fastq.gz"}, {"path": "/data/2.fastq.gz"},
                {"path": "/data/1.fastq.gz"},
            ],
        }
        result = validate_payload(payload, check_files=False)
        self.assertEqual(result["samples"], ["1", "2", "10"])

    def test_studio_regenerates_report_after_publishing(self):
        with tempfile.TemporaryDirectory() as tmp:
            results = Path(tmp)
            (results / "validation_summary.json").write_text(
                '{"samples": 1, "libraries": 1, "errors": 0, "status": "PASS"}'
            )
            error = regenerate_report(results)
            self.assertIsNone(error)
            self.assertTrue((results / "gut_microbiome_report.html").is_file())
            self.assertTrue((results / "gut_microbiome_report.json").is_file())
            self.assertTrue((results / "gut_microbiome_report_portable.html").is_file())

    def test_studio_runs_use_persistent_wsl_stability_profile(self):
        with patch.object(studio_server, "available_wsl_distros", return_value=["Ubuntu"]), \
             patch.object(studio_server, "to_wsl_path", side_effect=lambda path: str(path).replace("\\", "/")):
            command = studio_server.build_command(Path("/tmp/run"), Path("/tmp/run/params.json"))
        joined = " ".join(command)
        self.assertIn("trap '' HUP; exec nextflow -c config/wsl-stable.config run main.nf", joined)
        self.assertIn("-resume", joined)

    def test_stale_running_run_becomes_resumable_after_external_stop(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            run_id = "20260802-interrupted"
            run_dir = runs / run_id
            run_dir.mkdir(parents=True)
            (run_dir / "run.json").write_text(json.dumps({
                "id": run_id, "name": "Interrupted run", "status": "running",
                "pid": 2147483647, "exit_code": None,
            }))
            with patch.object(studio_server, "RUNS", runs):
                state = studio_server.reconcile_run_state(run_id)
            self.assertEqual(state["status"], "failed")
            self.assertEqual(state["exit_code"], 143)
            self.assertIn("use Resume failed run", state["interruption_reason"])

    def test_stale_running_run_is_completed_when_final_report_task_finished(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            run_id = "20260802-completed"
            run_dir = runs / run_id
            run_dir.mkdir(parents=True)
            (run_dir / "run.json").write_text(json.dumps({
                "id": run_id, "name": "Completed run", "status": "running",
                "pid": 2147483647, "exit_code": None,
            }))
            (run_dir / "execution_trace.tsv").write_text(
                "task_id\tname\tstatus\n1\tFINAL_PROVENANCE_REPORT (final report)\tCOMPLETED\n"
            )
            with patch.object(studio_server, "RUNS", runs):
                state = studio_server.reconcile_run_state(run_id)
            self.assertEqual(state["status"], "completed")
            self.assertEqual(state["exit_code"], 0)

    def test_failed_signal_state_is_repaired_when_final_report_task_finished(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            run_id = "20260802-false-failure"
            run_dir = runs / run_id
            (run_dir / "results").mkdir(parents=True)
            (run_dir / "run.json").write_text(json.dumps({
                "id": run_id, "name": "Completed target run", "status": "failed",
                "pid": 2147483647, "exit_code": 143,
                "interruption_reason": "external stop",
                "warnings": ["external stop"],
            }))
            (run_dir / "execution_trace.tsv").write_text(
                "task_id\tname\tstatus\n1\tFINAL_PROVENANCE_REPORT (final report)\tCOMPLETED\n"
            )
            with patch.object(studio_server, "RUNS", runs), \
                 patch.object(studio_server, "regenerate_report", return_value=None):
                state = studio_server.reconcile_run_state(run_id)
            self.assertEqual(state["status"], "completed")
            self.assertEqual(state["exit_code"], 0)
            self.assertEqual(state["runner_exit_code"], 143)
            self.assertNotIn("interruption_reason", state)
            self.assertNotIn("external stop", state["warnings"])

    def test_monitor_preserves_completed_run_when_runner_returns_signal(self):
        class FinishedProcess:
            def wait(self):
                return 143

        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp) / "runs"
            run_id = "20260802-signalled-after-completion"
            run_dir = runs / run_id
            (run_dir / "results").mkdir(parents=True)
            (run_dir / "run.json").write_text(json.dumps({
                "id": run_id, "name": "Completed target run", "status": "running",
                "warnings": [],
            }))
            (run_dir / "execution_trace.tsv").write_text(
                "process\tname\tstatus\nFINAL_PROVENANCE_REPORT\tfinal report\tCOMPLETED\n"
            )
            log_handle = (run_dir / "nextflow.log").open("w", encoding="utf-8")
            with patch.object(studio_server, "RUNS", runs), \
                 patch.object(studio_server, "regenerate_report", return_value=None), \
                 patch.object(studio_server, "schedule_automatic_recovery") as recovery:
                studio_server.monitor_run(run_id, FinishedProcess(), log_handle)
                state = studio_server.read_state(run_id)
            self.assertEqual(state["status"], "completed")
            self.assertEqual(state["exit_code"], 0)
            self.assertEqual(state["runner_exit_code"], 143)
            recovery.assert_not_called()

    def test_progress_uses_latest_nextflow_task_snapshot(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            (run_dir / "nextflow.log").write_text(
                "executor > local (2)\n"
                "[aa/111111] OLD_PROCESS | 1 of 1 ✔\n\n"
                "executor > local (8)\n"
                "[aa/222222] VALIDATE | 1 of 1 ✔\n"
                "[bb/333333] FASTQC | 8 of 10\n"
                "[-        ] MULTIQC | 0 of 1\n"
                "[-        ] DENOISE -\n"
                "Plus 2 more processes waiting for tasks…\n",
                encoding="utf-8",
            )
            progress = parse_nextflow_progress(run_dir, "running")
        self.assertEqual(progress["completed_units"], 9)
        self.assertEqual(progress["total_units"], 15)
        self.assertEqual(progress["percent"], 60.0)
        self.assertEqual(progress["waiting_processes"], 2)

    def test_completed_progress_is_always_one_hundred_percent(self):
        with tempfile.TemporaryDirectory() as tmp:
            progress = parse_nextflow_progress(Path(tmp), "completed", {
                "completed": 3, "cached": 2, "failed": 0, "tasks": [{}] * 5,
            })
        self.assertEqual(progress["percent"], 100.0)
        self.assertEqual(progress["completed_units"], progress["total_units"])

    def test_run_trash_is_reversible_and_can_be_emptied(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            runs = root / "runs"
            trash = root / "trash"
            run_id = "20260713-test-run"
            run_dir = runs / run_id
            run_dir.mkdir(parents=True)
            (run_dir / "run.json").write_text(json.dumps({
                "id": run_id, "name": "Test run", "status": "completed",
            }))
            (run_dir / "large-result.bin").write_bytes(b"x" * 128)
            with patch.object(studio_server, "RUNS", runs), patch.object(studio_server, "TRASH", trash):
                removed = studio_server.trash_run(run_id)
                self.assertFalse(run_dir.exists())
                self.assertEqual(studio_server.trash_state()["count"], 1)
                studio_server.restore_trashed(removed["token"])
                self.assertTrue(run_dir.is_dir())
                removed = studio_server.trash_run(run_id)
                result = studio_server.empty_trash()
                self.assertEqual(result["deleted"], 1)
                self.assertGreaterEqual(result["bytes_reclaimed"], 128)
                self.assertFalse((trash / removed["token"]).exists())

    def test_folder_scan_lists_sequence_files_in_place_without_copying(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "chip01"
            (root / "sub").mkdir(parents=True)
            (root / "work").mkdir()
            (root / "A.IonCode_0101.fastq").write_text("@r\nACGT\n+\nIIII\n")
            (root / "sub" / "B_R1.fastq.gz").write_bytes(b"x" * 10)
            (root / "C.fastq.part").write_text("partial")
            (root / "empty.fastq").write_text("")
            (root / "notes.txt").write_text("ignore")
            (root / "work" / "cached.fastq").write_text("@r\nA\n+\nI\n")
            before = sorted(path.name for path in Path(tmp).rglob("*"))
            result = studio_server.scan_sequence_folder(str(root))
            self.assertEqual([item["name"] for item in result["files"]], ["A.IonCode_0101.fastq", "B_R1.fastq.gz"])
            self.assertEqual(result["skipped_partial"], 1)
            self.assertFalse(result["truncated"])
            self.assertEqual(result["files"][0]["path"], str(root / "A.IonCode_0101.fastq"))
            self.assertEqual(sorted(path.name for path in Path(tmp).rglob("*")), before)
            with self.assertRaises(ValueError):
                studio_server.scan_sequence_folder(str(root / "missing"))

    def test_preflight_covers_validated_libraries_and_gates_failed_launch(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            files = []
            for code in (101, 102, 103):  # 103 has no 16S partner and is excluded by validation
                path = tmp / f"R_2026_11_03_user_Chip-01.IonCode_0{code}.fastq"
                path.write_text("@r\n" + "ACGT" * 30 + "\n+\n" + "I" * 120 + "\n")
                files.append(str(path))
            payload = {"project_name": "pf", "analysis_mode": "combined_16s_target_panel", "read_type": "short",
                       "platform": "iontorrent", "sequence_files": files}
            entries = studio_server.preflight_entries(payload)
            self.assertEqual(sorted(entry["role"] for entry in entries), ["16s", "target"])
            self.assertEqual(len({entry["sample_id"] for entry in entries}), 1)
            failed = {"state": "complete", "status": "FAIL", "counts": {"PASS": 0, "WARN": 0, "FAIL": 1}}
            with patch.object(studio_server, "validate_payload", return_value={"valid": True, "issues": []}), \
                 patch.object(studio_server, "preflight_state", return_value=failed):
                with self.assertRaisesRegex(ValueError, "pre-run data check failed"):
                    studio_server.launch_run({"project_name": "pf", "preflight_id": "x"})

    def test_existing_uploads_matches_name_and_size_only(self):
        with tempfile.TemporaryDirectory() as tmp:
            with patch.object(studio_server, "ROOT", Path(tmp)):
                upload_dir = Path(tmp) / "project_input" / "studio_uploads" / "chip"
                upload_dir.mkdir(parents=True)
                (upload_dir / "done.fastq").write_bytes(b"x" * 8)
                (upload_dir / "short.fastq").write_bytes(b"x" * 3)
                result = studio_server.existing_uploads("chip", [
                    {"name": "done.fastq", "size": 8}, {"name": "short.fastq", "size": 8}, {"name": "new.fastq", "size": 1},
                ])
            self.assertEqual(list(result["existing"]), ["done.fastq"])


class StudioHttpTest(unittest.TestCase):
    def test_health_and_home_page(self):
        server = ThreadingHTTPServer(("127.0.0.1", 0), StudioHandler)
        thread = threading.Thread(target=server.serve_forever, daemon=True)
        thread.start()
        try:
            port = server.server_address[1]
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/api/health") as response:
                health = json.load(response)
            self.assertEqual(health["status"], "ok")
            self.assertIn("resume_run", health["features"])
            self.assertIn("trash_runs", health["features"])
            self.assertIn("smart_metadata", health["features"])
            self.assertIn("supervised_recovery", health["features"])
            self.assertFalse(health["recovery"]["arbitrary_commands_allowed"])
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/") as response:
                document = response.read().decode("utf-8")
            self.assertIn("AntraDrishti Studio", document)
            self.assertIn('class="brand-symbol"', document)
            self.assertIn("/static/antradrishti.css", document)
            self.assertIn("Insight into the intestinal microbiome", document)
            self.assertIn("Integrated community and targeted-species analysis for gut microbiome research", document)
            self.assertIn("New analysis", document)
            self.assertIn("Combined 16S Community and Target Panel", document)
            self.assertNotIn(" ".join(("Ion", "AmpliSeq")), document)
            self.assertIn("location.protocol==='file:'", document)
            self.assertIn("Resume failed run", document)
            self.assertIn("Undo last removal", document)
            self.assertIn("Empty trash", document)
            self.assertIn("Smart metadata import", document)
            self.assertIn("metadata-file-picker", document)
            self.assertIn('id="sequence-folder"', document)
            self.assertIn("nothing is copied", document)
            self.assertIn('id="run-preflight"', document)
            self.assertIn("Pre-run data check", document)
            self.assertIn("AntraDrishti Recovery Agent", document)
            self.assertIn('id="cancel-upload"', document)
            # App icon: linked from the page and served, so the Studio window shows the logo.
            self.assertIn('<link rel="icon" href="/favicon.ico"', document)
            self.assertIn('rel="manifest" href="/static/manifest.webmanifest"', document)
            for icon_path, mime in (("/favicon.ico", "image/x-icon"), ("/static/icon-256.png", "image/png"),
                                    ("/static/manifest.webmanifest", "application/manifest+json")):
                with urllib.request.urlopen(f"http://127.0.0.1:{port}{icon_path}") as response:
                    self.assertEqual(response.headers["Content-Type"], mime)
                    self.assertGreater(len(response.read()), 100)
            with urllib.request.urlopen(f"http://127.0.0.1:{port}/static/app.js") as response:
                script = response.read().decode("utf-8")
            self.assertIn("uploadState.xhr.abort()", script)
            self.assertIn("Copy cancelled.", script)
            # The New analysis form survives a page refresh and can be cleared.
            self.assertIn('id="clear-draft"', document)
            self.assertIn('id="draft-status"', document)
            self.assertIn("antradrishti.newAnalysisDraft.v1", script)
            self.assertIn("await restoreDraft()", script)
            self.assertIn("localStorage.removeItem(DRAFT_KEY)", script)
        finally:
            server.shutdown()
            server.server_close()

    def test_cancelled_copy_leaves_no_partial_file(self):
        import socket
        import time
        with tempfile.TemporaryDirectory() as tmp, patch.object(studio_server, "ROOT", Path(tmp)):
            server = ThreadingHTTPServer(("127.0.0.1", 0), StudioHandler)
            threading.Thread(target=server.serve_forever, daemon=True).start()
            try:
                port = server.server_address[1]
                # Announce 1 MB, send 1 KB, then close the connection as a browser abort does.
                with socket.create_connection(("127.0.0.1", port)) as connection:
                    connection.sendall(
                        b"PUT /api/uploads?name=reads.fastq.gz&project=chip&kind=sequence HTTP/1.1\r\n"
                        b"Host: 127.0.0.1\r\nContent-Type: application/octet-stream\r\n"
                        b"Content-Length: 1048576\r\n\r\n" + b"x" * 1024
                    )
                upload_dir = Path(tmp) / "project_input" / "studio_uploads" / "chip"
                for _ in range(50):
                    if upload_dir.is_dir() and not list(upload_dir.iterdir()):
                        break
                    time.sleep(0.1)
                self.assertEqual(list(upload_dir.iterdir()), [])
            finally:
                server.shutdown()
                server.server_close()


if __name__ == "__main__":
    unittest.main()
