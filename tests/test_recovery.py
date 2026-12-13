import os
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from studio.recovery import MAX_RECOVERY_ATTEMPTS, ai_enabled, append_audit, diagnose, local_diagnosis, memory_patch, redact_log
import studio.server as studio_server


class RecoveryPolicyTest(unittest.TestCase):
    def test_transient_network_failure_is_the_only_automatic_class(self):
        result = local_diagnosis("curl: Could not resolve host: repository.example")
        self.assertEqual(result["classification"], "transient_network")
        self.assertEqual(result["actions"][0]["permission"], "automatic")
        self.assertFalse(result["actions"][0]["changes_scientific_result"])

    def test_memory_change_requires_explicit_approval(self):
        result = local_diagnosis("Process requirement exceeds available memory -- req: 32 GB")
        self.assertEqual(result["classification"], "memory_scheduler")
        self.assertEqual(result["actions"][0]["permission"], "approval_required")

    def test_validation_can_never_be_bypassed(self):
        result = local_diagnosis('input validation failed: {"errors": 11}')
        self.assertEqual(result["classification"], "input_validation")
        self.assertEqual(result["actions"][0]["permission"], "manual")

    def test_flat_quality_scores_get_a_specific_denoiser_diagnosis(self):
        for log in ("Error rates could not be estimated (this is usually because of very few reads).\n"
                    "Error in getErrors(err, enforce = TRUE) : Error matrix is NULL.\n"
                    "Plugin error from dada2: An error was encountered while running DADA2 in R (return code 1)",
                    "input validation failed: 60 FASTQ file(s) carry only 2 distinct quality score(s) (Q3, Q30)"):
            result = local_diagnosis(log)
            self.assertEqual(result["classification"], "no_quality_scores_for_dada2")
            self.assertEqual(result["actions"][0]["permission"], "approval_required")
            self.assertTrue(result["actions"][0]["changes_scientific_result"])

    def test_other_dada2_failures_keep_the_generic_diagnosis(self):
        result = local_diagnosis("Plugin error from dada2: An error was encountered while running DADA2 in R")
        self.assertEqual(result["classification"], "denoiser_failure")

    def test_missing_ion_target_mapping_source_has_a_specific_diagnosis(self):
        result = local_diagnosis(
            "Ion Target Species requires either --ion_target_results or both "
            "--ion_target_reference and --ion_target_reference_metadata"
        )
        self.assertEqual(result["classification"], "ion_target_mapping_source")
        self.assertEqual(result["actions"][0]["permission"], "manual")
        self.assertIn("mapping source", result["title"].lower())

    def test_retry_limit_forces_manual_review(self):
        result = local_diagnosis("connection reset by peer", MAX_RECOVERY_ATTEMPTS)
        self.assertEqual(result["actions"][0]["id"], "retry_limit_reached")
        self.assertEqual(result["actions"][0]["permission"], "manual")

    def test_resumed_log_uses_only_latest_failure(self):
        log = (
            "curl: Could not resolve host: repository.example\n"
            "--- AntraDrishti Studio resume 2026-07-14T10:00:00+00:00 ---\n"
            'input validation failed: {"errors": 2}\n'
        )
        result = diagnose(log, use_ai=False)
        self.assertEqual(result["classification"], "input_validation")
        self.assertEqual(result["actions"][0]["permission"], "manual")

    def test_external_ai_is_opt_in_and_requires_a_key(self):
        with patch.dict(os.environ, {}, clear=True):
            self.assertFalse(ai_enabled())
        with patch.dict(os.environ, {"ANTRADRISHTI_AI_RECOVERY": "1"}, clear=True):
            self.assertFalse(ai_enabled())
        with patch.dict(os.environ, {"ANTRADRISHTI_AI_RECOVERY": "1", "OPENAI_API_KEY": "test"}, clear=True):
            self.assertTrue(ai_enabled())

    def test_log_redaction_removes_identifiers(self):
        source = "C:\\Users\\person\\private\\reads.fastq.gz\nuser@example.org\n" + "ACGT" * 20
        redacted = redact_log(source)
        self.assertNotIn("person", redacted)
        self.assertNotIn("user@example.org", redacted)
        self.assertNotIn("ACGTACGT", redacted)
        self.assertIn("<WINDOWS_PATH>", redacted)
        self.assertIn("<EMAIL>", redacted)
        self.assertIn("<SEQUENCE_REDACTED>", redacted)

    def test_memory_patch_is_bounded_and_method_independent(self):
        result = memory_patch({"amplicon_denoiser": "deblur"})
        self.assertEqual(set(result), {"memory_medium", "memory_high"})
        self.assertLessEqual(int(result["memory_medium"].split()[0]), 14)
        self.assertLessEqual(int(result["memory_high"].split()[0]), 20)

    def test_audit_log_is_append_only_json_lines(self):
        with tempfile.TemporaryDirectory() as tmp:
            run_dir = Path(tmp)
            append_audit(run_dir, {"event": "test", "user_approved": True})
            append_audit(run_dir, {"event": "test2"})
            lines = (run_dir / "recovery_audit.jsonl").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(lines), 2)
            self.assertIn('"user_approved":true', lines[0])

    def test_memory_recovery_cannot_run_without_approval(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp)
            run_dir = runs / "memory-run"
            run_dir.mkdir()
            (run_dir / "run.json").write_text(
                '{"id":"memory-run","status":"failed","recovery_attempts":0}', encoding="utf-8"
            )
            (run_dir / "params.json").write_text(
                '{"memory_medium":"16 GB","memory_high":"20 GB","amplicon_denoiser":"deblur"}', encoding="utf-8"
            )
            (run_dir / "nextflow.log").write_text(
                "Process requirement exceeds available memory -- req: 32 GB", encoding="utf-8"
            )
            with patch.object(studio_server, "RUNS", runs):
                with self.assertRaisesRegex(ValueError, "Explicit approval"):
                    studio_server.execute_recovery_action("memory-run", "fit_memory_and_resume", approved=False)

    def test_approved_memory_recovery_backs_up_params_and_audits(self):
        with tempfile.TemporaryDirectory() as tmp:
            runs = Path(tmp)
            run_dir = runs / "memory-run"
            run_dir.mkdir()
            (run_dir / "run.json").write_text(
                '{"id":"memory-run","status":"failed","recovery_attempts":0}', encoding="utf-8"
            )
            (run_dir / "params.json").write_text(
                '{"memory_medium":"16 GB","memory_high":"20 GB","amplicon_denoiser":"deblur"}', encoding="utf-8"
            )
            (run_dir / "nextflow.log").write_text(
                "Process requirement exceeds available memory -- req: 32 GB", encoding="utf-8"
            )
            with patch.object(studio_server, "RUNS", runs), patch.object(
                studio_server, "resume_run", return_value={"status": "running"}
            ) as resume:
                result = studio_server.execute_recovery_action(
                    "memory-run", "fit_memory_and_resume", approved=True
                )
            self.assertEqual(result["status"], "running")
            resume.assert_called_once_with("memory-run")
            self.assertTrue((run_dir / "params.before-recovery-1.json").is_file())
            self.assertTrue((run_dir / "recovery_audit.jsonl").is_file())
            changed = (run_dir / "params.json").read_text(encoding="utf-8")
            self.assertIn('"amplicon_denoiser": "deblur"', changed)


if __name__ == "__main__":
    unittest.main()
