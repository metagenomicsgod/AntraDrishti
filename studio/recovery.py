#!/usr/bin/env python3
"""Policy-controlled failure diagnosis and recovery proposals for AntraDrishti Studio."""

from __future__ import annotations

import json
import os
import re
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any


MAX_RECOVERY_ATTEMPTS = 2


RULES = [
    {
        "id": "transient_network",
        "patterns": [r"could not resolve host", r"connection reset", r"timed? out", r"temporary failure", r"http.*(?:502|503|504)"],
        "title": "Transient network or repository failure",
        "explanation": "A remote package or database service was temporarily unavailable. Completed Nextflow tasks can be reused.",
        "action": {"id": "resume_cached", "label": "Retry from cache", "permission": "automatic", "changes_scientific_result": False},
    },
    {
        "id": "memory_scheduler",
        "patterns": [r"requirement exceeds available memory", r"cannot allocate memory", r"out of memory", r"killed process.*oom"],
        "title": "Insufficient available memory",
        "explanation": "The requested process memory exceeds the current WSL/Linux allocation or the task exhausted memory.",
        "action": {"id": "fit_memory_and_resume", "label": "Approve safe resource adjustment and retry", "permission": "approval_required", "changes_scientific_result": False},
    },
    {
        "id": "conda_environment",
        "patterns": [r"failed to create conda environment", r"package or namespace load failed", r"there is no package called", r"libmamba.*error", r"conda environment file does not exist"],
        "title": "Software environment failure",
        "explanation": "A pinned analysis environment is incomplete or incompatible. AntraDrishti will not silently change package versions.",
        "action": {"id": "manual_environment_repair", "label": "Review environment repair instructions", "permission": "manual", "changes_scientific_result": False},
    },
    {
        "id": "no_quality_scores_for_dada2",
        "patterns": [r"distinct quality score", r"error rates could not be estimated", r"error matrix is null"],
        "title": "Reads have no real quality scores, so DADA2 cannot run",
        "explanation": (
            "The FASTQ files carry a flat placeholder quality (for example SRA 'Lite' downloads: Q30 for every base). "
            "DADA2 learns its error model from per-base quality scores and cannot fit one. Choose Deblur, which uses a "
            "fixed error model, or download the reads with their original quality scores (for example from ENA). "
            "Switching denoisers can change ASV-level results."
        ),
        "action": {"id": "scientific_parameter_review", "label": "Review denoising parameters", "permission": "approval_required", "changes_scientific_result": True},
    },
    {
        "id": "input_validation",
        "patterns": [r"validate_inputs.*failed", r"input validation.*(?:fail|error)", r"validation_summary.*fail", r"errors\"\s*:\s*[1-9]"],
        "title": "Input or metadata validation failure",
        "explanation": "One or more files, sample identifiers, library pairs, or metadata rows failed validation. Validation cannot be bypassed.",
        "action": {"id": "manual_input_correction", "label": "Open validation details", "permission": "manual", "changes_scientific_result": False},
    },
    {
        "id": "ion_target_mapping_source",
        "patterns": [r"ion target species(?: analysis)? requires either", r"no target species mapping source"],
        "title": "Target Species mapping source is missing",
        "explanation": (
            "Raw Target Species Pool reads need either an exported compatible result table "
            "or the exact kit-compatible nucleotide reference plus its sequence-to-species metadata. "
            "The AntraDrishti panel-name catalogue cannot be used to map reads."
        ),
        "action": {
            "id": "manual_target_reference_configuration",
            "label": "Add Target Species mapping source",
            "permission": "manual",
            "changes_scientific_result": False,
        },
    },
    {
        "id": "missing_reference",
        "patterns": [r"reference.*(?:missing|does not exist|not found)", r"classifier.*(?:missing|does not exist|not found)", r"database manifest.*fail"],
        "title": "Reference database unavailable",
        "explanation": "A required classifier or database is missing, incomplete, or has a checksum mismatch. AntraDrishti will not substitute an unvalidated database.",
        "action": {"id": "manual_reference_install", "label": "Review database requirements", "permission": "manual", "changes_scientific_result": False},
    },
    {
        "id": "missing_process_output",
        "patterns": [r"missing output file", r"expected by process", r"script compilation failed", r"no such variable"],
        "title": "Pipeline implementation or tool-output mismatch",
        "explanation": "A process completed without the declared output, or the workflow could not compile. Automatic parameter changes would not be safe.",
        "action": {"id": "developer_review", "label": "Export diagnostic bundle", "permission": "manual", "changes_scientific_result": False},
    },
    {
        "id": "denoiser_failure",
        "patterns": [r"dada2.*(?:error|failed)", r"deblur.*(?:error|failed)", r"denoise-pyro.*(?:error|failed)", r"UNOISE3"],
        "title": "Amplicon denoising failure",
        "explanation": "Read quality, truncation, sample depth, or denoiser compatibility prevented ASV inference. Changing denoisers can change biological results.",
        "action": {"id": "scientific_parameter_review", "label": "Review denoising parameters", "permission": "approval_required", "changes_scientific_result": True},
    },
]


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def redact_log(text: str, limit: int = 8000) -> str:
    """Remove common identifiers before optional external AI diagnosis."""
    text = text[-limit:]
    text = re.sub(r"[A-Za-z]:\\[^\r\n'\"]+", "<WINDOWS_PATH>", text)
    text = re.sub(r"/(?:mnt|home|tmp|var|opt)/[^\s'\"]+", "<LINUX_PATH>", text)
    text = re.sub(r"[A-Z0-9._%+-]+@[A-Z0-9.-]+\.[A-Z]{2,}", "<EMAIL>", text, flags=re.I)
    text = re.sub(r"\b[ACGTN]{40,}\b", "<SEQUENCE_REDACTED>", text, flags=re.I)
    return text


def latest_attempt_log(text: str) -> str:
    """Ignore failures from earlier executions in an append-only resumed log."""
    markers = list(re.finditer(r"--- AntraDrishti Studio resume [^\r\n]+ ---", text))
    return text[markers[-1].end():] if markers else text


def _matches(log: str, patterns: list[str]) -> bool:
    return any(re.search(pattern, log, re.I | re.S) for pattern in patterns)


def local_diagnosis(log: str, recovery_attempts: int = 0) -> dict[str, Any]:
    for rule in RULES:
        if _matches(log, rule["patterns"]):
            action = dict(rule["action"])
            if recovery_attempts >= MAX_RECOVERY_ATTEMPTS and action["id"] in {"resume_cached", "fit_memory_and_resume"}:
                action = {
                    "id": "retry_limit_reached", "label": "Manual review required",
                    "permission": "manual", "changes_scientific_result": False,
                }
            return {
                "classification": rule["id"], "title": rule["title"],
                "explanation": rule["explanation"], "confidence": "high",
                "actions": [action], "source": "deterministic_policy",
            }
    return {
        "classification": "unknown_failure",
        "title": "Unclassified workflow failure",
        "explanation": "The failure does not match a validated automatic-recovery rule. AI may explain it, but execution remains blocked pending review.",
        "confidence": "low",
        "actions": [{
            "id": "developer_review", "label": "Export diagnostic bundle",
            "permission": "manual", "changes_scientific_result": False,
        }],
        "source": "deterministic_policy",
    }


def ai_enabled() -> bool:
    enabled = os.environ.get("ANTRADRISHTI_AI_RECOVERY", os.environ.get("ARGUT_AI_RECOVERY", ""))
    return enabled.strip().lower() in {"1", "true", "yes"} and bool(os.environ.get("OPENAI_API_KEY"))


def ai_explanation(redacted_log: str, diagnosis: dict[str, Any]) -> dict[str, Any] | None:
    """Request explanation only; the model cannot create executable actions."""
    if not ai_enabled():
        return None
    prompt = {
        "role": "AntraDrishti supervised diagnostic assistant",
        "rules": [
            "Return JSON only with keys summary, likely_cause, checks and caution.",
            "Do not propose shell commands, file deletion, validation bypass, database substitution, or scientific conclusions.",
            "Do not infer patient identity or clinical meaning.",
        ],
        "policy_diagnosis": diagnosis,
        "redacted_log": redacted_log,
    }
    request = urllib.request.Request(
        "https://api.openai.com/v1/responses",
        data=json.dumps({
            "model": os.environ.get("ANTRADRISHTI_AI_MODEL", os.environ.get("ARGUT_AI_MODEL", "gpt-5.4-mini")),
            "input": json.dumps(prompt),
            "store": False,
            "max_output_tokens": 700,
            "text": {
                "format": {
                    "type": "json_schema",
                    "name": "antradrishti_recovery_explanation",
                    "strict": True,
                    "schema": {
                        "type": "object",
                        "properties": {
                            "summary": {"type": "string"},
                            "likely_cause": {"type": "string"},
                            "checks": {"type": "array", "items": {"type": "string"}},
                            "caution": {"type": "string"},
                        },
                        "required": ["summary", "likely_cause", "checks", "caution"],
                        "additionalProperties": False,
                    },
                }
            },
        }).encode("utf-8"),
        headers={
            "Authorization": f"Bearer {os.environ['OPENAI_API_KEY']}",
            "Content-Type": "application/json",
        },
        method="POST",
    )
    try:
        with urllib.request.urlopen(request, timeout=30) as response:
            payload = json.loads(response.read().decode("utf-8"))
        text = payload.get("output_text", "")
        if not text:
            pieces = []
            for item in payload.get("output", []):
                for content in item.get("content", []):
                    if content.get("type") in {"output_text", "text"}:
                        pieces.append(content.get("text", ""))
            text = "".join(pieces)
        parsed = json.loads(text)
        return {key: parsed.get(key) for key in ("summary", "likely_cause", "checks", "caution")}
    except (OSError, ValueError, KeyError, urllib.error.HTTPError):
        return None


def diagnose(log: str, recovery_attempts: int = 0, use_ai: bool = True) -> dict[str, Any]:
    redacted = redact_log(latest_attempt_log(log))
    result = local_diagnosis(redacted, recovery_attempts)
    result.update({
        "generated_at": utc_now(),
        "retry_limit": MAX_RECOVERY_ATTEMPTS,
        "recovery_attempts": recovery_attempts,
        "ai_enabled": ai_enabled(),
        "privacy": "Only a redacted error-log excerpt may be sent to the configured AI provider.",
    })
    if use_ai:
        explanation = ai_explanation(redacted, result)
        if explanation:
            result["ai_explanation"] = explanation
            result["source"] = "deterministic_policy_with_ai_explanation"
    return result


def memory_patch(params: dict[str, Any]) -> dict[str, str]:
    """Create a conservative scheduler-memory patch without changing analysis methods."""
    try:
        available_gb = os.sysconf("SC_PHYS_PAGES") * os.sysconf("SC_PAGE_SIZE") / 1024 ** 3
    except (AttributeError, ValueError, OSError):
        available_gb = 16.0
    schedulable = max(4, int(available_gb * 0.78))
    medium = min(14, schedulable)
    high = min(20, schedulable)
    return {"memory_medium": f"{medium} GB", "memory_high": f"{max(medium, high)} GB"}


def append_audit(run_dir: Path, event: dict[str, Any]) -> None:
    event = {"timestamp": utc_now(), **event}
    with (run_dir / "recovery_audit.jsonl").open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(event, separators=(",", ":")) + "\n")
