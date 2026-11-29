#!/usr/bin/env python3
"""Canonical AntraDrishti analysis-mode names and compatibility helpers."""

GENERIC_16S_MODE = "generic_16s"
COMBINED_PANEL_MODE = "combined_16s_target_panel"

# Keep the original identifier readable for previously created params files,
# but do not expose the retired vendor-branded name in new user interfaces.
LEGACY_COMBINED_PANEL_MODE = "_".join(("ion", "ampliseq", "microbiome", "health"))

PUBLIC_MODES = {GENERIC_16S_MODE, COMBINED_PANEL_MODE}
ACCEPTED_MODES = PUBLIC_MODES | {LEGACY_COMBINED_PANEL_MODE}


def canonical_analysis_mode(mode: str | None) -> str:
    value = str(mode or "").strip()
    return COMBINED_PANEL_MODE if value == LEGACY_COMBINED_PANEL_MODE else value


def is_combined_panel_mode(mode: str | None) -> bool:
    return canonical_analysis_mode(mode) == COMBINED_PANEL_MODE
