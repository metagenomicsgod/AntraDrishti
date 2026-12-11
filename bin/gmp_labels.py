"""Readable, unique display labels for sample identifiers.

Run-derived sample IDs usually share a long prefix (for example
``AIIMS_20261103_CHIP01_BC0101-0102``). Truncating them for chart axes makes
every label identical, so charts show the distinguishing part instead while
tooltips and tables keep the complete identifier.
"""

from __future__ import annotations

import re

_SEPARATORS = "_-. "


def _common_prefix(values: list[str]) -> str:
    if not values:
        return ""
    first, last = min(values), max(values)
    size = 0
    while size < min(len(first), len(last)) and first[size] == last[size]:
        size += 1
    prefix = first[:size]
    # Cut only at a separator so "BC0101" and "BC0103" do not become "1"/"3".
    cut = max(prefix.rfind(sep) for sep in _SEPARATORS)
    return prefix[: cut + 1] if cut >= 0 else ""


def short_sample_labels(samples: list[str], min_length: int = 3) -> dict[str, str]:
    """Map each sample ID to a short label that is still unique.

    The shared prefix and suffix are removed only when every remaining label is
    non-empty, at least ``min_length`` characters and unique. Otherwise the
    complete identifiers are returned unchanged.
    """
    unique = list(dict.fromkeys(str(sample) for sample in samples))
    if len(unique) < 2:
        return {sample: sample for sample in unique}
    prefix = _common_prefix(unique)
    suffix = _common_prefix([value[::-1] for value in unique])[::-1]
    labels = {}
    for sample in unique:
        label = sample[len(prefix):]
        if suffix and label.endswith(suffix) and len(label) > len(suffix):
            label = label[: -len(suffix)]
        labels[sample] = re.sub(r"^[_\-. ]+|[_\-. ]+$", "", label)
    values = list(labels.values())
    if any(len(value) < min_length for value in values) or len(set(values)) != len(values):
        return {sample: sample for sample in unique}
    return labels


def label_note(samples: list[str], labels: dict[str, str]) -> str:
    """Describe what was removed, for chart captions; empty when nothing was."""
    if not samples or all(labels.get(sample, sample) == sample for sample in samples):
        return ""
    first = samples[0]
    short = labels[first]
    start = first.find(short)
    removed_prefix = first[:start]
    removed_suffix = first[start + len(short):]
    parts = []
    if removed_prefix:
        parts.append(f"shared prefix “{removed_prefix}”")
    if removed_suffix:
        parts.append(f"shared suffix “{removed_suffix}”")
    return "Sample labels omit the " + " and ".join(parts) + "; hover or see the table for complete IDs."
