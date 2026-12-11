#!/usr/bin/env python3
"""Catalogue of pinned, installable 16S taxonomy classifiers.

Every entry is a pre-trained QIIME 2 naive Bayes classifier published by its
provider with a SHA-256 checksum.  AntraDrishti never substitutes one database
for another: users pick a variant per database family, the installer verifies
the checksum, and each run records release, source and checksum in its
database manifest.

Families map onto the pipeline parameters and database-manifest keys:

    silva        -> --silva_classifier        manifest key silva_classifier (always required)
    gtdb_ssu     -> --gtdb_ssu_classifier     manifest key gtdb_ssu
    greengenes2  -> --greengenes2_classifier  manifest key greengenes2
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REFERENCES = ROOT / "references"

QIIME_SKLEARN_142 = "QIIME 2 2024.5 to 2026.1 (scikit-learn 1.4.2)"
QIIME_DATA = "https://data.qiime2.org/classifiers/sklearn-1.4.2"
QIIME_RESOURCES = "https://library.qiime2.org/data-resources"

FAMILIES = {
    "silva": {
        "label": "SILVA", "param": "silva_classifier", "manifest_key": "silva_classifier",
        "consensus_name": "silva", "required": True,
        "summary": "Most widely used 16S database in gut microbiome papers. Always installed; also used to orient Ion ASVs.",
    },
    "gtdb_ssu": {
        "label": "GTDB", "param": "gtdb_ssu_classifier", "manifest_key": "gtdb_ssu",
        "consensus_name": "gtdb_ssu", "required": False,
        "summary": "Genome-based taxonomy. Names differ from SILVA (for example Bacillota instead of Firmicutes).",
    },
    "greengenes2": {
        "label": "Greengenes2", "param": "greengenes2_classifier", "manifest_key": "greengenes2",
        "consensus_name": "greengenes2", "required": False,
        "summary": "Successor of Greengenes 13_8, harmonised with whole-genome phylogeny.",
    },
}

CLASSIFIERS: list[dict] = [
    {
        "id": "silva_138_2", "family": "silva", "default": True,
        "label": "SILVA 138.2 SSU Ref NR99 (full-length, uniform)",
        "release": "SILVA 138.2 SSURef NR99 uniform full-length; QIIME 2 2025.7",
        "url": ("https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/QIIME2/2025.7/SSU/"
                "full-length/uniform/SILVA138.2_SSURef_NR99_uniform_classifier_full-length.qza"),
        "mirror": ("https://github.com/metagenomicsgod/AntraDrishti/releases/download/references-v1/"
                   "SILVA138.2_SSURef_NR99_uniform_classifier_full-length.qza"),
        "sha256": "a2bd4920bb8ed9748bfca07286da0a01b80de15e4ffb0b716e19a76f0152ff8e",
        "filename": "silva_classifier.qza", "size_mb": 0,
        "region": "full-length", "weighting": "uniform", "experimental": False,
        "license": "CC BY 4.0", "compatibility": "QIIME 2 2025.7 and later",
        "citation": "Quast et al. 2013; Robeson et al. 2021; Bokulich et al. 2018",
        "notes": "Default. Species names from SILVA may be unreliable.",
    },
    {
        "id": "silva_138_human_stool", "family": "silva", "default": False,
        "label": "SILVA 138 99% (human-stool weighted, EXPERIMENTAL)",
        "release": "SILVA 138 99% OTUs full-length; human-stool weighted; trained 2024-05-30",
        "url": f"{QIIME_DATA}/silva/silva-138-99-nb-human-stool-weighted-classifier.qza",
        "sha256": "db9e3c0105b1b9173deaa8bd828113b422c467443587cc8be3aed2e6f7cc995f",
        "filename": "silva_138_99_human_stool_weighted.qza", "size_mb": 218,
        "region": "full-length", "weighting": "human stool", "experimental": True,
        "license": "CC BY 4.0", "compatibility": QIIME_SKLEARN_142,
        "citation": "Kaehler et al. 2019; Robeson et al. 2021; Bokulich et al. 2018; Quast et al. 2013",
        "notes": "Taxon weights from human stool samples can improve precision for gut samples. Marked experimental by QIIME 2.",
    },
    {
        "id": "gtdb_r220", "family": "gtdb_ssu", "default": True,
        "label": "GTDB r220 (full-length, uniform)",
        "release": "GTDB release 220 SSU full-length; trained 2024-05-30",
        "url": f"{QIIME_DATA}/gtdb/gtdb_classifier_r220.qza",
        "sha256": "07aadcf7472d9cc6f853f6b4615348619f1a3eceb56c1fb1b6d8dbb20554765f",
        "filename": "gtdb_r220.qza", "size_mb": 203,
        "region": "full-length", "weighting": "uniform", "experimental": False,
        "license": "CC BY-SA 4.0", "compatibility": QIIME_SKLEARN_142,
        "citation": "Parks et al. 2018, 2020, 2021; Rinke et al. 2021; Bokulich et al. 2018",
        "notes": "Genome-based names; several classic genera are split (for example Clostridium, Ruminococcus).",
    },
    {
        "id": "gtdb_r220_human_stool", "family": "gtdb_ssu", "default": False,
        "label": "GTDB r220 (human-stool weighted, EXPERIMENTAL)",
        "release": "GTDB release 220 SSU full-length; human-stool weighted; trained 2024-05-30",
        "url": f"{QIIME_DATA}/gtdb/gtdb_human_stool_weighted_classifier_r220.qza",
        "sha256": "ec15dec8adc9f0bd45b315117df968a551651aef495a6079541a8bb29225d522",
        "filename": "gtdb_r220_human_stool_weighted.qza", "size_mb": 203,
        "region": "full-length", "weighting": "human stool", "experimental": True,
        "license": "CC BY-SA 4.0", "compatibility": QIIME_SKLEARN_142,
        "citation": "Kaehler et al. 2019; Parks et al. 2021; Bokulich et al. 2018",
        "notes": "QIIME 2 warns that these weights give unreliable results for Bacteroides.",
    },
    {
        "id": "greengenes2_2024_09", "family": "greengenes2", "default": True,
        "label": "Greengenes2 2024.09 (full-length backbone)",
        "release": "Greengenes2 2024.09 backbone full-length; trained 2024-09-26",
        "url": f"{QIIME_DATA}/greengenes2/2024.09.backbone.full-length.nb.sklearn-1.4.2.qza",
        "sha256": "5c5900c10ad601b12cf0d2280d52cc0f7852627e89070595cc3899a6d690ee27",
        "filename": "greengenes2_2024_09_full_length.qza", "size_mb": 180,
        "region": "full-length", "weighting": "uniform", "experimental": False,
        "license": "See provider", "compatibility": QIIME_SKLEARN_142,
        "citation": "McDonald et al. 2023; Bokulich et al. 2018",
        "notes": "Suitable for any 16S region, including the multi-amplicon Ion AmpliSeq kit.",
    },
    {
        "id": "greengenes2_2024_09_v4", "family": "greengenes2", "default": False,
        "label": "Greengenes2 2024.09 (V4 515F/806R only)",
        "release": "Greengenes2 2024.09 backbone V4 515F/806R; trained 2024-09-26",
        "url": f"{QIIME_DATA}/greengenes2/2024.09.backbone.v4.nb.sklearn-1.4.2.qza",
        "sha256": "6cafb03bd106100837ebbc611f70caf070109786b15996102edba12b14ea766e",
        "filename": "greengenes2_2024_09_v4.qza", "size_mb": 49,
        "region": "V4 (515F/806R)", "weighting": "uniform", "experimental": False,
        "license": "See provider", "compatibility": QIIME_SKLEARN_142,
        "citation": "McDonald et al. 2023; Bokulich et al. 2018",
        "notes": "Only for single-amplicon V4 515F/806R data. Not for the multi-region Ion AmpliSeq kit.",
    },
]

BY_ID = {entry["id"]: entry for entry in CLASSIFIERS}
PRIMARY_CHOICES = ["consensus", *(FAMILIES[name]["consensus_name"] for name in FAMILIES), "ncbi_refseq_16s"]


def get(classifier_id: str) -> dict:
    try:
        return BY_ID[classifier_id]
    except KeyError:
        raise KeyError(f"Unknown classifier '{classifier_id}'. Known: {', '.join(BY_ID)}") from None


def default_for(family: str) -> dict:
    return next(entry for entry in CLASSIFIERS if entry["family"] == family and entry["default"])


def path_for(classifier_id: str) -> Path:
    entry = get(classifier_id)
    if entry["id"] == "silva_138_2":
        return REFERENCES / entry["filename"]
    return REFERENCES / "classifiers" / entry["filename"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _sidecar(path: Path) -> Path:
    return path.with_name(path.name + ".sha256.json")


def record_checksum(path: Path, checksum: str) -> None:
    stat = path.stat()
    _sidecar(path).write_text(json.dumps(
        {"sha256": checksum, "size": stat.st_size, "mtime_ns": stat.st_mtime_ns}), encoding="utf-8")


def verified(classifier_id: str) -> bool:
    """True when the installed file matches the pinned checksum.

    The full hash is computed once and cached next to the file, keyed by size
    and modification time, so status checks stay fast.
    """
    entry = get(classifier_id)
    path = path_for(classifier_id)
    if not path.is_file():
        return False
    stat = path.stat()
    try:
        cached = json.loads(_sidecar(path).read_text(encoding="utf-8"))
        if cached.get("size") == stat.st_size and cached.get("mtime_ns") == stat.st_mtime_ns:
            return cached.get("sha256") == entry["sha256"]
    except (OSError, ValueError):
        pass
    observed = sha256(path)
    try:
        record_checksum(path, observed)
    except OSError:
        pass
    return observed == entry["sha256"]


def status(classifier_id: str) -> str:
    path = path_for(classifier_id)
    if not path.is_file():
        return "not_installed"
    return "installed" if verified(classifier_id) else "checksum_mismatch"


def catalogue_status() -> dict:
    """Catalogue for Studio: families, variants and install state."""
    return {
        "families": [{"id": name, **{k: v for k, v in info.items() if k != "param"}, "param": info["param"]}
                     for name, info in FAMILIES.items()],
        "classifiers": [{**entry, "path": str(path_for(entry["id"])), "status": status(entry["id"])}
                        for entry in CLASSIFIERS],
        "primary_choices": PRIMARY_CHOICES,
    }


def classifier_for_path(path: str | Path) -> dict | None:
    """Return the catalogue entry installed at this path, if any."""
    try:
        resolved = Path(path).expanduser().resolve()
    except OSError:
        return None
    for entry in CLASSIFIERS:
        if path_for(entry["id"]).resolve() == resolved:
            return entry
    return None


def manifest_entry(classifier_id: str) -> dict:
    entry = get(classifier_id)
    return {
        "path": str(path_for(classifier_id)),
        "release": entry["release"],
        "source": entry["url"],
        "license": entry["license"],
        "citation": entry["citation"],
        "sha256": entry["sha256"],
    }


def write_manifest(base: dict, selected: dict[str, str], output: Path) -> Path:
    """Write a run manifest: the base entries, with selected catalogue classifiers filled in.

    ``selected`` maps family -> classifier id.  Entries are written as simple
    two-level YAML with JSON-quoted strings, readable by PyYAML and by the
    dependency-free fallback parser in gmp_database_manifest.py.
    """
    entries = {name: dict(value) for name, value in base.items() if isinstance(value, dict)}
    for family, classifier_id in selected.items():
        if classifier_id:
            entries[FAMILIES[family]["manifest_key"]] = manifest_entry(classifier_id)
    lines = ["# Generated by AntraDrishti Studio for this run. Do not edit."]
    for name, fields in entries.items():
        lines.append(f"{name}:")
        for key, value in fields.items():
            lines.append(f"  {key}: {json.dumps(str(value))}")
    output.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return output


if __name__ == "__main__":
    print(json.dumps(catalogue_status(), indent=2))
