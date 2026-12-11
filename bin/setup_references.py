#!/usr/bin/env python3
"""Install and verify redistributable AntraDrishti reference resources.

Large biological reference artifacts are downloaded from their authoritative
provider instead of being committed to Git.  Downloads are checksum verified
and moved into place atomically, so an interrupted transfer cannot be mistaken
for a usable classifier.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.error
import urllib.request
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
SILVA_PATH = ROOT / "references" / "silva_classifier.qza"
SILVA_URL = (
    "https://www.arb-silva.de/fileadmin/silva_databases/release_138.2/"
    "QIIME2/2025.7/SSU/full-length/uniform/"
    "SILVA138.2_SSURef_NR99_uniform_classifier_full-length.qza"
)
# Byte-identical CC BY 4.0 copy attached to an AntraDrishti GitHub Release, used
# only when the SILVA provider is unreachable.  The same SHA-256 is enforced.
SILVA_MIRROR_URL = (
    "https://github.com/metagenomicsgod/AntraDrishti/releases/download/references-v1/"
    "SILVA138.2_SSURef_NR99_uniform_classifier_full-length.qza"
)
SILVA_SHA256 = "a2bd4920bb8ed9748bfca07286da0a01b80de15e4ffb0b716e19a76f0152ff8e"
SILVA_RELEASE = "SILVA 138.2 SSURef NR99 uniform full-length; QIIME 2 2025.7"
SILVA_LICENSE_URL = "https://creativecommons.org/licenses/by/4.0/"
SILVA_PROVIDER_LICENSE_URL = "https://www.arb-silva.de/silva-license-information"
TARGET_BUNDLE_URL = (
    "https://github.com/metagenomicsgod/AntraDrishti/releases/download/v0.7.1/"
    "antradrishti-target-reference-v1.tar.gz"
)
TARGET_BUNDLE_SHA256 = "628345baded363a2085a151ea44b600e04f712b44f9038e4d374c444122365ef"
TARGET_FASTA_SHA256 = "8edb0a914232fef041d1195b43aa1f3bcb582492c650cc6d3d0740b7a9365712"
TARGET_METADATA_SHA256 = "ba2ae478ac0c1495329fd731f14e8ad60084405b5279cccf90e76347a63bc67c"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _progress(label: str, blocks: int, block_size: int, total: int) -> None:
    if total <= 0:
        return
    downloaded = min(blocks * block_size, total)
    percent = int(downloaded * 100 / total)
    print(f"\rDownloading {label}: {percent:3d}%", end="", file=sys.stderr, flush=True)
    if downloaded >= total:
        print(file=sys.stderr)


def _download(url: str, destination: Path, expected_sha256: str, label: str) -> None:
    request = urllib.request.Request(
        url, headers={"User-Agent": "AntraDrishti-reference-installer/1.0"}
    )
    with urllib.request.urlopen(request) as response, destination.open("wb") as output:
        total = int(response.headers.get("Content-Length", "0") or 0)
        blocks = 0
        while True:
            chunk = response.read(1024 * 1024)
            if not chunk:
                break
            output.write(chunk)
            blocks += 1
            _progress(label, blocks, 1024 * 1024, total)
    observed = sha256(destination)
    if observed != expected_sha256:
        raise RuntimeError(
            f"Downloaded {label} checksum mismatch: expected {expected_sha256}, "
            f"observed {observed}."
        )


def _write_silva_attribution(destination: Path) -> None:
    destination.with_name("SILVA_ATTRIBUTION.txt").write_text(
        "SILVA reference database\n"
        f"Release: {SILVA_RELEASE}\n"
        f"Source: {SILVA_URL}\n"
        "Copyright/attribution: SILVA, DSMZ Digital Diversity\n"
        f"License: Creative Commons Attribution 4.0 ({SILVA_LICENSE_URL})\n"
        f"Provider license information: {SILVA_PROVIDER_LICENSE_URL}\n"
        f"SHA-256: {SILVA_SHA256}\n",
        encoding="utf-8",
    )


def install_silva(destination: Path = SILVA_PATH, *, force: bool = False) -> dict:
    destination = destination.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file() and not force:
        observed = sha256(destination)
        if observed == SILVA_SHA256:
            _write_silva_attribution(destination)
            return {
                "status": "READY", "downloaded": False, "path": str(destination),
                "release": SILVA_RELEASE, "sha256": observed,
            }
        raise RuntimeError(
            f"Existing SILVA classifier checksum mismatch at {destination}: {observed}. "
            "Remove it or rerun with --force."
        )

    failures = []
    for url in (SILVA_URL, SILVA_MIRROR_URL):
        temporary: Path | None = None
        try:
            with tempfile.NamedTemporaryFile(
                prefix="silva_classifier.", suffix=".part",
                dir=destination.parent, delete=False,
            ) as handle:
                temporary = Path(handle.name)
            _download(url, temporary, SILVA_SHA256, "SILVA classifier")
            os.replace(temporary, destination)
            temporary = None
        except (OSError, RuntimeError) as error:
            failures.append(f"{url}: {error}")
            print(f"SILVA download from {url} failed ({error}); trying the next source.", file=sys.stderr)
            continue
        finally:
            if temporary is not None:
                temporary.unlink(missing_ok=True)
        _write_silva_attribution(destination)
        return {
            "status": "INSTALLED", "downloaded": True, "path": str(destination),
            "release": SILVA_RELEASE, "sha256": SILVA_SHA256,
            "license": "CC BY 4.0", "source": url,
        }
    raise RuntimeError("SILVA classifier could not be downloaded from any source: " + "; ".join(failures))


def install_classifier(classifier_id: str, *, force: bool = False) -> dict:
    """Install one catalogue classifier (see gmp_classifiers.py), checksum verified."""
    import gmp_classifiers

    if classifier_id == "silva_138_2":
        result = install_silva(force=force)
        gmp_classifiers.record_checksum(Path(result["path"]), result["sha256"])
        return {**result, "id": classifier_id}
    entry = gmp_classifiers.get(classifier_id)
    destination = gmp_classifiers.path_for(classifier_id).resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    summary = {"id": classifier_id, "path": str(destination), "release": entry["release"],
               "sha256": entry["sha256"], "license": entry["license"], "source": entry["url"]}
    if destination.is_file() and not force:
        observed = sha256(destination)
        if observed == entry["sha256"]:
            gmp_classifiers.record_checksum(destination, observed)
            _write_classifier_attribution(entry, destination)
            return {"status": "READY", "downloaded": False, **summary}
        raise RuntimeError(
            f"Existing {entry['label']} checksum mismatch at {destination}: {observed}. "
            "Remove it or rerun with --force."
        )
    temporary: Path | None = None
    try:
        with tempfile.NamedTemporaryFile(prefix=destination.stem + ".", suffix=".part",
                                         dir=destination.parent, delete=False) as handle:
            temporary = Path(handle.name)
        _download(entry["url"], temporary, entry["sha256"], entry["label"])
        os.replace(temporary, destination)
        temporary = None
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)
    gmp_classifiers.record_checksum(destination, entry["sha256"])
    _write_classifier_attribution(entry, destination)
    return {"status": "INSTALLED", "downloaded": True, **summary}


def _write_classifier_attribution(entry: dict, destination: Path) -> None:
    destination.with_name(destination.stem + "_ATTRIBUTION.txt").write_text(
        f"{entry['label']}\n"
        f"Release: {entry['release']}\n"
        f"Source: {entry['url']}\n"
        f"Listed at: https://library.qiime2.org/data-resources\n"
        f"License: {entry['license']}\n"
        f"Cite: {entry['citation']}\n"
        f"Compatible with: {entry['compatibility']}\n"
        f"Notes: {entry['notes']}\n"
        f"SHA-256: {entry['sha256']}\n",
        encoding="utf-8",
    )


def install_public_target_reference(*, force: bool = False) -> dict:
    """Install the accession-documented public competitive mapping reference."""
    target_dir = ROOT / "references" / "ion_target_species"
    target_dir.mkdir(parents=True, exist_ok=True)
    target_reference = target_dir / "Microbiome_health_panel_reference.fasta"
    target_metadata = target_dir / "target_reference_metadata.tsv"
    if target_reference.is_file() and target_metadata.is_file() and not force:
        observed_fasta = sha256(target_reference)
        observed_metadata = sha256(target_metadata)
        if (observed_fasta == TARGET_FASTA_SHA256 and
                observed_metadata == TARGET_METADATA_SHA256):
            return {
                "status": "READY", "downloaded": False,
                "reference": str(target_reference.resolve()),
                "metadata": str(target_metadata.resolve()),
                "sha256": observed_fasta,
            }
        raise RuntimeError(
            "Existing Target Species reference files do not match the public bundle. "
            "Keep the local files or rerun with --force-public-target."
        )

    expected_names = {
        "Microbiome_health_panel_reference.fasta",
        "target_reference_metadata.tsv",
        "SOURCE_ASSEMBLIES.tsv",
        "REFERENCE_PROVENANCE.json",
        "README.txt",
    }
    with tempfile.TemporaryDirectory(prefix="target-reference.", dir=target_dir) as directory:
        staging = Path(directory)
        archive = staging / "target-reference.tar.gz"
        _download(TARGET_BUNDLE_URL, archive, TARGET_BUNDLE_SHA256, "Target Species reference")
        with tarfile.open(archive, "r:gz") as bundle:
            members = bundle.getmembers()
            names = {member.name for member in members}
            if names != expected_names or any(
                not member.isfile() or Path(member.name).name != member.name
                for member in members
            ):
                raise RuntimeError("Target Species reference bundle has an unexpected layout.")
            bundle.extractall(staging, filter="data")
        if sha256(staging / target_reference.name) != TARGET_FASTA_SHA256:
            raise RuntimeError("Target Species FASTA checksum mismatch after extraction.")
        if sha256(staging / target_metadata.name) != TARGET_METADATA_SHA256:
            raise RuntimeError("Target Species metadata checksum mismatch after extraction.")
        for name in expected_names:
            os.replace(staging / name, target_dir / name)
    return {
        "status": "INSTALLED", "downloaded": True,
        "reference": str(target_reference.resolve()),
        "metadata": str(target_metadata.resolve()),
        "sha256": TARGET_FASTA_SHA256,
        "source": TARGET_BUNDLE_URL,
        "scope": "public GenBank competitive research reference; not vendor-validated",
    }


def install_target_reference(reference: Path, metadata: Path) -> dict:
    """Install a user-authorized Target Species reference into fixed local paths."""
    reference = reference.expanduser().resolve()
    metadata = metadata.expanduser().resolve()
    if not reference.is_file() or not metadata.is_file():
        raise FileNotFoundError(
            "Both --target-reference and --target-metadata must identify existing files."
        )
    target_dir = ROOT / "references" / "ion_target_species"
    target_dir.mkdir(parents=True, exist_ok=True)
    target_reference = target_dir / "Microbiome_health_panel_reference.fasta"
    target_metadata = target_dir / "target_reference_metadata.tsv"
    if reference != target_reference.resolve():
        shutil.copy2(reference, target_reference)
    if metadata != target_metadata.resolve():
        shutil.copy2(metadata, target_metadata)
    return {
        "status": "INSTALLED",
        "reference": str(target_reference.resolve()),
        "metadata": str(target_metadata.resolve()),
        "sha256": sha256(target_reference),
        "notice": (
            "Installed locally from user-provided files. AntraDrishti does not grant "
            "redistribution rights for this reference."
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--silva", action="store_true", help="install the pinned public SILVA classifier")
    parser.add_argument("--force", action="store_true", help="replace a mismatched existing SILVA classifier")
    parser.add_argument("--public-target", action="store_true", help="install the public competitive Target Species reference")
    parser.add_argument("--force-public-target", action="store_true", help="replace a mismatched installed public Target Species reference")
    parser.add_argument("--target-reference", type=Path, help="licensed Target Species reference FASTA")
    parser.add_argument("--target-metadata", type=Path, help="matching reference-to-species metadata TSV")
    parser.add_argument("--classifier", action="append", default=[], metavar="ID",
                        help="install a catalogue 16S classifier (repeatable; 'all' installs every one)")
    parser.add_argument("--list-classifiers", action="store_true", help="list installable 16S classifiers and exit")
    args = parser.parse_args()
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import gmp_classifiers

    if args.list_classifiers:
        for entry in gmp_classifiers.CLASSIFIERS:
            state = gmp_classifiers.status(entry["id"])
            size = f"{entry['size_mb']} MB" if entry["size_mb"] else "~220 MB"
            print(f"{entry['id']:<24} {state:<17} {size:>8}  {entry['label']}")
        return 0
    if "all" in args.classifier:
        args.classifier = [entry["id"] for entry in gmp_classifiers.CLASSIFIERS]
    for classifier_id in args.classifier:
        if classifier_id not in gmp_classifiers.BY_ID:
            parser.error(f"unknown classifier '{classifier_id}'; use --list-classifiers")
    if not (args.silva or args.public_target or args.target_reference or args.target_metadata or args.classifier):
        args.silva = args.public_target = True
    if bool(args.target_reference) != bool(args.target_metadata):
        parser.error("--target-reference and --target-metadata must be provided together")

    result: dict[str, dict] = {}
    try:
        if args.silva:
            result["silva_classifier"] = install_silva(force=args.force)
        for classifier_id in dict.fromkeys(args.classifier):
            print(f"Installing {classifier_id} ...", file=sys.stderr)
            result[classifier_id] = install_classifier(classifier_id, force=args.force)
        if args.public_target:
            result["target_species_reference"] = install_public_target_reference(
                force=args.force_public_target,
            )
        if args.target_reference and args.target_metadata:
            result["target_species_reference"] = install_target_reference(
                args.target_reference, args.target_metadata,
            )
    except (OSError, RuntimeError) as error:
        print(f"Reference installation failed: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
