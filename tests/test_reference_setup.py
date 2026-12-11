import hashlib
import importlib.util
import io
import json
import tarfile
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location(
    "setup_references", ROOT / "bin" / "setup_references.py"
)
setup_references = importlib.util.module_from_spec(SPEC)
assert SPEC.loader is not None
SPEC.loader.exec_module(setup_references)


class _Response:
    def __init__(self, payload: bytes):
        self.payload = payload
        self.offset = 0
        self.headers = {"Content-Length": str(len(payload))}

    def __enter__(self):
        return self

    def __exit__(self, *_args):
        return False

    def read(self, size: int) -> bytes:
        chunk = self.payload[self.offset:self.offset + size]
        self.offset += len(chunk)
        return chunk


class ReferenceSetupTests(unittest.TestCase):
    def test_silva_download_is_verified_and_installed_atomically(self):
        payload = b"synthetic-qza-for-test"
        digest = hashlib.sha256(payload).hexdigest()
        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "silva_classifier.qza"
            with patch.object(setup_references, "SILVA_SHA256", digest), patch.object(
                setup_references.urllib.request, "urlopen", return_value=_Response(payload)
            ):
                result = setup_references.install_silva(destination)
            self.assertEqual(destination.read_bytes(), payload)
            self.assertEqual(result["status"], "INSTALLED")
            self.assertTrue((destination.parent / "SILVA_ATTRIBUTION.txt").is_file())
            self.assertEqual(list(destination.parent.glob("*.part")), [])

    def test_silva_falls_back_to_github_mirror_and_rejects_bad_copies(self):
        payload = b"synthetic-qza-for-test"
        digest = hashlib.sha256(payload).hexdigest()

        def provider_down(request, *args, **kwargs):
            if request.full_url == setup_references.SILVA_URL:
                raise setup_references.urllib.error.URLError("provider unreachable")
            return _Response(payload)

        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "silva_classifier.qza"
            with patch.object(setup_references, "SILVA_SHA256", digest), patch.object(
                setup_references.urllib.request, "urlopen", side_effect=provider_down
            ):
                result = setup_references.install_silva(destination)
            self.assertEqual(result["source"], setup_references.SILVA_MIRROR_URL)
            self.assertEqual(destination.read_bytes(), payload)
            self.assertIn("github.com/metagenomicsgod/AntraDrishti/releases", setup_references.SILVA_MIRROR_URL)

        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "silva_classifier.qza"
            with patch.object(setup_references, "SILVA_SHA256", digest), patch.object(
                setup_references.urllib.request, "urlopen", side_effect=lambda *a, **k: _Response(b"tampered")
            ), self.assertRaisesRegex(RuntimeError, "any source"):
                setup_references.install_silva(destination)
            self.assertFalse(destination.exists())
            self.assertEqual(list(destination.parent.glob("*.part")), [])

    def test_existing_verified_silva_is_reused(self):
        payload = b"already-installed"
        digest = hashlib.sha256(payload).hexdigest()
        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "silva_classifier.qza"
            destination.write_bytes(payload)
            with patch.object(setup_references, "SILVA_SHA256", digest):
                result = setup_references.install_silva(destination)
            self.assertEqual(result["status"], "READY")
            self.assertFalse(result["downloaded"])

    def test_mismatched_existing_silva_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            destination = Path(directory) / "silva_classifier.qza"
            destination.write_bytes(b"wrong")
            with self.assertRaisesRegex(RuntimeError, "checksum mismatch"):
                setup_references.install_silva(destination)

    def test_target_install_requires_both_local_files(self):
        with tempfile.TemporaryDirectory() as directory:
            reference = Path(directory) / "target.fasta"
            reference.write_text(">ref\nACGT\n", encoding="utf-8")
            with self.assertRaises(FileNotFoundError):
                setup_references.install_target_reference(
                    reference, Path(directory) / "missing.tsv"
                )

    def test_public_target_bundle_is_verified_and_extracted(self):
        files = {
            "Microbiome_health_panel_reference.fasta": b">GCA_1:contig\nACGT\n",
            "target_reference_metadata.tsv": b"reference_id\tspecies_name\tamplicon_count\nGCA_1:contig\tExample species\t1\n",
            "SOURCE_ASSEMBLIES.tsv": b"assembly_accession\tspecies\nGCA_1\tExample species\n",
            "REFERENCE_PROVENANCE.json": json.dumps({"assemblies": 1}).encode(),
            "README.txt": b"Synthetic test bundle\n",
        }
        stream = io.BytesIO()
        with tarfile.open(fileobj=stream, mode="w:gz") as bundle:
            for name, payload in files.items():
                info = tarfile.TarInfo(name)
                info.size = len(payload)
                bundle.addfile(info, io.BytesIO(payload))
        archive = stream.getvalue()
        with tempfile.TemporaryDirectory() as directory, patch.object(
            setup_references, "ROOT", Path(directory)
        ), patch.object(
            setup_references, "TARGET_BUNDLE_SHA256", hashlib.sha256(archive).hexdigest()
        ), patch.object(
            setup_references, "TARGET_FASTA_SHA256",
            hashlib.sha256(files["Microbiome_health_panel_reference.fasta"]).hexdigest(),
        ), patch.object(
            setup_references, "TARGET_METADATA_SHA256",
            hashlib.sha256(files["target_reference_metadata.tsv"]).hexdigest(),
        ), patch.object(
            setup_references.urllib.request, "urlopen", return_value=_Response(archive)
        ):
            result = setup_references.install_public_target_reference()
            target_dir = Path(directory) / "references" / "ion_target_species"
            self.assertEqual(result["status"], "INSTALLED")
            for name, payload in files.items():
                self.assertEqual((target_dir / name).read_bytes(), payload)


if __name__ == "__main__":
    unittest.main()
