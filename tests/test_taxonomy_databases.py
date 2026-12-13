import csv
import json
import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
sys.path.insert(0, str(ROOT))

import gmp_classifiers  # noqa: E402
import gmp_database_manifest  # noqa: E402
from gmp_taxonomy_consensus import run as consensus_run  # noqa: E402
import studio.server as studio_server  # noqa: E402


def _rows(path: Path) -> dict[str, dict]:
    with path.open(encoding="utf-8") as handle:
        return {row["feature_id"]: row for row in csv.DictReader(handle, delimiter="\t")}


class ClassifierCatalogueTest(unittest.TestCase):
    def test_entries_are_pinned_and_unique(self):
        ids = [entry["id"] for entry in gmp_classifiers.CLASSIFIERS]
        self.assertEqual(len(ids), len(set(ids)))
        filenames = [entry["filename"] for entry in gmp_classifiers.CLASSIFIERS]
        self.assertEqual(len(filenames), len(set(filenames)))
        for entry in gmp_classifiers.CLASSIFIERS:
            self.assertRegex(entry["sha256"], r"^[0-9a-f]{64}$", entry["id"])
            self.assertTrue(entry["url"].startswith("https://"), entry["id"])
            self.assertIn(entry["family"], gmp_classifiers.FAMILIES)
            for field in ("release", "license", "citation", "region", "notes"):
                self.assertTrue(entry[field], f"{entry['id']} {field}")

    def test_each_family_has_exactly_one_default(self):
        for family in gmp_classifiers.FAMILIES:
            defaults = [e for e in gmp_classifiers.CLASSIFIERS if e["family"] == family and e["default"]]
            self.assertEqual(len(defaults), 1, family)

    def test_default_silva_keeps_existing_install_path(self):
        self.assertEqual(gmp_classifiers.path_for("silva_138_2"),
                         ROOT / "references" / "silva_classifier.qza")
        self.assertEqual(gmp_classifiers.path_for("gtdb_r220").parent, ROOT / "references" / "classifiers")

    def test_repository_manifest_matches_catalogue_defaults(self):
        manifest = gmp_database_manifest.load_manifest(ROOT / "config" / "databases.yml")
        for family, info in gmp_classifiers.FAMILIES.items():
            default = gmp_classifiers.default_for(family)
            entry = manifest[info["manifest_key"]]
            self.assertEqual(entry["sha256"], default["sha256"], family)
            self.assertEqual((ROOT / entry["path"]).resolve(), gmp_classifiers.path_for(default["id"]).resolve())

    def test_run_manifest_round_trips_through_both_parsers(self):
        base = gmp_database_manifest.load_manifest(ROOT / "config" / "databases.yml")
        with tempfile.TemporaryDirectory() as directory:
            out = gmp_classifiers.write_manifest(
                base, {"silva": "silva_138_human_stool", "gtdb_ssu": "gtdb_r220_human_stool"},
                Path(directory) / "databases.yml")
            parsed = gmp_database_manifest.load_manifest(out)
            with patch.object(gmp_database_manifest, "yaml", None):
                fallback = gmp_database_manifest.load_manifest(out)
        for data in (parsed, fallback):
            self.assertEqual(data["silva_classifier"]["sha256"], gmp_classifiers.get("silva_138_human_stool")["sha256"])
            self.assertEqual(data["gtdb_ssu"]["sha256"], gmp_classifiers.get("gtdb_r220_human_stool")["sha256"])
            self.assertIn("ion_target_species_reference", data)

    def test_verified_uses_and_refreshes_checksum_cache(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "x.qza"
            path.write_bytes(b"classifier bytes")
            digest = gmp_classifiers.sha256(path)
            fake = {**gmp_classifiers.get("gtdb_r220"), "sha256": digest}
            with patch.dict(gmp_classifiers.BY_ID, {"gtdb_r220": fake}), \
                    patch.object(gmp_classifiers, "path_for", return_value=path):
                self.assertEqual(gmp_classifiers.status("gtdb_r220"), "installed")
                self.assertTrue(path.with_name("x.qza.sha256.json").is_file())
                path.write_bytes(b"tampered bytes, different size")
                self.assertEqual(gmp_classifiers.status("gtdb_r220"), "checksum_mismatch")


class MainDatabaseTest(unittest.TestCase):
    def _tables(self, tmp: Path) -> list[str]:
        (tmp / "silva.tsv").write_text(
            "Feature ID\tTaxon\tConfidence\n"
            "a\td__Bacteria; p__Firmicutes; g__Blautia\t0.95\n"
            "b\td__Bacteria; p__Bacteroidota; g__Bacteroides\t0.9\n", encoding="utf-8")
        (tmp / "gtdb.tsv").write_text(
            "Feature ID\tTaxon\tConfidence\n"
            "a\td__Bacteria; p__Bacillota_A; g__Blautia_A\t0.92\n"
            "b\td__Bacteria; p__Bacteroidota; g__Phocaeicola\t0.5\n", encoding="utf-8")
        return [f"gtdb_ssu={tmp/'gtdb.tsv'}", f"silva={tmp/'silva.tsv'}"]

    def test_primary_database_lineage_is_used_and_others_kept(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            consensus_run(self._tables(tmp), tmp / "out", 0.7, primary="gtdb_ssu")
            rows = _rows(tmp / "out" / "consensus_taxonomy.tsv")
            summary = json.loads((tmp / "out" / "taxonomy_consensus_summary.json").read_text())
        self.assertEqual(rows["a"]["consensus_taxonomy"], "d__Bacteria; p__Bacillota_A; g__Blautia_A")
        self.assertEqual(rows["a"]["silva_taxonomy"], "d__Bacteria; p__Firmicutes; g__Blautia")
        self.assertEqual(rows["b"]["consensus_taxonomy"], "Unassigned")  # GTDB below confidence
        self.assertEqual(rows["a"]["taxonomy_source"], "gtdb_ssu")
        self.assertEqual(summary["taxonomy_source"], "gtdb_ssu")
        self.assertEqual(summary["databases"], ["gtdb_ssu", "silva"])

    def test_consensus_columns_are_in_fixed_order_with_silva_first(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            consensus_run(self._tables(tmp), tmp / "out", 0.7)
            header = (tmp / "out" / "consensus_taxonomy.tsv").read_text().splitlines()[0].split("\t")
            rows = _rows(tmp / "out" / "consensus_taxonomy.tsv")
        self.assertLess(header.index("silva_taxonomy"), header.index("gtdb_ssu_taxonomy"))
        # Firmicutes (SILVA) and Bacillota_A (GTDB) are the same phylum; the genera Blautia and
        # Blautia_A are not treated as the same, so the consensus stops at phylum, in SILVA's name.
        self.assertEqual(rows["a"]["consensus_taxonomy"], "d__Bacteria; p__Firmicutes")
        self.assertEqual(rows["a"]["taxonomy_source"], "consensus")

    def test_renamed_phyla_and_greengenes2_tags_agree(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            (tmp / "silva.tsv").write_text(
                "Feature ID\tTaxon\tConfidence\n"
                "a\td__Bacteria; p__Firmicutes; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__Roseburia\t0.99\n"
                "b\td__Bacteria; p__Proteobacteria; c__Gammaproteobacteria\t0.99\n"
                "c\td__Bacteria; p__Actinobacteriota; c__Actinobacteria\t0.99\n"
                "d\td__Bacteria; p__Firmicutes; c__Bacilli\t0.99\n", encoding="utf-8")
            (tmp / "gtdb.tsv").write_text(
                "Feature ID\tTaxon\tConfidence\n"
                "a\td__Bacteria; p__Bacillota_A; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__Roseburia\t0.99\n"
                "b\td__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria\t0.99\n"
                "c\td__Bacteria; p__Actinomycetota; c__Actinomycetia\t0.99\n"
                "d\td__Bacteria; p__Bacteroidota; c__Bacteroidia\t0.99\n", encoding="utf-8")
            (tmp / "gg2.tsv").write_text(
                "Feature ID\tTaxon\tConfidence\n"
                "a\td__Bacteria; p__Bacillota_A_368345; c__Clostridia_258483; o__Lachnospirales; "
                "f__Lachnospiraceae; g__Roseburia\t0.99\n"
                "b\td__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria\t0.99\n"
                "c\td__Bacteria; p__Actinomycetota; c__Actinomycetia\t0.99\n"
                "d\td__Bacteria; p__Bacillota_I; c__Bacilli_A\t0.99\n", encoding="utf-8")
            consensus_run([f"silva={tmp/'silva.tsv'}", f"gtdb_ssu={tmp/'gtdb.tsv'}",
                           f"greengenes2={tmp/'gg2.tsv'}"], tmp / "out", 0.7)
            rows = _rows(tmp / "out" / "consensus_taxonomy.tsv")
        self.assertEqual(rows["a"]["consensus_taxonomy"],
                         "d__Bacteria; p__Firmicutes; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__Roseburia")
        self.assertEqual(rows["a"]["status"], "agreement")
        self.assertEqual(rows["a"]["agreement_count"], "3")
        self.assertEqual(rows["b"]["consensus_taxonomy"], "d__Bacteria; p__Proteobacteria; c__Gammaproteobacteria")
        self.assertEqual(rows["c"]["consensus_taxonomy"], "d__Bacteria; p__Actinobacteriota; c__Actinobacteria")
        # GTDB disagrees at phylum; SILVA and Greengenes2 agree on Firmicutes/Bacilli and decide it.
        self.assertEqual(rows["d"]["consensus_taxonomy"], "d__Bacteria; p__Firmicutes; c__Bacilli")
        self.assertEqual(rows["d"]["status"], "partial_agreement")

    def _three(self, tmp: Path, silva: str, gtdb: str, gg2: str) -> dict:
        for name, taxon in (("silva", silva), ("gtdb", gtdb), ("gg2", gg2)):
            (tmp / f"{name}.tsv").write_text(
                f"Feature ID\tTaxon\tConfidence\na\t{taxon}\t0.99\n", encoding="utf-8")
        consensus_run([f"silva={tmp/'silva.tsv'}", f"gtdb_ssu={tmp/'gtdb.tsv'}",
                       f"greengenes2={tmp/'gg2.tsv'}"], tmp / "out", 0.7)
        return _rows(tmp / "out" / "consensus_taxonomy.tsv")["a"]

    def test_databases_that_stop_early_do_not_block_a_deeper_call(self):
        # Benchmark mock-20, E. coli: SILVA reaches genus, GTDB and Greengenes2 stop at domain.
        with tempfile.TemporaryDirectory() as directory:
            row = self._three(
                Path(directory),
                "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Enterobacterales;"
                "f__Enterobacteriaceae;g__Escherichia-Shigella;s__",
                "d__Bacteria", "d__Bacteria")
        self.assertTrue(row["consensus_taxonomy"].endswith("g__Escherichia-Shigella"))
        self.assertEqual(row["status"], "uncontested")
        self.assertEqual(row["agreement_count"], "1")

    def test_single_database_does_not_extend_to_species(self):
        with tempfile.TemporaryDirectory() as directory:
            row = self._three(
                Path(directory),
                "d__Bacteria; p__Bacillota; g__Staphylococcus; s__",
                "d__Bacteria; p__Bacillota; g__Staphylococcus; s__Staphylococcus nepalensis",
                "d__Bacteria; p__Bacillota; g__Staphylococcus; s__")
        self.assertEqual(row["consensus_taxonomy"], "d__Bacteria; p__Bacillota; g__Staphylococcus")
        self.assertEqual(row["status"], "agreement")

    def test_split_suffixes_above_genus_and_sensu_stricto_agree(self):
        # Benchmark mock-20, Acinetobacter: Greengenes2 order Pseudomonadales_A_660879.
        with tempfile.TemporaryDirectory() as directory:
            row = self._three(
                Path(directory),
                "d__Bacteria;p__Pseudomonadota;c__Gammaproteobacteria;o__Pseudomonadales;"
                "f__Moraxellaceae;g__Acinetobacter;s__",
                "d__Bacteria",
                "d__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Pseudomonadales_A_660879; "
                "f__Moraxellaceae; g__Acinetobacter")
        self.assertEqual(row["consensus_taxonomy"],
                         "d__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Pseudomonadales; "
                         "f__Moraxellaceae; g__Acinetobacter")
        self.assertEqual(row["agreement_count"], "2")
        with tempfile.TemporaryDirectory() as directory:
            row = self._three(Path(directory), "d__Bacteria; f__Clostridiaceae; g__Clostridium_sensu_stricto_1",
                              "d__Bacteria; f__Clostridiaceae; g__Clostridium", "d__Bacteria")
        self.assertEqual(row["consensus_taxonomy"], "d__Bacteria; f__Clostridiaceae; g__Clostridium_sensu_stricto_1")
        self.assertEqual(row["agreement_count"], "2")

    def test_real_disagreement_still_stops_at_the_shared_rank(self):
        # Benchmark mock-20, Bacteroides vulgatus: GTDB says Nonomuraea (outvoted at phylum);
        # SILVA Bacteroides and Greengenes2 Phocaeicola_A disagree, so the call stops at family.
        with tempfile.TemporaryDirectory() as directory:
            row = self._three(
                Path(directory),
                "d__Bacteria;p__Bacteroidota;c__Bacteroidia;o__Bacteroidales;f__Bacteroidaceae;g__Bacteroides",
                "d__Bacteria;p__Actinomycetota;c__Actinomycetes;o__Streptosporangiales;"
                "f__Streptosporangiaceae;g__Nonomuraea",
                "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; "
                "g__Phocaeicola_A")
        self.assertTrue(row["consensus_taxonomy"].endswith("f__Bacteroidaceae"))
        self.assertEqual(row["status"], "partial_agreement")

    def test_empty_rank_names_do_not_count_as_agreement(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            for name in ("silva", "gtdb"):
                (tmp / f"{name}.tsv").write_text(
                    "Feature ID\tTaxon\tConfidence\na\td__Bacteria; p__Bacteroidota; g__\t0.99\n", encoding="utf-8")
            consensus_run([f"silva={tmp/'silva.tsv'}", f"gtdb_ssu={tmp/'gtdb.tsv'}"], tmp / "out", 0.7)
            rows = _rows(tmp / "out" / "consensus_taxonomy.tsv")
        self.assertEqual(rows["a"]["consensus_taxonomy"], "d__Bacteria; p__Bacteroidota")

    def test_unknown_primary_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            with self.assertRaises(ValueError):
                consensus_run(self._tables(tmp), tmp / "out", 0.7, primary="greengenes2")

    def test_pipeline_wires_primary_parameter(self):
        module = (ROOT / "modules" / "generic_16s" / "taxonomy_consensus.nf").read_text()
        self.assertIn("--primary ${params.taxonomy_primary}", module)
        self.assertIn("params.taxonomy_primary = 'consensus'", (ROOT / "nextflow.config").read_text())
        schema = json.loads((ROOT / "nextflow_schema.json").read_text())
        text = json.dumps(schema)
        self.assertIn("taxonomy_primary", text)


class StudioDatabaseSelectionTest(unittest.TestCase):
    def _payload(self, **extra):
        payload = {
            "project_name": "db-test", "analysis_mode": "generic_16s", "read_type": "short",
            "sequence_files": [{"path": "/data/s1_R1.fastq.gz"}, {"path": "/data/s1_R2.fastq.gz"}],
            "silva_classifier": "", "primer_status": "absent",
        }
        payload.update(extra)
        return payload

    def test_selected_installed_database_fills_classifier_and_manifest(self):
        with tempfile.TemporaryDirectory() as directory:
            tmp = Path(directory)
            installed = {cid: tmp / f"{cid}.qza" for cid in gmp_classifiers.BY_ID}
            for path in installed.values():
                path.write_bytes(b"x")
            module = studio_server.classifiers()
            with patch.object(module, "path_for", side_effect=lambda cid: installed[cid]), \
                    patch.object(module, "status", return_value="installed"):
                payload = self._payload(
                    silva_classifier=str(installed["silva_138_2"]),  # restored draft path yields to picker
                    taxonomy_databases={"silva": "silva_138_human_stool", "gtdb_ssu": "gtdb_r220", "greengenes2": ""},
                    taxonomy_primary="gtdb_ssu")
                effective, overrides = studio_server.apply_automatic_defaults(payload)
                self.assertEqual(effective["silva_classifier"], str(installed["silva_138_human_stool"]))
                self.assertEqual(effective["gtdb_ssu_classifier"], str(installed["gtdb_r220"]))
                self.assertNotIn("greengenes2_classifier", overrides)
                run_dir = tmp / "run"
                run_dir.mkdir()
                params = studio_server.create_params(effective, run_dir)
            manifest = gmp_database_manifest.load_manifest(Path(params["database_manifest"]))
        self.assertEqual(params["taxonomy_primary"], "gtdb_ssu")
        self.assertEqual(manifest["gtdb_ssu"]["sha256"], gmp_classifiers.get("gtdb_r220")["sha256"])
        self.assertEqual(manifest["silva_classifier"]["sha256"],
                         gmp_classifiers.get("silva_138_human_stool")["sha256"])

    def test_missing_database_and_unselected_primary_are_reported(self):
        module = studio_server.classifiers()
        with patch.object(module, "status", return_value="not_installed"):
            result = studio_server.validate_payload(self._payload(
                silva_classifier="/data/silva.qza",
                taxonomy_databases={"silva": "silva_138_2", "gtdb_ssu": "gtdb_r220_human_stool"},
                taxonomy_primary="greengenes2"), check_files=True)
        issues = " ".join(result["issues"])
        self.assertIn("is not installed yet", issues)
        self.assertIn("main taxonomy database must also be selected", issues)
        self.assertTrue(any("experimental" in w for w in result["warnings"]))

    def test_v4_only_classifier_warns_for_multi_region_kit(self):
        module = studio_server.classifiers()
        with patch.object(module, "status", return_value="installed"):
            result = studio_server.validate_payload({
                "project_name": "v4", "analysis_mode": "combined_16s_target_panel", "read_type": "short",
                "primer_status": "already_trimmed", "silva_classifier": "/data/silva.qza",
                "ion_target_results": "/data/t.tsv",
                "sequence_files": [{"path": "/data/run.IonCode_0101.fastq"}, {"path": "/data/run.IonCode_0102.fastq"}],
                "taxonomy_databases": {"greengenes2": "greengenes2_2024_09_v4"},
            }, check_files=False)
        self.assertTrue(any("V4 region only" in w for w in result["warnings"]))

    def test_install_rejects_unknown_ids(self):
        with self.assertRaises(ValueError):
            studio_server.launch_database_install({"id": "../../etc/passwd"})

    def test_studio_page_has_database_picker(self):
        html = (ROOT / "studio" / "static" / "index.html").read_text(encoding="utf-8")
        script = (ROOT / "studio" / "static" / "app.js").read_text(encoding="utf-8")
        self.assertIn('id="db-families"', html)
        self.assertIn('name="taxonomy_primary"', html)
        self.assertIn("/api/databases/install", script)
        self.assertIn("taxonomy_databases: selectedDatabases()", script)


if __name__ == "__main__":
    unittest.main()
