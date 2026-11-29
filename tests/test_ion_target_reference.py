import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from gmp_ion_reference import read_catalogue, validate
from gmp_target_mapping import run as target_mapping_run


class IonTargetReferenceTests(unittest.TestCase):
    def test_shipped_catalogue_contains_73_unique_table_labels(self):
        rows, aliases = read_catalogue(
            ROOT / "references" / "ion_target_species" / "panel_species.tsv"
        )
        self.assertEqual(len(rows), 73)
        self.assertEqual(rows[0]["vendor_species_name"], "Akkermansia muciniphila")
        self.assertEqual(rows[-1]["vendor_species_name"], "Cloacibacillus porcorum")
        self.assertEqual(aliases["cutibacterium acnes"], "Propionibacterium acnes")
        self.assertEqual(
            aliases["propionibacterium acnes (cutibacterium acnes)"],
            "Propionibacterium acnes",
        )

    def test_reference_validator_requires_complete_fasta_metadata_mapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            catalogue = tmp / "catalogue.tsv"
            catalogue.write_text(
                "panel_order\tvendor_species_name\taccepted_species_name\tambiguity_group\tnotes\n"
                "1\tSpecies alpha\tSpecies alpha\t\t\n"
                "2\tSpecies beta\tSpecies beta\t\t\n",
                encoding="utf-8",
            )
            reference = tmp / "reference.fasta"
            reference.write_text(">refA\nACGT\n>refB\nTGCA\n", encoding="utf-8")
            metadata = tmp / "metadata.tsv"
            metadata.write_text(
                "reference_id\tspecies_name\ttaxid\tamplicon_count\tambiguity_group\n"
                "refA\tSpecies alpha\t1\t1\t\n"
                "refB\tSpecies beta\t2\t2\t\n",
                encoding="utf-8",
            )
            summary = validate(reference, metadata, catalogue, tmp / "validation")
            self.assertEqual(summary["status"], "PASS")
            self.assertEqual(summary["represented_panel_labels"], 2)

            metadata.write_text(
                "reference_id\tspecies_name\ttaxid\tamplicon_count\tambiguity_group\n"
                "refA\tSpecies alpha\t1\t1\t\n",
                encoding="utf-8",
            )
            summary = validate(reference, metadata, catalogue, tmp / "invalid")
            self.assertEqual(summary["status"], "FAIL")
            self.assertGreaterEqual(summary["errors"], 1)
            self.assertGreaterEqual(summary["warnings"], 1)

    def test_mapping_rejects_off_panel_species(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "idxstats.tsv").write_text("refA\t100\t20\t0\n", encoding="utf-8")
            (tmp / "metadata.tsv").write_text(
                "reference_id\tspecies_name\ttaxid\tamplicon_count\tambiguity_group\n"
                "refA\tSpecies outside panel\t1\t1\t\n",
                encoding="utf-8",
            )
            catalogue = ROOT / "references" / "ion_target_species" / "panel_species.tsv"
            with self.assertRaisesRegex(ValueError, "outside the verified panel"):
                target_mapping_run(
                    tmp / "idxstats.tsv", tmp / "metadata.tsv", "L1", "S1",
                    tmp / "report.tsv", 10, 0.01, catalogue,
                )

    def test_mapping_aggregates_scaffolds_and_uses_off_panel_decoys(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            catalogue = tmp / "catalogue.tsv"
            catalogue.write_text(
                "panel_order\tvendor_species_name\taccepted_species_name\tambiguity_group\tnotes\n"
                "1\tSpecies alpha\tSpecies alpha\t\t\n"
                "2\tSpecies beta\tSpecies beta\t\t\n",
                encoding="utf-8",
            )
            (tmp / "idxstats.tsv").write_text(
                "alpha1\t100\t12\t0\nalpha2\t100\t8\t0\ndecoy1\t100\t80\t0\n",
                encoding="utf-8",
            )
            (tmp / "metadata.tsv").write_text(
                "reference_id\tspecies_name\tamplicon_count\treportable\n"
                "alpha1\tSpecies alpha\t1\ttrue\n"
                "alpha2\tSpecies alpha\t1\ttrue\n"
                "decoy1\tSpecies outside panel\t1\tfalse\n",
                encoding="utf-8",
            )
            target_mapping_run(
                tmp / "idxstats.tsv", tmp / "metadata.tsv", "L1", "S1",
                tmp / "report.tsv", 10, 0.01, catalogue, tmp / "summary.json",
            )
            with (tmp / "report.tsv").open(newline="", encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 2)
            self.assertEqual(rows[0]["species_name"], "Species alpha")
            self.assertEqual(rows[0]["mapped_reads"], "20")
            self.assertEqual(rows[0]["mapped_fraction"], "0.20000000")
            self.assertEqual(rows[1]["detected"], "false")
            self.assertIn("unavailable", rows[1]["warning"])
            import json
            summary = json.loads((tmp / "summary.json").read_text(encoding="utf-8"))
            self.assertEqual(summary["competitive_decoy_mapped_reads"], 80)
            self.assertEqual(summary["panel_mapped_reads"], 20)


if __name__ == "__main__":
    unittest.main()
