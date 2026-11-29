import csv
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

from gmp_panel_overlay import run
from gmp_target_wide import run as run_target_wide


class PanelOverlayTests(unittest.TestCase):
    def test_overlay_flags_panel_species_and_keeps_full_table_context(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            taxonomy = tmp / "taxonomy.tsv"
            taxonomy.write_text(
                "feature_id\tconsensus_taxonomy\n"
                "A\td__Bacteria; p__Pseudomonadota; g__Escherichia; s__coli\n"
                "B\td__Bacteria; p__Bacillota; g__Example; s__beneficialis\n",
                encoding="utf-8",
            )
            table = tmp / "table.tsv"
            table.write_text("feature_id\tS1\tS2\nA\t10\t0\nB\t90\t100\n", encoding="utf-8")
            summary = run(
                taxonomy, table,
                ROOT / "references" / "ion_target_species" / "panel_species.tsv",
                tmp / "out",
            )
            self.assertEqual(summary["panel_labels_supported_in_cohort"], 1)
            self.assertTrue(summary["all_other_taxa_retained"])
            with (tmp / "out" / "panel_species_detection.tsv").open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            ecoli = [row for row in rows if row["vendor_species_name"] == "Escherichia coli"]
            self.assertEqual(len(ecoli), 2)
            self.assertEqual(ecoli[0]["detected"], "true")
            self.assertEqual(ecoli[1]["detected"], "false")
            self.assertEqual(ecoli[0]["species"], "Escherichia coli")
            self.assertEqual(ecoli[0]["raw_count"], "10")
            self.assertEqual(ecoli[0]["normalized_count"], "0.10000000")
            self.assertEqual(ecoli[0]["present"], "true")
            self.assertEqual(len(rows), 146)

            metadata = tmp / "metadata.csv"
            metadata.write_text(
                "library_id,biological_sample_id,marker_type\n"
                "S1,SAMPLE1,16s\nS2,SAMPLE2,16s\n",
                encoding="utf-8",
            )
            run_target_wide(
                [tmp / "out" / "panel_species_detection.tsv"], metadata,
                tmp / "target_wide.tsv", tmp / "target_raw.tsv",
            )
            with (tmp / "target_raw.tsv").open(encoding="utf-8") as handle:
                matrix = list(csv.reader(handle, delimiter="\t"))
            ecoli_matrix = next(row for row in matrix if row[0] == "Escherichia coli")
            self.assertEqual(matrix[0], ["feature_id", "S1", "S2"])
            self.assertEqual(ecoli_matrix[1:], ["10.0", "0.0"])


if __name__ == "__main__":
    unittest.main()
