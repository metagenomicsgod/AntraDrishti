import argparse
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "benchmarks"))

import score_mock as sm  # noqa: E402

SYN = sm.load_synonyms(ROOT / "benchmarks" / "genus_synonyms.tsv")


class NameTest(unittest.TestCase):
    def test_database_decorations_are_removed(self):
        self.assertEqual(sm.normalise("Clostridium sensu stricto 1"), "clostridium")
        self.assertEqual(sm.normalise("Clostridium_sensu_stricto_1"), "clostridium")
        self.assertEqual(sm.normalise("Clostridium_P"), "clostridium")
        self.assertEqual(sm.normalise("Bacillota_A_368345"), "bacillota")
        self.assertEqual(sm.normalise("Prevotella_9"), "prevotella")

    def test_genus_and_species_from_each_database_style(self):
        silva123 = "D_0__Bacteria;D_1__Proteobacteria;D_2__G;D_3__E;D_4__E;D_5__Escherichia-Shigella;D_6__Escherichia coli"
        silva138 = "d__Bacteria;p__Proteobacteria;c__G;o__E;f__E;g__Escherichia-Shigella;s__Escherichia_coli"
        gtdb = "d__Bacteria;p__Pseudomonadota;c__G;o__E;f__E;g__Escherichia;s__Escherichia coli"
        gg2 = "d__Bacteria; p__Pseudomonadota_566286; c__G; o__E; f__E; g__Escherichia_710834; s__Escherichia coli"
        for taxon in (silva123, silva138, gtdb, gg2):
            self.assertEqual(sm.rank_name(taxon, "genus", SYN), "escherichia", taxon)
            self.assertEqual(sm.rank_name(taxon, "species", SYN), "escherichia coli", taxon)

    def test_missing_or_ambiguous_ranks_are_unassigned(self):
        self.assertEqual(sm.rank_name("d__Bacteria;p__Firmicutes;c__Clostridia", "genus", SYN), sm.UNASSIGNED)
        self.assertEqual(sm.rank_name("D_0__Bacteria;D_1__D;D_2__D;D_3__D;D_4__D;D_5__Deinococcus;Ambiguous_taxa",
                                      "species", SYN), sm.UNASSIGNED)
        self.assertEqual(sm.rank_name("g__Lachnospiraceae;s__", "species", SYN), sm.UNASSIGNED)

    def test_synonym_groups_join_renamed_genera(self):
        self.assertEqual(sm.rank_name("g__Propionibacterium;s__Propionibacterium acnes", "species", SYN), "cutibacterium acnes")
        self.assertEqual(sm.rank_name("g__Cutibacterium;s__Cutibacterium acnes", "species", SYN), "cutibacterium acnes")


class ScoreTest(unittest.TestCase):
    def test_detection_and_bray_curtis(self):
        observed = {"a": 0.5, "b": 0.3, "x": 0.0005, sm.UNASSIGNED: 0.1995}
        expected = {"a": 0.5, "b": 0.25, "c": 0.25}
        at_zero = sm.detection(observed, expected, 0.0)
        self.assertEqual((at_zero["tp"], at_zero["fp"], at_zero["fn"]), (2, 1, 1))
        at_threshold = sm.detection(observed, expected, 0.001)
        self.assertEqual((at_threshold["tp"], at_threshold["fp"]), (2, 0))
        self.assertAlmostEqual(sm.bray_curtis({"a": 1.0}, {"a": 1.0}), 0.0)
        self.assertAlmostEqual(sm.bray_curtis({"a": 1.0}, {"b": 1.0}), 1.0)
        self.assertAlmostEqual(sm.bray_curtis(observed, expected), 1 - (0.5 + 0.25))

    def test_sequence_matching_exact_one_mismatch_and_reverse_strand(self):
        ref = "GGGG" + "ACGTTGCAAC" * 6 + "TTTT"
        exact = ref[4:44]
        one_off = exact[:20] + ("A" if exact[20] != "A" else "C") + exact[21:]
        self.assertEqual(sm.best_mismatch(exact, [ref]), 0)
        self.assertEqual(sm.best_mismatch(sm.revcomp(exact), [ref]), 0)
        self.assertEqual(sm.best_mismatch(one_off, [ref]), 1)
        self.assertIsNone(sm.best_mismatch("C" * 40, [ref]))

    def test_end_to_end_score(self):
        with tempfile.TemporaryDirectory() as directory:
            d = Path(directory)
            ref_a = "AAAACCCCGGGGTTTTACGTACGTAAAACCCCGGGGTTTT"
            ref_b = "TTTTGGGGCCCCAAAATGCATGCATTTTGGGGCCCCAAAA"
            (d / "table.tsv").write_text("# Constructed from biom file\n#OTU ID\tmock\nf1\t60\nf2\t30\nf3\t10\n")
            (d / "tax.tsv").write_text(
                "feature_id\tconsensus_taxonomy\n"
                "f1\td__Bacteria;g__Escherichia-Shigella;s__Escherichia_coli\n"
                "f2\td__Bacteria;g__Cutibacterium;s__Cutibacterium acnes\n"
                "f3\td__Bacteria;p__Firmicutes\n")
            (d / "expected.tsv").write_text(
                "Taxonomy\tmock.1\n"
                "D_0__Bacteria;D_1__P;D_2__C;D_3__O;D_4__F;D_5__Escherichia-Shigella;D_6__Escherichia coli\t0.5\n"
                "D_0__Bacteria;D_1__P;D_2__C;D_3__O;D_4__F;D_5__Propionibacterium;D_6__Propionibacterium acnes\t0.5\n")
            (d / "expected.fasta").write_text(f">A\n{ref_a}\n>B\n{ref_b}\n")
            with zipfile.ZipFile(d / "rep.qza", "w") as archive:
                archive.writestr("uuid/data/dna-sequences.fasta",
                                 f">f1\n{ref_a[2:30]}\n>f2\n{ref_b[2:30]}\n>f3\n{'C' * 28}\n")
            args = argparse.Namespace(
                label="test", table=str(d / "table.tsv"), sample="mock", taxonomy=str(d / "tax.tsv"),
                taxonomy_column="consensus_taxonomy", expected_taxonomy=str(d / "expected.tsv"),
                expected_sample=None, rep_seqs=str(d / "rep.qza"), expected_sequences=str(d / "expected.fasta"),
                synonyms=str(ROOT / "benchmarks" / "genus_synonyms.tsv"), thresholds=[0.0])
            result = sm.score(args)
            genus = result["ranks"]["genus"]
            self.assertEqual(genus["detection"][0]["f1"], 1.0)
            self.assertAlmostEqual(genus["unassigned_fraction"], 0.1)
            self.assertAlmostEqual(genus["bray_curtis"], 1 - (0.5 + 0.3))
            self.assertEqual(result["ranks"]["species"]["detection"][0]["tp"], 2)
            seqs = result["sequences"]
            self.assertEqual((seqs["expected_recovered_exactly"], seqs["spurious_asvs"]), (2, 1))
            self.assertAlmostEqual(seqs["reads_in_exact_asvs"], 0.9)


if __name__ == "__main__":
    unittest.main()
