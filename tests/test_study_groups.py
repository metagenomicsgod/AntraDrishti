import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import gmp_group_summary as groups_module  # noqa: E402
from studio.metadata_import import import_metadata  # noqa: E402


def write(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")


class GroupSummaryTest(unittest.TestCase):
    def build_results(self, root: Path) -> None:
        samples = ["S1", "S2", "S3", "S4", "S5"]
        depth = {"S1": 5000, "S2": 4000, "S3": 50, "S4": 6000, "S5": 3000}
        write(root / "16s/sample_read_totals.tsv",
              "sample_id\tfeature_table_read_count\n" + "".join(f"{s}_16S\t{depth[s]}\n" for s in samples))
        rows = ["sample_id\trank\ttaxon\tread_count\trelative_abundance_percent"]
        for s in samples:
            share = 70.0 if s in {"S1", "S2"} else 20.0
            rows += [f"{s}_16S\tgenus\tBacteroides\t0\t{share}", f"{s}_16S\tgenus\tPrevotella\t0\t{100 - share}",
                     f"{s}_16S\tphylum\tBacteroidota\t0\t100"]
        write(root / "16s/taxonomy_rank_abundance.tsv", "\n".join(rows) + "\n")
        header = "#OTU ID\t" + "\t".join(f"{s}_16S" for s in samples)
        write(root / "16s/feature_table.tsv", "# Constructed from biom file\n" + header + "\n"
              + "asv1\t" + "\t".join(str(depth[s] // 2) for s in samples) + "\n"
              + "asv2\t" + "\t".join(str(depth[s] - depth[s] // 2) for s in samples) + "\n")
        libraries = [f"{s}_TARGET_SPECIES" for s in samples]
        write(root / "target/target_species_raw_counts.tsv",
              "feature_id\t" + "\t".join(libraries) + "\n"
              "Akkermansia muciniphila\t900\t0\t1100\t1200\t1500\n"
              "Prevotella copri\t300\t2000\t0\t0\t0\n")
        write(root / "target/target_species_wide.tsv",
              "feature_id\t" + "\t".join(libraries) + "\n"
              "Akkermansia muciniphila\t0.75\t0\t1\t1\t1\n"
              "Prevotella copri\t0.25\t1\t0\t0\t0\n")
        write(root / "function/tables/metacyc_pathway_abundance_annotated.tsv",
              "pathway\tdescription\t" + "\t".join(f"{s}_16S" for s in samples) + "\n"
              "PWY-A\tpathway A\t10\t10\t10\t1\t1\n"
              "PWY-B\tpathway B\t1\t1\t1\t10\t10\n")

    def test_groups_are_ordered_and_low_depth_libraries_left_out(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results"
            self.build_results(root)
            metadata = Path(tmp) / "metadata.csv"
            # Sheet order puts Treated first; "control " spelling variants must merge.
            write(metadata, "sample_id,group,control_type\nS4,Treated,sample\nS1,Control,sample\nS2,control ,sample\n"
                            "S3,Control,sample\nS5,Treated,sample\nNTC,,negative_control\n")
            output = Path(tmp) / "out"
            summary = groups_module.run(root, metadata, output, "group", None, 1000, 1000, 17)
            html = (output / "group_summary.html").read_text(encoding="utf-8")
            function_page = (output / "group_function.html").read_text(encoding="utf-8")
            sixteen_page = (output / "group_16s.html").read_text(encoding="utf-8")
            genus_table = (output / "group_16s_genus.tsv").read_text(encoding="utf-8")
            target_page = (output / "group_target.html").read_text(encoding="utf-8")
            grouped_function = (output / "picrust2_functional_profile.html").read_text(encoding="utf-8")
            import zipfile
            with zipfile.ZipFile(output / "group_summary.xlsx") as workbook:
                self.assertIsNone(workbook.testzip())
                book_xml = workbook.read("xl/workbook.xml").decode("utf-8")
                sheet_xml = "".join(workbook.read(name).decode("utf-8") for name in workbook.namelist() if name.startswith("xl/worksheets/"))
        # Excel workbook: every group table, numeric cells, evidence wording kept.
        self.assertEqual(summary["workbook"], "group_summary.xlsx")
        for sheet in ("About", "Sample groups", "16S genus by group", "16S alpha by sample", "16S MetaCyc by group"):
            self.assertIn(f'name="{sheet}"', book_xml)
        self.assertIn("Predicted functional potential (PICRUSt2, from 16S)", sheet_xml)
        self.assertRegex(sheet_xml, r'<c r="C2"><v>[0-9.]+</v></c>')
        # Figures and tables carry download hooks; heat-coloured tables carry a colour scale.
        self.assertIn('data-export-name="Mean genus composition per group"', sixteen_page)
        # Per-sample composition lives in the Taxonomic composition explorer (grouped there), not twice.
        self.assertNotIn("Genus composition per sample", sixteen_page)
        self.assertIn("Taxonomic composition explorer", sixteen_page)
        self.assertIn('data-export-name="16S genus by group"', sixteen_page)
        self.assertIn('class="heat-scale"', sixteen_page)
        self.assertIn("Colour scale", function_page)
        self.assertIn("data-print-page", sixteen_page)
        self.assertIn('href="group_summary.xlsx"', sixteen_page)
        # The per-sample Target heatmap is an exportable figure with its scale drawn inside it.
        self.assertIn('<svg viewBox', target_page.split('data-export-name="Target Species per-sample heatmap by study group"')[0][-400:])
        self.assertIn("Colour scale: within-library abundance (%)", target_page)
        # Per-sample charts mark each group with ONE labelled bar spanning its samples, not one tick per sample.
        self.assertIn("Treated (n=2)", target_page)
        self.assertEqual(target_page.count('class="group-band"'), 2)
        # The PICRUSt2 page is redrawn here with samples grouped under group bands; the report embeds that copy.
        self.assertEqual(summary["function_views"], {"picrust2": "picrust2_functional_profile.html"})
        self.assertIn('class="group-band"', grouped_function)
        self.assertLess(grouped_function.index('"S4_16S"'), grouped_function.index('"S1_16S"'))  # Treated first (sheet order)
        # One page per analysis, embedded in that analysis's report tab.
        self.assertEqual(summary["pages"], {"sixteen_s": "group_16s.html", "target_species": "group_target.html",
                                            "functions": "group_function.html"})
        self.assertIn("16S community by group", sixteen_page)
        self.assertNotIn("Target Species by group", sixteen_page)
        self.assertIn("Predicted functional potential (PICRUSt2, from 16S)", function_page)
        self.assertEqual([g["name"] for g in summary["groups"]], ["Treated", "Control"])
        self.assertEqual(summary["sample_order"], ["S4", "S5", "S1", "S2", "S3"])
        self.assertEqual(summary["sections"]["sixteen_s"]["excluded_low_depth"], ["S3_16S"])
        self.assertEqual(summary["sections"]["target_species"]["not_assessable"], [])
        self.assertIn("Predicted functional potential (PICRUSt2, from 16S)", html)
        self.assertIn("not a statistical test", html)
        self.assertIn("Treated_mean_percent\tControl_mean_percent", genus_table)
        # Control mean Bacteroides = (70 + 70) / 2 because S3 (50 reads) is excluded.
        self.assertIn("Bacteroides\t20.0000\t70.0000", genus_table)

    def test_inputs_inside_symlinked_folders_are_found(self):
        # Nextflow stages a process's output folder (PICRUSt2's picrust2/) as a symlink.
        with tempfile.TemporaryDirectory() as tmp:
            source = Path(tmp) / "published"
            self.build_results(source)
            root = Path(tmp) / "group_inputs"
            root.mkdir()
            for index, folder in enumerate(sorted(p for p in source.iterdir() if p.is_dir())):
                (root / f"input{index:02d}").mkdir()
                try:
                    (root / f"input{index:02d}" / folder.name).symlink_to(folder, target_is_directory=True)
                except OSError:
                    self.skipTest("symlinks are not available here")
            (root / "loop").symlink_to(root, target_is_directory=True)  # a cycle must not hang the search
            metadata = Path(tmp) / "metadata.csv"
            write(metadata, "sample_id,group\nS1,A\nS2,A\nS3,A\nS4,B\nS5,B\n")
            summary = groups_module.run(root, metadata, Path(tmp) / "out", "group", None, 1000, 1000, 17)
        self.assertEqual([f["label"] for f in summary["sections"]["functions"]], ["16S MetaCyc pathways"])
        self.assertEqual(summary["function_views"], {"picrust2": "picrust2_functional_profile.html"})
        self.assertEqual(summary["sections"]["sixteen_s"]["status"], "AVAILABLE")

    def test_target_absence_is_not_counted_for_low_panel_depth(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results"
            self.build_results(root)
            write(root / "target/S2/target_species_mapping_summary.json",
                  json.dumps({"library_id": "S2_TARGET_SPECIES", "panel_mapped_reads": 120,
                              "missing_panel_labels": ["Clostridium difficile"]}))
            metadata = Path(tmp) / "metadata.csv"
            write(metadata, "sample_id,group\nS1,A\nS2,A\nS3,A\nS4,B\nS5,B\n")
            groups = groups_module.Groups(metadata, "group")
            target = groups_module.summarise_target(root, groups, 1000)
        self.assertIn("S2_TARGET_SPECIES", target["not_assessable"])
        copri = next(row for row in target["species"] if row["species"] == "Prevotella copri")
        # S2 has the reads but is below depth, so group A counts only S1 and S3.
        self.assertEqual(copri["groups"]["A"], {"detected": 1, "n": 2, "mean_percent": 12.5})
        self.assertEqual(target["labels_without_reference"], ["Clostridium difficile"])

    def test_no_group_values_is_reported_not_invented(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "results"
            self.build_results(root)
            metadata = Path(tmp) / "metadata.csv"
            write(metadata, "sample_id,group\nS1,\nS2,\n")
            summary = groups_module.run(root, metadata, Path(tmp) / "out", "group", None, 1000, 1000, 17)
        self.assertEqual(summary["status"], "NOT_AVAILABLE")
        self.assertEqual(summary["groups"], [])


class MetadataGroupImportTest(unittest.TestCase):
    FILES = [{"path": f"/data/{name}.fastq.gz", "sample_id": name} for name in ("A1", "A2", "B1", "B2", "C1")]

    def import_sheet(self, text: str, group_column: str = "") -> dict:
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "sheet.tsv"
            table.write_text(text, encoding="utf-8")
            return import_metadata(table, [dict(item) for item in self.FILES], "generic_16s", group_column)

    def test_study_group_header_alias_is_recognised(self):
        result = self.import_sheet("Sample\tStudy Group\nA1\tCase\nB1\tControl\nA2\tCase\nB2\tControl\n")
        self.assertEqual(result["group_column"], "Study Group")
        self.assertEqual(result["group_source"], "column")
        self.assertEqual(result["group_sizes"], {"Case": 2, "Control": 2})

    def test_unnamed_group_column_is_detected_and_rows_are_kept_together(self):
        sheet = ("Sample\tVisit code\tTB category\tAge\n"
                 "A1\tV1\tLatent\t31\nB1\tV2\tHealthy\t40\nA2\tV3\tlatent \t29\nB2\tV4\tHealthy\t35\nC1\tV5\tLatent\t50\n")
        result = self.import_sheet(sheet)
        self.assertEqual(result["group_column"], "TB category")
        self.assertEqual(result["group_source"], "detected")
        self.assertEqual(result["group_sizes"], {"Latent": 3, "Healthy": 2})
        self.assertEqual([row["group"] for row in result["metadata"]], ["Latent", "Latent", "Latent", "Healthy", "Healthy"])
        self.assertTrue(any("'TB category' was used as the study group" in warning for warning in result["warnings"]))
        columns = [item["column"] for item in result["group_candidates"]]
        self.assertNotIn("Age", columns)
        self.assertNotIn("Visit code", columns)

    def test_user_can_choose_or_clear_the_group_column(self):
        sheet = "Sample\tGroup\tSex\nA1\tCase\tMale\nB1\tControl\tFemale\nA2\tCase\tFemale\nB2\tControl\tMale\n"
        chosen = self.import_sheet(sheet, "sex")
        self.assertEqual(chosen["group_column"], "Sex")
        self.assertEqual(chosen["group_source"], "selected")
        self.assertEqual(chosen["group_sizes"], {"Male": 2, "Female": 2})
        cleared = self.import_sheet(sheet, "__none__")
        self.assertEqual(cleared["group_column"], "")
        self.assertEqual({row["group"] for row in cleared["metadata"]}, {""})
        with self.assertRaises(ValueError):
            self.import_sheet(sheet, "Missing column")

    def test_small_groups_are_flagged(self):
        result = self.import_sheet("Sample\tGroup\nA1\tCase\nA2\tCase\nB1\tControl\nB2\tControl\nC1\tControl\n")
        self.assertTrue(any("fewer than 3" in warning and "Case (2)" in warning for warning in result["warnings"]))


if __name__ == "__main__":
    unittest.main()
