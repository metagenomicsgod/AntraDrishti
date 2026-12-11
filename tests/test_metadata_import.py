import tempfile
import unittest
import zipfile
from pathlib import Path

from studio.metadata_import import import_metadata, parse_table
from studio.server import build_samplesheet


class SmartMetadataImportTest(unittest.TestCase):
    def test_barcode_sheet_matches_ion_fastqs_and_infers_parenthesized_group(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "mapping.csv"
            table.write_text("S.No.,Sample,Barcode\n3,2 (T),103\n4,2 (S),104\n", encoding="utf-8")
            files = [
                {"path": "/data/run.IonCode_0103.fastq", "marker_type": "16s"},
                {"path": "/data/run.IonCode_0104.fastq", "marker_type": "16s"},
            ]
            result = import_metadata(table, files, "ion_ampliseq_microbiome_health")
        self.assertEqual(result["matched_files"], 2)
        self.assertEqual([item["sample_id"] for item in result["sequence_files"]], ["2", "2"])
        self.assertEqual([item["marker_type"] for item in result["sequence_files"]], ["target_species", "16s"])
        rows = {row["sample_id"]: row for row in result["metadata"]}
        self.assertEqual(rows["2"]["subject_id"], "2")
        self.assertEqual(rows["2"]["group"], "")
        self.assertTrue(any("combined-panel libraries" in warning for warning in result["warnings"]))
        libraries, issues = build_samplesheet({
            "project_name": "paired-ion",
            "analysis_mode": "ion_ampliseq_microbiome_health",
            "read_type": "short",
            "primer_status": "absent",
            "sequence_files": result["sequence_files"],
        })
        self.assertEqual(issues, [])
        self.assertEqual({row["marker_type"] for row in libraries}, {"16s", "target_species"})
        self.assertEqual({row["platform"] for row in libraries}, {"iontorrent"})
        self.assertEqual({row["sample_id"] for row in libraries}, {"2"})

    def test_lab_sheet_with_barcodes_type_and_separate_barcode_blocks_pairs_by_sample_id(self):
        # Layout from a real 64-library chip: Target barcodes 101-104, 16S barcodes 133-136,
        # paired by Sample ID (not consecutive barcodes); "Sample Name" repeats per pool.
        header = "S.No\tSample ID\tGroup\tBarcodes\tWell\tSample Name\tLib\tType\tGender\n"
        rows = []
        for number, (sample, group) in enumerate([("SUBJ99", "Latent"), ("SUBJ137", "Latent"),
                                                  ("SUBJ213", "Healthy"), ("SUBJ29", "0M")], start=1):
            rows.append(f"{number}\t{sample}\t{group}\t{100 + number}\t{sample}\tS{number} (1:500)\t5.0\tTargeted\tMale\n")
            rows.append(f"{number + 32}\t{sample}\t{group}\t{132 + number}\t{sample}\tS{number} (1:500)\t5.0\t16S\tMale\n")
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "chip.tsv"
            table.write_text(header + "".join(rows), encoding="utf-8")
            files = [{"path": f"/data/IonCode_0{barcode}_R_2026_12_08_user_Chip-02.bam"}
                     for barcode in (101, 102, 103, 104, 133, 134, 135, 136)]
            _, columns, ignored = parse_table(table)
            result = import_metadata(table, files, "combined_16s_target_panel")
        self.assertEqual(set(columns), {"sample_id", "group", "barcode", "marker_type", "sex"})
        self.assertIn("Sample Name", ignored)
        self.assertEqual(result["matched_files"], 8)
        self.assertEqual(result["ion_pairing"], {"complete_samples": 4, "incomplete_samples": []})
        by_barcode = {item["barcode"]: (item["sample_id"], item["marker_type"]) for item in result["sequence_files"]}
        self.assertEqual(by_barcode["101"], ("subj99", "target_species") if by_barcode["101"][0].islower() else ("SUBJ99", "target_species"))
        self.assertEqual(by_barcode["133"][0], by_barcode["101"][0])
        self.assertEqual(by_barcode["133"][1], "16s")
        self.assertEqual(by_barcode["136"][0], by_barcode["104"][0])
        groups = {row["sample_id"].upper(): row["group"] for row in result["metadata"]}
        self.assertEqual(groups["SUBJ213"], "Healthy")
        self.assertEqual(groups["SUBJ29"], "0M")
        self.assertFalse(any("(1:500)" in row.get("notes", "") for row in result["metadata"]))

    def test_minimal_xlsx_is_read_without_external_excel_dependency(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "metadata.xlsx"
            with zipfile.ZipFile(path, "w") as book:
                book.writestr("xl/workbook.xml", """<workbook xmlns='http://schemas.openxmlformats.org/spreadsheetml/2006/main' xmlns:r='http://schemas.openxmlformats.org/officeDocument/2006/relationships'><sheets><sheet name='Metadata' sheetId='1' r:id='rId1'/></sheets></workbook>""")
                book.writestr("xl/_rels/workbook.xml.rels", """<Relationships xmlns='http://schemas.openxmlformats.org/package/2006/relationships'><Relationship Id='rId1' Target='worksheets/sheet1.xml' Type='worksheet'/></Relationships>""")
                book.writestr("xl/worksheets/sheet1.xml", """<worksheet xmlns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'><sheetData><row r='1'><c r='A1' t='inlineStr'><is><t>Sample</t></is></c><c r='B1' t='inlineStr'><is><t>Barcode</t></is></c><c r='C1' t='inlineStr'><is><t>Age</t></is></c></row><row r='2'><c r='A2' t='inlineStr'><is><t>5 (T)</t></is></c><c r='B2'><v>107</v></c><c r='C2'><v>42</v></c></row></sheetData></worksheet>""")
            rows, columns, ignored = parse_table(path)
        self.assertEqual(rows[0]["sample_id"], "5 (T)")
        self.assertEqual(rows[0]["barcode"], "107")
        self.assertEqual(rows[0]["age"], "42")
        self.assertEqual(ignored, [])
        self.assertIn("age", columns)

    def test_samplesheet_uses_smart_sample_id_and_barcode_override(self):
        rows, issues = build_samplesheet({
            "project_name": "ion smart metadata",
            "analysis_mode": "generic_16s",
            "read_type": "short",
            "sequence_files": [{
                "path": "/data/long-run-name.IonCode_0103.fastq",
                "sample_id": "2-T", "barcode": "103", "marker_type": "16s",
            }],
        })
        self.assertEqual(issues, [])
        self.assertEqual(rows[0]["sample_id"], "2-T")
        self.assertEqual(rows[0]["barcode"], "103")

    def test_scientific_aliases_notes_and_completeness_are_preserved(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "mapping.csv"
            table.write_text(
                "Sample,Barcode,Biological sample,Analysis branch,Group,Notes\n"
                "2 (T),103,patient-2,Target Species,Disease,target note\n"
                "2 (S),104,patient-2,16S rRNA,Disease,16s note\n",
                encoding="utf-8",
            )
            files = [
                {"path": "/data/run.IonCode_0103.fastq"},
                {"path": "/data/run.IonCode_0104.fastq"},
            ]
            result = import_metadata(table, files, "ion_ampliseq_microbiome_health")
        self.assertIn("subject_id", result["columns"])
        self.assertIn("marker_type", result["columns"])
        self.assertEqual(result["field_counts"]["group"], 1)
        self.assertEqual(result["metadata"][0]["subject_id"], "patient-2")
        self.assertIn("target note", result["metadata"][0]["notes"])
        self.assertIn("16s note", result["metadata"][0]["notes"])

    def test_reused_barcodes_are_matched_within_the_metadata_sequencing_run(self):
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "mapping.csv"
            table.write_text(
                "Sample,Barcode,Pool,Sequencing Run\n"
                "AIIMS_20261113_CHIP02_BC0201-0202 (T),201,Target Species,AIIMS_20261113_CHIP02\n"
                "AIIMS_20261113_CHIP02_BC0201-0202 (S),202,16S,AIIMS_20261113_CHIP02\n",
                encoding="utf-8",
            )
            files = [
                {"path": "/data/R_2026_11_13_00_03_07_run_Chip-01.IonCode_0201.fastq"},
                {"path": "/data/R_2026_11_13_00_03_07_run_Chip-01.IonCode_0202.fastq"},
                {"path": "/data/R_2026_11_13_02_39_25_run_Chip-02.IonCode_0201.fastq"},
                {"path": "/data/R_2026_11_13_02_39_25_run_Chip-02.IonCode_0202.fastq"},
            ]
            result = import_metadata(table, files, "combined_16s_target_panel")
        self.assertEqual(result["matched_files"], 2)
        matched = [item for item in result["sequence_files"] if item.get("sample_id")]
        self.assertEqual(len(matched), 2)
        self.assertTrue(all("Chip-02" in item["path"] for item in matched))
        self.assertEqual({item["marker_type"] for item in matched}, {"target_species", "16s"})


if __name__ == "__main__":
    unittest.main()
