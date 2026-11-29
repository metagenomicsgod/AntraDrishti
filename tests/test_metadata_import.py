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


if __name__ == "__main__":
    unittest.main()
