import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from gmp_ion_target_import import import_tables
from gmp_qiime_manifest import write_manifest
from gmp_taxonomy_consensus import run as consensus_run
from gmp_target_mapping import run as target_mapping_run
from gmp_statistics import run as statistics_run
from gmp_doctor import required_tools
from gmp_contaminants import run as contaminant_run
from gmp_expand_metadata import run as expand_metadata_run
from gmp_target_wide import run as target_wide_run
from gmp_target_function import run as target_function_run
from gmp_provenance import run as provenance_run
from gmp_database_manifest import run as database_manifest_run, requirements_for_mode
from gmp_report import collect as collect_report, render_html, render_portable_html
from gmp_function_summary import run as function_summary_run
from gmp_tree_view import render as tree_render
from gmp_function_view import render as function_view_render
from gmp_diversity_view import calculate as diversity_calculate, render as diversity_render
from gmp_taxonomy_profile import aggregate as taxonomy_aggregate, read_table as taxonomy_read_table, render as taxonomy_profile_render, write_abundance_tables
from gmp_tree_view import load_taxonomy
from gmp_mock_quality import run as mock_quality_run


class AssayHelperTests(unittest.TestCase):
    def test_portable_report_embeds_dashboards_and_result_downloads(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "view").mkdir()
            (tmp / "view" / "dashboard.html").write_text(
                "<!doctype html><html><head></head><body><strong>Embedded chart</strong></body></html>"
            )
            (tmp / "table.tsv").write_text("feature_id\tS1\nA\t1\n")
            document = '<html><head><style></style></head><body><iframe src="view/dashboard.html"></iframe><a href="table.tsv">Table</a></body></html>'
            portable = render_portable_html(document, tmp)
            self.assertIn('srcdoc=', portable)
            self.assertIn('Embedded chart', portable)
            self.assertIn('data-portable-asset="table.tsv"', portable)
            self.assertIn('ANTRADRISHTI_PORTABLE_ASSETS', portable)
            self.assertNotIn("window.open(url", portable)

    def test_target_function_is_reference_inferred_and_keeps_audit_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "wide.tsv").write_text(
                "feature_id\tS1_TARGET\tS2_TARGET\n"
                "Akkermansia muciniphila\t0.75\t0.25\n"
                "Bacteroides fragilis\t0.25\t0.75\n"
            )
            (tmp / "raw.tsv").write_text(
                "feature_id\tS1_TARGET\tS2_TARGET\n"
                "Akkermansia muciniphila\t75\t25\n"
                "Bacteroides fragilis\t25\t75\n"
            )
            (tmp / "functions.tsv").write_text(
                "species\tfeature_type\tfeature_id\tfeature_name\tweight\tdirection\tsource\tsource_version\tevidence_level\treference_id\n"
                "Akkermansia muciniphila\tKO\tK00001\tEnzyme A\t2\tpotential\teggNOG\t5.0\treference-genome\tGCF_A\n"
                "Bacteroides fragilis\tMETABOLITE\tacetate\tAcetate\t1\tproduce\tAGORA2\t2.0\tcurated-model\tAGORA_B\n"
            )
            summary = target_function_run(tmp / "wide.tsv", tmp / "raw.tsv", tmp / "functions.tsv", tmp / "out")
            self.assertEqual(summary["status"], "PASS")
            self.assertEqual(summary["evidence"], "reference_inferred")
            self.assertEqual(summary["source_branch"], "ion_target_species_t_pool")
            self.assertIn("target_ko", summary["tables"])
            self.assertIn("target_metabolite", summary["tables"])
            self.assertIn("1.5", (tmp / "out" / "ko_potential.tsv").read_text())
            self.assertIn("not direct measurements", summary["interpretation"])
            self.assertTrue((tmp / "out" / "target_functional_contributions.tsv").is_file())

    def test_mock_quality_evaluates_expected_composition_by_rank(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "table.tsv").write_text(
                "feature_id\tMOCK001_16S\nASV1\t60\nASV2\t40\nASV3\t0\n"
            )
            (tmp / "taxonomy.tsv").write_text(
                "feature_id\tconsensus_taxonomy\n"
                "ASV1\td__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Lactobacillaceae; g__Lactobacillus; s__fermentum\n"
                "ASV2\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; s__fragilis\n"
                "ASV3\td__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Enterobacterales; f__Enterobacteriaceae; g__Escherichia; s__coli\n"
            )
            (tmp / "expected.csv").write_text(
                "sample_id,taxonomy,expected_relative_abundance\n"
                "MOCK001,d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Lactobacillaceae; g__Lactobacillus; s__fermentum,0.6\n"
                "MOCK001,d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; s__fragilis,0.4\n"
            )
            summary = mock_quality_run(
                tmp / "table.tsv", tmp / "taxonomy.tsv", tmp / "expected.csv",
                tmp / "quality", 6, 0.8, 0.3, 0.001,
            )
            self.assertEqual(summary["status"], "PASS")
            self.assertEqual(summary["matched_samples"], 1)
            self.assertTrue((tmp / "quality" / "mock_quality_report.html").is_file())
            self.assertIn("bray_curtis", (tmp / "quality" / "mock_quality_by_rank.tsv").read_text())

    def test_qiime_manifest_uses_library_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fq = tmp / "reads.fastq.gz"; fq.write_bytes(b"placeholder")
            summary = write_manifest([{"sample_id": "S1", "library_id": "S1_16S", "layout": "single",
                                       "r1": str(fq), "r2": "", "bam": "", "marker_type": "16s", "run_id": "R1"}], tmp / "out")
            self.assertEqual(summary["single"], 1)
            text = (tmp / "out" / "single_end_manifest.tsv").read_text()
            self.assertIn("S1_16S", text)

    def test_qiime_manifest_generates_deblur_safe_ids_and_restore_mapping(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            fq = tmp / "reads.fastq.gz"; fq.write_bytes(b"placeholder")
            rows = [
                {"sample_id": "S1", "library_id": "S1_16S", "layout": "single",
                 "r1": str(fq), "r2": "", "bam": "", "marker_type": "16s", "run_id": "R1"},
                {"sample_id": "S2", "library_id": "S1-16S", "layout": "single",
                 "r1": str(fq), "r2": "", "bam": "", "marker_type": "16s", "run_id": "R1"},
            ]
            summary = write_manifest(rows, tmp / "out", deblur_safe_ids=True)
            manifest = (tmp / "out" / "single_end_manifest.tsv").read_text()
            mapping = (tmp / "out" / "qiime_sample_mapping.tsv").read_text()
            self.assertIn("S1-16S\t", manifest)
            self.assertIn("S1-16S-2\t", manifest)
            self.assertNotIn("S1_16S\t", manifest)
            self.assertIn("sample-id\tbiological-sample-id\tlibrary-id", mapping)
            self.assertIn("S1-16S\tS1\tS1_16S", mapping)
            self.assertEqual(summary["id_mode"], "deblur_safe")
            self.assertEqual(summary["ids_changed"], 2)

    def test_taxonomy_consensus_records_agreement(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            for name, tax in [("silva", "d__Bacteria; p__Firmicutes; g__Blautia"),
                              ("gtdb", "d__Bacteria; p__Firmicutes; g__Blautia")]:
                with (tmp / f"{name}.tsv").open("w", newline="") as handle:
                    writer = csv.writer(handle, delimiter="\t")
                    writer.writerow(["Feature ID", "Taxon", "Confidence"])
                    writer.writerow(["ASV1", tax, "0.95"])
            consensus_run([f"silva={tmp/'silva.tsv'}", f"gtdb={tmp/'gtdb.tsv'}"], tmp / "out", 0.7)
            result = (tmp / "out" / "consensus_taxonomy.tsv").read_text()
            self.assertIn("g__Blautia", result)
            self.assertIn("agreement", result)

    def test_ion_import_marks_cross_reactivity(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            path = tmp / "target.csv"
            with path.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["Sample Name", "Species Name", "Read Count", "Normalized Read Count", "Detected"])
                writer.writerow(["S1", "Escherichia coli", "120", "0.4", "Detected"])
            summary = import_tables([path], tmp / "out")
            self.assertEqual(summary["records"], 1)
            self.assertIn("cross-reactivity", (tmp / "out" / "target_species_canonical.tsv").read_text())

    def test_target_mapping_reports_undetected_and_normalizes_amplicons(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "idxstats.tsv").write_text("refA\t1000\t100\t0\nrefB\t1000\t20\t0\n*\t0\t0\t5\n")
            (tmp / "metadata.tsv").write_text(
                "reference_id\tspecies_name\ttaxid\tamplicon_count\tambiguity_group\n"
                "refA\tSpecies alpha\t1\t10\t\n"
                "refB\tSpecies beta\t2\t1\t\n"
                "refC\tSpecies gamma\t3\t1\t\n"
            )
            output = tmp / "report.tsv"
            target_mapping_run(tmp / "idxstats.tsv", tmp / "metadata.tsv", "L1", "S1", output, 10, 0.01)
            with output.open() as handle:
                rows = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(rows), 3)
            self.assertEqual(rows[2]["mapped_reads"], "0")
            self.assertEqual(rows[2]["detected"], "false")
            self.assertGreater(float(rows[1]["normalized_abundance"]), float(rows[0]["normalized_abundance"]))

    def test_statistics_produces_diversity_and_gated_feature_tests(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "table.tsv").write_text(
                "#OTU ID\tS1\tS2\tS3\tS4\tS5\tS6\n"
                "F1\t10\t11\t9\t1\t0\t1\nF2\t0\t1\t0\t10\t11\t9\n"
            )
            with (tmp / "metadata.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(["sample_id", "group", "extraction_batch", "library_batch", "sequencing_run"])
                for index in range(1, 7):
                    writer.writerow([f"S{index}", "A" if index <= 3 else "B", "E1", "L1", "R1"])
            summary = statistics_run(tmp / "table.tsv", tmp / "metadata.csv", tmp / "stats", "group", 99, 17, 3)
            self.assertEqual(summary["samples"], 6)
            self.assertTrue(summary["inferential_feature_tests_allowed"])
            self.assertTrue((tmp / "stats" / "bray_curtis.tsv").is_file())
            self.assertTrue((tmp / "stats" / "dispersion.tsv").is_file())

    def test_statistics_blocks_batch_confounded_feature_claims(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "table.tsv").write_text("feature\tS1\tS2\tS3\tS4\nF1\t1\t2\t8\t9\n")
            (tmp / "metadata.csv").write_text(
                "sample_id,group,extraction_batch\nS1,A,E1\nS2,A,E1\nS3,B,E2\nS4,B,E2\n"
            )
            summary = statistics_run(tmp / "table.tsv", tmp / "metadata.csv", tmp / "stats", "group", 9, 3, 2)
            self.assertFalse(summary["inferential_feature_tests_allowed"])
            self.assertTrue(any("confounded" in warning for warning in summary["warnings"]))

    def test_doctor_covers_supported_assays_only(self):
        generic = required_tools("generic_16s")
        combined = required_tools("combined_16s_target_panel")
        self.assertIn("qiime", generic)
        self.assertIn("cutadapt", generic)
        self.assertIn("minimap2", combined)

    def test_provenance_hashes_pipeline_files_and_parameters(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            project = tmp / "project"; project.mkdir()
            (project / "main.nf").write_text("workflow { }\n")
            (project / "tool.py").write_text("print('ok')\n")
            parameters = tmp / "params.json"; parameters.write_text('{"analysis_mode":"generic_16s"}')
            report = provenance_run(project, parameters, None, tmp / "provenance.json")
            self.assertEqual(report["parameters"]["analysis_mode"], "generic_16s")
            self.assertEqual(report["pipeline_file_count"], 2)
            self.assertEqual(len(report["pipeline_files"][0]["sha256"]), 64)

    def test_database_manifest_validates_file_checksum(self):
        import hashlib
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            reference = tmp / "classifier.qza"; reference.write_bytes(b"classifier")
            checksum = hashlib.sha256(reference.read_bytes()).hexdigest()
            manifest = tmp / "databases.yml"
            manifest.write_text(
                "silva_classifier:\n"
                "  path: classifier.qza\n"
                "  release: '138.2'\n"
                "  source: https://example.invalid/silva\n"
                f"  sha256: {checksum}\n"
            )
            summary = database_manifest_run(manifest, ["silva_classifier"], tmp, tmp / "validation")
            self.assertEqual(summary["status"], "PASS")

    def test_database_manifest_rejects_placeholders(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "db").mkdir()
            manifest = tmp / "databases.yml"
            manifest.write_text(
                "silva_classifier:\n  path: db\n  release: REPLACE_ME\n"
                "  source: REPLACE_ME\n  sha256: REPLACE_ME\n"
            )
            summary = database_manifest_run(manifest, ["silva_classifier"], tmp, tmp / "validation")
            self.assertEqual(summary["status"], "FAIL")

    def test_database_requirements_distinguish_ion_vendor_and_raw_target_modes(self):
        vendor = requirements_for_mode("ion_ampliseq_microbiome_health")
        raw = requirements_for_mode("ion_ampliseq_microbiome_health", ion_target_raw=True)
        self.assertEqual(vendor, ["silva_classifier"])
        self.assertEqual(raw, ["silva_classifier", "ion_target_species_reference"])

    def test_report_collects_multiple_assay_specific_summaries(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "generic_16s.statistics_summary.json").write_text('{"samples": 10}')
            (tmp / "ion_16s.statistics_summary.json").write_text('{"samples": 8}')
            (tmp / "ion_target_species.contaminant_summary.json").write_text('{"suspected_contaminants": 2}')
            multiqc = tmp / "multiqc" / "multiqc_report_data"
            multiqc.mkdir(parents=True)
            (multiqc / "multiqc_fastqc.txt").write_text(
                "Sample\tFilename\tTotal Sequences\tSequence length\t%GC\ttotal_deduplicated_percentage\t"
                "basic_statistics\tper_base_sequence_quality\tper_sequence_quality_scores\t"
                "per_base_sequence_content\tper_sequence_gc_content\tper_base_n_content\t"
                "sequence_length_distribution\tsequence_duplication_levels\t"
                "overrepresented_sequences\tadapter_content\n"
                "S1_R1\tS1_R1.fastq.gz\t1000\t150\t52\t80\tpass\tpass\tpass\t"
                "warn\tpass\tpass\tpass\twarn\tfail\tpass\n"
            )
            report = collect_report(tmp)
            self.assertEqual(len(report["summaries"]), 3)
            self.assertEqual(report["fastq_qc"]["files"], 1)
            self.assertEqual(report["fastq_qc"]["total_records"], 1000)
            self.assertEqual(report["fastq_qc"]["failed_modules"], 1)

    def test_report_collects_staged_multiqc_data_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            multiqc = tmp / "multiqc_report_data"
            multiqc.mkdir()
            (multiqc / "multiqc_fastqc.txt").write_text(
                "Sample\tFilename\tTotal Sequences\tSequence length\t%GC\t"
                "total_deduplicated_percentage\tbasic_statistics\t"
                "per_base_sequence_quality\tper_sequence_quality_scores\t"
                "per_base_sequence_content\tper_sequence_gc_content\t"
                "per_base_n_content\tsequence_length_distribution\t"
                "sequence_duplication_levels\toverrepresented_sequences\tadapter_content\n"
                "S1\tS1.fastq.gz\t100\t150\t50\t90\tpass\tpass\tpass\t"
                "pass\tpass\tpass\tpass\tpass\tpass\tpass\n"
            )
            report = collect_report(tmp)
            self.assertEqual(report["fastq_qc"]["files"], 1)
            self.assertEqual(report["fastq_qc"]["total_records"], 100)

    def test_ion_report_visualizes_paired_counts_and_hides_non_results(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "validation_summary.json").write_text(
                '{"samples": 2, "libraries": 4, "errors": 0, "status": "PASS"}'
            )
            (tmp / "run_provenance.json").write_text(json.dumps({
                "parameters": {
                    "analysis_mode": "ion_ampliseq_microbiome_health",
                    "read_type": "short", "ion_target_strategy": "vendor",
                    "run_picrust2": False,
                }
            }))
            (tmp / "ancombc2_summary.json").write_text(
                '{"status": "NOT_RUN", "samples": 0, "message": "no groups"}'
            )
            target = tmp / "ion" / "target_species" / "target_species"
            target.mkdir(parents=True)
            table = (
                "feature_id\tS1_TARGET_SPECIES\tS2_TARGET_SPECIES\n"
                "Akkermansia muciniphila\t10\t2\n"
                "Bacteroides fragilis\t0\t4\n"
            )
            (target / "target_species_raw_counts.tsv").write_text(table)
            (target / "target_species_wide.tsv").write_text(
                "feature_id\tS1_TARGET_SPECIES\tS2_TARGET_SPECIES\n"
                "Akkermansia muciniphila\t1\t0.333333\n"
                "Bacteroides fragilis\t0\t0.666667\n"
            )
            reads = tmp / "taxonomy_abundance"
            reads.mkdir()
            (reads / "sample_read_totals.tsv").write_text(
                "sample_id\tfeature_table_read_count\nS1_16S\t100\nS2_16S\t200\n"
            )
            report = collect_report(tmp)
            document = render_html(report)
            self.assertEqual(report["ion_assay"]["target_mapped_reads"], 16)
            self.assertEqual(report["ion_assay"]["feature_table_reads_16s"], 300)
            self.assertIn('data-view="paired"', document)
            self.assertIn("Leading target-species read counts", document)
            self.assertIn("Target Species abundance heatmap", document)
            self.assertEqual(report["ion_assay"]["catalogue_species"], 73)
            self.assertEqual(len(report["ion_assay"]["panel_context"]), 73)
            akkermansia = next(
                row for row in report["ion_assay"]["panel_context"]
                if row["species"] == "Akkermansia muciniphila"
            )
            self.assertEqual(akkermansia["sample_reads"]["S1"], 10)
            self.assertEqual(akkermansia["sample_reads"]["S2"], 2)
            self.assertAlmostEqual(akkermansia["sample_abundance"]["S1"], 1.0)
            self.assertIn("Target-species roles and reported research associations", document)
            self.assertIn("Detection does not establish a disease or healthy state", document)
            self.assertIn("Cloacibacillus porcorum", document)
            self.assertIn("Show detected species only", document)
            self.assertIn('id="target-context-sample"', document)
            self.assertIn("All samples (cohort summary)", document)
            self.assertIn('data-sample-reads="', document)
            self.assertIn("Supporting references", document)
            self.assertIn("Akkermansia muciniphila: A key player", document)
            self.assertIn("https://pubmed.ncbi.nlm.nih.gov/40845731/", document)
            self.assertEqual(document.count("Role-focused PubMed evidence search"), 73)
            self.assertIn("named citations are manually verified PubMed records", document)
            self.assertNotIn('data-view="differential"', document)
            self.assertIn('data-view="function"', document)
            self.assertIn("Target Species Pool functional context", document)
            self.assertIn("PICRUSt2 was not enabled for this execution", document)

    def test_target_heatmap_pools_each_group_over_assessable_libraries(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "validation_summary.json").write_text('{"samples": 3, "libraries": 6, "errors": 0, "status": "PASS"}')
            (tmp / "run_provenance.json").write_text(json.dumps({"parameters": {
                "analysis_mode": "ion_ampliseq_microbiome_health", "read_type": "short", "run_picrust2": False}}))
            target = tmp / "ion" / "target_species" / "target_species"
            target.mkdir(parents=True)
            header = "feature_id\tS1_TARGET_SPECIES\tS2_TARGET_SPECIES\tS3_TARGET_SPECIES\n"
            (target / "target_species_raw_counts.tsv").write_text(header + "Akkermansia muciniphila\t10\t0\t5\n")
            (target / "target_species_wide.tsv").write_text(header + "Akkermansia muciniphila\t0.4\t0\t0.1\n")
            groups = tmp / "statistics" / "group_summary"
            groups.mkdir(parents=True)
            (groups / "group_summary.json").write_text(json.dumps({
                "status": "AVAILABLE", "group_column": "group",
                "groups": [{"name": "Case", "color": "#0d5b48", "samples": 2}, {"name": "Control", "color": "#c0622b", "samples": 1}],
                "sample_order": ["S1", "S2", "S3"], "sample_groups": {"S1": "Case", "S2": "Case", "S3": "Control"},
                # S2 had too few panel reads: it must not count as an absence in the Case mean.
                "sections": {"target_species": {"status": "AVAILABLE", "min_panel_reads": 1000,
                                                "assessable": ["S1_TARGET_SPECIES", "S3_TARGET_SPECIES"]}},
            }))
            document = render_html(collect_report(tmp))
        heatmap = document.split('class="target-heatmap"')[1].split("</table>")[0]
        self.assertIn(">mean, n=1<", heatmap)
        self.assertEqual(heatmap.count('class="pooled-col'), 4)  # two header cells, two value cells
        self.assertIn("Case group mean of 1 libraries: 40.00000%", heatmap)  # S1 only, not (0.4 + 0) / 2
        self.assertIn("Control group mean of 1 libraries: 10.00000%", heatmap)
        self.assertLess(heatmap.index(">mean, n="), heatmap.index(">S1<"))  # pooled columns come first
        self.assertIn("pooled-last", heatmap)
        self.assertIn("libraries with at least 1,000 panel reads", document)

    def test_report_html_prioritizes_results_and_collapses_provenance(self):
        report = {
            "generated_at_utc": "2026-07-12T12:00:00+00:00",
            "file_count": 42,
            "summaries": [
                {"file": "validation_summary.json", "data": {
                    "samples": 6, "libraries": 6, "errors": 0, "status": "PASS"
                }},
                {"file": "routing_summary.json", "data": {
                    "branches": {"generic_16s_short": 6}, "cohort_warnings": []
                }},
                {"file": "generic_16s.statistics_summary.json", "data": {
                    "samples": 6, "features": 3, "group_column": "group",
                    "group_sizes": {"A": 3, "B": 3}, "permutations": 999,
                    "permanova": {"pseudo_f": 1.2, "p_value": 0.04},
                    "dispersion_test": {"f": 0.2, "p_value": 0.8},
                    "inferential_feature_tests_allowed": True, "warnings": []
                }},
                {"file": "generic_16s.contaminant_summary.json", "data": {
                    "negative_controls": 0, "biological_samples": 6,
                    "suspected_contaminants": 0, "removal_enabled": False,
                    "warnings": ["no negative controls <review>"]
                }},
                {"file": "run_provenance.json", "data": {
                    "platform": "Linux", "python": "3.12", "pipeline_file_count": 79,
                    "parameters": {"analysis_mode": "generic_16s", "read_type": "short"},
                    "pipeline_files": [{"path": "main.nf", "sha256": "secret-looking-hash"}]
                }},
                {"file": "database_manifest_validation.json", "data": {
                    "status": "PASS", "validated_entries": {}
                }},
                {"file": "mock_quality_summary.json", "data": {
                    "status": "PASS", "expected_samples": 1, "matched_samples": 1,
                    "required_rank": "genus", "samples_passing": 1,
                    "thresholds": {"min_taxon_detection_rate": 0.8, "max_bray_curtis": 0.3},
                    "warnings": []
                }},
                {"file": "ancombc2_summary.json", "data": {
                    "status": "PASS", "method": "ANCOM-BC2", "version": "2.12.0",
                    "message": "ANCOM-BC2 completed with sensitivity analysis enabled.",
                    "samples": 10, "features_tested": 100, "significant_results": 4,
                    "reference_level": "A", "group_sizes": {"A": 5, "B": 5},
                    "prevalence_cutoff": 0.1, "alpha": 0.05,
                    "sensitivity_analysis": True, "p_adjustment": "Benjamini-Hochberg"
                }},
            ],
        }
        document = render_html(report)
        self.assertLess(document.index("Run overview"), document.index("FASTQ input and quality"))
        self.assertIn('class="wordmark"', document)
        self.assertIn('class="hero-art"', document)
        self.assertIn("@media(prefers-reduced-motion:reduce)", document)
        self.assertIn('<div class="wordmark">AntraDrishti</div>', document)
        self.assertIn('class="report-mark"', document)
        self.assertIn('class="insight-gut"', document)
        self.assertIn("Insight into the intestinal microbiome", document)
        self.assertIn("Integrated community and targeted-species analysis for gut microbiome research", document)
        self.assertIn("AntraDrishti Results Suite", document)
        self.assertIn('data-view="quality"', document)
        self.assertIn('id="view-diversity"', document)
        self.assertIn('data-view="differential"', document)
        self.assertIn('id="view-differential"', document)
        self.assertIn('class="ancombc2-view"', document)
        self.assertIn("Alpha and beta diversity", document)
        self.assertIn("history.replaceState", document)
        self.assertIn("Run overview", document)
        self.assertIn("Alpha and beta diversity", document)
        self.assertIn("Contamination controls", document)
        self.assertIn("Mock-community accuracy", document)
        self.assertIn("rank-wise positive-control report", document)
        self.assertIn("ANCOM-BC2 differential abundance", document)
        self.assertIn("ANCOM-BC2 results report", document)
        self.assertIn("ANCOM-BC2 differential abundance</strong>", document)
        self.assertIn("Results and supporting files", document)
        self.assertIn("<details>", document)
        self.assertIn("16s/feature_table/feature_table/feature_table.tsv", document)
        self.assertIn("no negative controls &lt;review&gt;", document)

    def test_ion_fallback_report_cannot_be_mistaken_for_vendor_detection(self):
        report = {
            "generated_at_utc": "2026-07-15T00:00:00+00:00",
            "file_count": 3,
            "summaries": [
                {"file": "validation_summary.json", "data": {
                    "samples": 2, "libraries": 4, "errors": 0, "status": "PASS"
                }},
                {"file": "routing_summary.json", "data": {
                    "branches": {"ion_16s_pool": 2, "ion_target_species_pool": 2},
                    "cohort_warnings": [],
                }},
                {"file": "run_provenance.json", "data": {
                    "parameters": {
                        "analysis_mode": "ion_ampliseq_microbiome_health",
                        "read_type": "short", "ion_target_strategy": "16s_panel_screen",
                    },
                    "pipeline_files": [],
                }},
            ],
        }
        document = render_html(report)
        self.assertIn("Panel-organism 16S research screen", document)
        self.assertIn("not Ion Reporter Target Species detections", document)
        self.assertIn("Raw T-pool reads received quality control only", document)
        self.assertNotIn("secret-looking-hash", document)

    def test_function_summary_distinguishes_predicted_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = tmp / "ko.tsv"
            table.write_text("feature_id\tS1\tS2\nK00001\t1\t2\nK00002\t3\t4\n")
            summary = function_summary_run(
                "PICRUSt2", "predicted", [f"ko={table}"], tmp / "summary.json", "2.6.3",
                source_branch="ion_16s_s_pool",
            )
            self.assertEqual(summary["tables"]["ko"]["features"], 2)
            self.assertEqual(summary["tables"]["ko"]["samples"], 2)
            self.assertIn("not direct measurements", summary["interpretation"])
            self.assertEqual(summary["status"], "PASS")
            self.assertEqual(summary["source_branch"], "ion_16s_s_pool")

    def test_function_summary_records_unavailable_prediction_without_tables(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            summary = function_summary_run(
                "PICRUSt2", "predicted", [], tmp / "summary.json", "2.6.3",
                "no ASV met the alignment threshold",
            )
            self.assertEqual(summary["status"], "NOT_AVAILABLE")
            self.assertEqual(summary["tables"], {})
            self.assertIn("alignment threshold", summary["warnings"][0])

    def test_tree_viewer_embeds_searchable_phylogeny(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            tree = tmp / "tree.nwk"; tree.write_text("((ASV1:0.1,ASV2:0.2):0.3,ASV3:0.4);")
            taxonomy = tmp / "taxonomy.tsv"
            taxonomy.write_text(
                "feature_id\tconsensus_taxonomy\n"
                "ASV1\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; s__fragilis\n"
                "ASV2\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; s__uniformis\n"
                "ASV3\td__Bacteria; p__Bacillota; c__Clostridia; o__Oscillospirales; f__Ruminococcaceae; g__Faecalibacterium; s__prausnitzii\n"
            )
            table = tmp / "table.tsv"; table.write_text("feature\tS1\nASV1\t10\nASV2\t5\nASV3\t8\n")
            result = tree_render(tree, tmp / "tree.html", tmp / "tree.json", taxonomy, table)
            document = (tmp / "tree.html").read_text(encoding="utf-8")
            self.assertEqual(result["tips"], 3)
            self.assertEqual(result["named_tips"], 3)
            self.assertIn("Search any taxonomic rank", document)
            self.assertIn("Bacteroides", document)
            self.assertIn("Rectangular dendrogram", document)
            self.assertIn("Circular dendrogram", document)
            self.assertIn("Krona view", document)

    def test_function_viewer_builds_three_publication_style_panels(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            pathways = tmp / "pathways.tsv"
            pathways.write_text(
                "pathway\tdescription\tS1\tS2\n"
                "PWY-A\tShort-chain fatty acid biosynthesis\t10\t5\n"
                "PWY-B\tBile acid transformation\t2\t8\n"
            )
            result = function_view_render(
                "PICRUSt2", "predicted", {"metacyc_pathway_abundance": pathways}, tmp / "function.html"
            )
            document = (tmp / "function.html").read_text(encoding="utf-8")
            self.assertEqual(result["samples"], 2)
            self.assertIn("Leading pathways", document)
            self.assertIn("Pooled cohort (mean of all samples)", document)
            self.assertIn("Pathway pattern by sample", document)
            self.assertIn("Below pathway mean", document)
            self.assertIn("Functional composition", document)
            self.assertIn("Cohort mean", document)
            self.assertIn("Short-chain fatty acid biosynthesis", document)
            self.assertIn("does not estimate metabolite concentrations", document)
            self.assertIn("renormalized within the displayed set", document)
            self.assertNotIn("Other pathways", document)

    def test_function_viewer_separates_samples_without_prediction_and_reads_nsti(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            pathways = tmp / "metacyc_pathway_abundance.tsv"
            pathways.write_text(
                "pathway\tS1\tS2\tEMPTY\n"
                "PWY-A\t10\t5\t0\n"
                "PWY-B\t2\t8\t0\n"
            )
            (tmp / "weighted_nsti.tsv").write_text("sample\tweighted_NSTI\nS1\t0.04\nS2\t0.12\nEMPTY\t0.0\n")
            result = function_view_render(
                "PICRUSt2", "predicted", {"metacyc_pathway_abundance": pathways}, tmp / "function.html"
            )
            document = (tmp / "function.html").read_text(encoding="utf-8")
            self.assertEqual(result["samples"], 3)
            self.assertEqual(result["samples_with_prediction"], 2)
            self.assertEqual(result["samples_without_prediction"], ["EMPTY"])
            self.assertEqual(result["weighted_nsti_samples"], 2)
            self.assertIn("1 of 3 samples have no functional prediction", document)
            self.assertIn("missing data, not zero function", document)
            self.assertIn("Prediction reliability by sample (weighted NSTI)", document)
            self.assertNotIn('<option value="2">', document)

    def test_target_function_viewer_never_uses_16s_prediction_wording(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = tmp / "target_metabolite.tsv"
            table.write_text("feature\tS1\tS2\nButyrate\t3\t1\n")
            function_view_render(
                "Target Species reference-functional potential", "direct", {"target_metabolite": table}, tmp / "t.html"
            )
            document = (tmp / "t.html").read_text(encoding="utf-8")
            self.assertIn("Detection-weighted reference functional potential", document)
            self.assertIn("not measured gene", document)
            self.assertNotIn("from 16S marker-gene profiles", document)

    def test_preflight_samples_reads_and_flags_identity_pairing_depth_and_length(self):
        import gzip as gzip_module
        from gmp_preflight import assess, run, sample_library, taxon_class
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            long_file = tmp / "lib.fastq.gz"
            with gzip_module.open(long_file, "wt") as handle:
                for index in range(3000):
                    handle.write(f"@r{index}\n{'ACGT' * 30}\n+\n{'I' * 120}\n")
            sample = sample_library(long_file, reads=50, skip=2000)
            self.assertEqual(len(sample["reads"]), 50)
            self.assertFalse(sample["complete_scan"])
            tiny = tmp / "tiny.fasta"
            tiny.write_text(">a\n" + "A" * 100 + "\n>b\n" + "C" * 50 + "\n")
            small = sample_library(tiny, reads=50, skip=2000)
            self.assertEqual(small["total_reads"], 2)
            self.assertEqual(len(small["reads"]), 1)
            # No classifier: sampling, depth and length checks still run, identity is reported as unchecked.
            result = run([{"library_id": "L1", "sample_id": "S1", "role": "16s", "path": str(tiny)}], None, 50, 1, tmp / "out.json")
            self.assertFalse(result["identity_checked"])
            self.assertIn("not checked", result["note"])
            self.assertEqual(json.loads((tmp / "out.json").read_text())["state"], "complete")

        self.assertEqual(taxon_class("d__Bacteria; p__Bacillota"), "bacteria")
        self.assertEqual(taxon_class("d__Bacteria; p__Proteobacteria; c__Alpha; o__Rickettsiales; f__Mitochondria"), "organelle")
        self.assertEqual(taxon_class("d__Eukaryota; p__Cnidaria"), "eukaryota")
        self.assertEqual(taxon_class("Unassigned"), "unassigned")

        def library(library_id, sample_id, role, length=150, total=None):
            return {"library_id": library_id, "sample_id": sample_id, "role": role, "path": "",
                    "sampled_reads": 300, "median_length": length, "total_reads": total}

        def share(bacteria):
            return {"bacteria": bacteria, "archaea": 0.0, "eukaryota": 0.0, "organelle": 0.0, "unassigned": 1 - bacteria}

        libraries = [
            library("A_T", "A", "target"), library("A_S", "A", "16s"),
            library("B_T", "B", "target"), library("B_S", "B", "16s"),
            library("C_T", "C", "target"), library("C_S", "C", "16s", length=60, total=400),
        ]
        fractions = {"A_T": share(0.02), "A_S": share(0.95), "B_T": share(0.97), "B_S": share(0.05),
                     "C_T": share(0.01), "C_S": share(0.03)}
        result = assess(libraries, fractions)
        status = {item["library_id"]: item["status"] for item in result["libraries"]}
        self.assertEqual(status["A_S"], "PASS")
        self.assertEqual(status["A_T"], "PASS")
        self.assertEqual(status["B_T"], "WARN")
        self.assertEqual(status["B_S"], "FAIL")
        notes = " ".join(next(item for item in result["libraries"] if item["library_id"] == "C_S")["notes"])
        self.assertIn("only 400 reads", notes)
        self.assertIn("far below", notes)
        kinds = {finding["sample_id"]: finding["kind"] for finding in result["pair_findings"]}
        self.assertEqual(kinds, {"B": "swapped_pair", "C": "no_16s_in_pair"})
        self.assertEqual(result["status"], "FAIL")

    def test_asv_orientation_prefers_assigned_calls_and_merges_reverse_duplicates(self):
        from collections import OrderedDict
        from gmp_orient_asvs import choose_orientation, feature_id, orient, reverse_complement, summarize
        self.assertEqual(reverse_complement("AACGTN"), "NACGTT")
        # An assigned reverse call beats a "confident" Unassigned forward call (its confidence is 1 - p).
        self.assertEqual(choose_orientation(("Unassigned", 0.99), ("d__Bacteria; p__Bacillota", 0.8)), "reverse")
        self.assertEqual(choose_orientation(("d__Bacteria", 0.9), ("d__Bacteria; p__Bacillota; c__Bacilli", 0.75)), "reverse")
        self.assertEqual(choose_orientation(("d__Bacteria; p__Bacillota", 0.9), ("d__Bacteria; p__Bacillota", 0.8)), "forward")
        self.assertEqual(choose_orientation(("Unassigned", 0.4), ("Unassigned", 0.9)), "forward")

        forward_amplicon = "ACGTTGCAAGGCTTAACC"
        sequences = OrderedDict([
            ("fwd", forward_amplicon),
            ("rev", reverse_complement(forward_amplicon)),  # the same amplicon read from the other strand
            ("odd", "TTTTGGGGCCCCAAAA"),
        ])
        good = ("d__Bacteria; p__Bacillota; c__Bacilli", 0.9)
        forward_calls = {"fwd": good, "rev": ("Unassigned", 0.95), "odd": ("Unassigned", 0.5)}
        reverse_calls = {"fwd": ("Unassigned", 0.9), "rev": good, "odd": ("Unassigned", 0.6)}
        groups, decisions = orient(sequences, forward_calls, reverse_calls)
        merged_id = feature_id(forward_amplicon)
        self.assertEqual(groups[merged_id]["members"], ["fwd", "rev"])
        self.assertEqual(groups[merged_id]["sequence"], forward_amplicon)
        self.assertEqual(len(groups), 2)
        summary = summarize(decisions, groups, {"fwd": 60.0, "rev": 30.0, "odd": 10.0})
        self.assertEqual(summary["input_features"], 3)
        self.assertEqual(summary["output_features"], 2)
        self.assertEqual(summary["features_merged_away"], 1)
        self.assertEqual(summary["reverse_complemented_features"], 1)
        self.assertAlmostEqual(summary["reverse_complemented_read_fraction"], 0.3)
        self.assertAlmostEqual(summary["unassigned_in_both_orientations_read_fraction"], 0.1)

    def test_combined_panel_workflow_uses_oriented_asvs_downstream(self):
        workflow = (ROOT / "workflows" / "ion_ampliseq.nf").read_text(encoding="utf-8")
        self.assertIn("QIIME2_ION_ORIENT_ASVS(", workflow)
        self.assertIn("ION_SILVA_TAXONOMY(oriented_sequences", workflow)
        self.assertIn("ION_TABLE_EXPORT(oriented_table)", workflow)
        self.assertIn("ion_16s_sequences = oriented_sequences", workflow)
        self.assertNotIn("ION_SILVA_TAXONOMY(QIIME2_ION_16S.out.sequences", workflow)
        document = render_html({
            "generated_at_utc": "2026-08-02T12:00:00+00:00", "file_count": 3,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 1, "libraries": 2}},
                {"file": "run_provenance.json", "data": {"parameters": {"analysis_mode": "combined_16s_target_panel"}}},
                {"file": "orientation_summary.json", "data": {
                    "input_features": 100, "output_features": 75, "reverse_complemented_read_fraction": 0.46,
                    "features_merged_away": 25, "unassigned_in_both_orientations_read_fraction": 0.06,
                }},
            ], "ion_assay": {},
        })
        self.assertIn("ASV orientation", document)
        self.assertIn("orientation_decisions.tsv", document)

    def test_short_sample_labels_drop_shared_affixes_only_when_unique(self):
        from gmp_labels import short_sample_labels
        labels = short_sample_labels(["AIIMS_20261103_CHIP01_BC0101-0102_16S", "AIIMS_20261103_CHIP01_BC0103-0104_16S"])
        self.assertEqual(labels["AIIMS_20261103_CHIP01_BC0101-0102_16S"], "BC0101-0102")
        self.assertEqual(short_sample_labels(["S1"]), {"S1": "S1"})
        # Stripping would leave labels too short to be meaningful, so full IDs are kept.
        self.assertEqual(short_sample_labels(["RUN_A", "RUN_B"]), {"RUN_A": "RUN_A", "RUN_B": "RUN_B"})

    def test_diversity_viewer_produces_descriptive_results_without_metadata(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = tmp / "features.tsv"
            table.write_text("feature\tS1\tS2\tS3\nA\t10\t0\t4\nB\t5\t8\t2\nC\t0\t2\t9\n")
            data = diversity_calculate(table, None, "group")
            diversity_render(data, tmp / "diversity.html")
            document = (tmp / "diversity.html").read_text()
            self.assertEqual(data["samples"], 3)
            self.assertFalse(data["metadata_complete"])
            self.assertIn("Observed ASVs / features", document)
            self.assertIn("Bray-Curtis PCoA", document)
            self.assertIn("Jaccard", document)
            self.assertIn("function boxStats", document)
            self.assertIn("1.5&times;IQR", document)
            self.assertIn("'n = '+values.length", document)
            self.assertIn("Raincloud", document)
            self.assertIn('data-alpha-view="sample"', document)
            self.assertIn("function drawSampleBars", document)
            self.assertEqual([row["label"] for row in data["alpha"]], ["S1", "S2", "S3"])
            self.assertIn("Distance boxes", document)
            self.assertIn("Clustered heatmap", document)
            self.assertEqual(data["group_display_mode"], "cohort")
            self.assertEqual(data["display_group_sizes"], {"All samples": 3})
            self.assertIn('data-format="png"', document)
            self.assertIn('data-format="jpeg"', document)
            self.assertIn('data-format="tiff"', document)
            self.assertIn('data-format="pdf"', document)
            self.assertIn("function tiffBlob", document)
            self.assertIn("async function pdfBlob", document)

    def test_diversity_viewer_keeps_replicated_metadata_groups_for_boxplots(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = tmp / "features.tsv"
            table.write_text("feature\tS1\tS2\tS3\tS4\nA\t10\t8\t2\t1\nB\t1\t2\t8\t9\n")
            metadata = tmp / "metadata.csv"
            metadata.write_text("sample_id,group\nS1,Control\nS2,Control\nS3,Treated\nS4,Treated\n")
            data = diversity_calculate(table, metadata, "group")
            self.assertEqual(data["group_display_mode"], "metadata")
            self.assertEqual(data["display_group_sizes"], {"Control": 2, "Treated": 2})
            self.assertEqual(data["beta"]["Bray-Curtis"]["samples"], ["S1", "S2", "S3", "S4"])
            self.assertEqual(len(data["beta"]["Bray-Curtis"]["cluster_order"]), 4)

    def _phylo_inputs(self, tmp: Path, ids: list[str], faith: list[float], points: list[float]):
        (tmp / "faith.tsv").write_text("\tfaith_pd\n" + "".join(f"{s}\t{v}\n" for s, v in zip(ids, faith)))
        for name in ("weighted.tsv", "unweighted.tsv"):
            rows = ["\t" + "\t".join(ids)]
            for s, a in zip(ids, points):
                rows.append(s + "\t" + "\t".join(f"{abs(a - b):.4f}" for b in points))
            (tmp / name).write_text("\n".join(rows) + "\n")

    def test_phylogenetic_diversity_view_tests_groups_on_rarefied_libraries(self):
        from gmp_phylo_diversity import calculate as phylo_calculate, stats_html
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ids = ["A1_16S", "A2_16S", "A3_16S", "B1_16S", "B2_16S", "B3_16S", "C1_16S", "N1_16S"]
            self._phylo_inputs(tmp, ids, [10, 11, 12, 30, 31, 32, 20, 5], [0, .1, .2, .8, .9, 1.0, .5, .3])
            meta = tmp / "metadata.csv"
            meta.write_text("sample_id,group,control_type\nA1_16S,Healthy,sample\nA2_16S,Healthy,sample\n"
                            "A3_16S,Healthy,sample\nB1_16S,Case,sample\nB2_16S,Case,sample\nB3_16S,Case,sample\n"
                            "C1_16S,,sample\nN1_16S,,negative\nD1_16S,Case,sample\n")
            qc = {"method": "sepp", "valid_for_publication": True, "reference": {"file": "sepp-refs-silva-128.qza"}}
            data = phylo_calculate(tmp / "faith.tsv", tmp / "weighted.tsv", tmp / "unweighted.tsv", meta, "group",
                                   ["Case", "Healthy"], 6000, qc, 99, 17, 3)
            self.assertEqual(data["group_order"], ["Case", "Healthy"])
            self.assertEqual(data["group_sizes"], {"Case": 3, "Healthy": 3})
            self.assertEqual(data["controls_left_out"], ["N1_16S"])  # negative control is not a study library
            self.assertEqual([r["sample_id"] for r in data["alpha"]][:3], ["B1_16S", "B2_16S", "B3_16S"])
            self.assertEqual(data["alpha"][-1]["group"], "No group")  # shown, but not tested
            self.assertEqual(set(data["beta"]), {"Weighted UniFrac", "Unweighted UniFrac"})
            s = data["statistics"]
            self.assertLess(s["faith_pd"]["p_value"], 0.2)
            self.assertIn("dispersion_test", s["unifrac"]["weighted"])
            self.assertEqual(s["pairwise"], [])  # two groups: the omnibus test is the comparison
            self.assertIn("6,000 reads", stats_html(data))
            # Too few libraries per group after rarefaction: descriptive only, with the reason.
            small = phylo_calculate(tmp / "faith.tsv", tmp / "weighted.tsv", tmp / "unweighted.tsv", meta, "group",
                                    None, 6000, qc, 99, 17, 4)
            self.assertIsNone(small["statistics"])
            self.assertIn("groups below 4 libraries", small["not_tested_because"][0])
            self.assertIn("Descriptive only", stats_html(small))

    def test_phylogenetic_diversity_view_reuses_the_dashboard(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            ids = ["A1", "A2", "B1", "B2"]
            self._phylo_inputs(tmp, ids, [1, 2, 3, 4], [0, .1, .8, .9])
            meta = tmp / "metadata.csv"
            meta.write_text("sample_id,group\nA1,X\nA2,X\nB1,Y\nB2,Y\n")
            qc = tmp / "qc.json"
            qc.write_text(json.dumps({"method": "sepp", "valid_for_publication": True, "reference": {}}))
            out, summary = tmp / "view" / "pd.html", tmp / "view" / "ion_16s.phylogenetic_diversity_summary.json"
            argv = sys.argv
            sys.argv = ["gmp_phylo_diversity.py", "--faith-pd", str(tmp / "faith.tsv"),
                        "--weighted-unifrac", str(tmp / "weighted.tsv"), "--unweighted-unifrac", str(tmp / "unweighted.tsv"),
                        "--tree-qc", str(qc), "--metadata", str(meta), "--sampling-depth", "5000",
                        "--permutations", "99", "--output", str(out), "--summary", str(summary)]
            try:
                from gmp_phylo_diversity import main as phylo_main
                phylo_main()
            finally:
                sys.argv = argv
            page = out.read_text(encoding="utf-8")
            self.assertIn('data-alpha-metric="faith_pd" class="active"', page)
            self.assertIn('data-beta-metric="Weighted UniFrac" class="active"', page)
            self.assertIn("Unweighted UniFrac", page)
            self.assertNotIn("Bray-Curtis</button>", page)
            self.assertIn("rarefied to 5,000 reads", page)
            self.assertIn("<th>Rarefied reads</th><th>Faith PD</th>", page)
            saved = json.loads(summary.read_text())
            self.assertEqual(saved["faith_pd_by_group"], {"X": [1.0, 2.0], "Y": [3.0, 4.0]})
            self.assertIn("groups below 3 libraries", saved["not_tested_because"][0])

    def test_report_shows_faith_pd_and_unifrac_or_how_to_enable_them(self):
        base = [
            {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 6, "libraries": 6}},
            {"file": "run_provenance.json", "data": {"parameters": {"analysis_mode": "generic_16s"}}},
            {"file": "generic_16s.diversity_summary.json", "data": {
                "samples": 6, "features": 10, "metadata_complete": True, "group_sizes": {"A": 3, "B": 3}}},
        ]
        without = render_html({"generated_at_utc": "2026-12-12T12:00:00+00:00", "file_count": 5, "summaries": base})
        self.assertIn("Faith PD and UniFrac not calculated", without)
        self.assertIn("qiime_sampling_depth", without)
        phylo = {"file": "generic_16s.phylogenetic_diversity_summary.json", "data": {
            "sampling_depth": 6000, "libraries_rarefied": 6, "group_sizes": {"A": 3, "B": 3},
            "tree": {"method": "sepp", "reference": "sepp-refs-silva-128.qza", "valid_for_publication": True},
            "statistics": {"faith_pd": {"f": 7.2, "p_value": 0.008},
                           "unifrac": {"weighted": {"permanova": {"pseudo_f": 2.4, "p_value": 0.021}},
                                       "unweighted": {"permanova": {"pseudo_f": 1.8, "p_value": 0.003}}}}}}
        document = render_html({"generated_at_utc": "2026-12-12T12:00:00+00:00", "file_count": 9,
                                "summaries": base + [phylo]})
        self.assertNotIn("Faith PD and UniFrac not calculated", document)
        self.assertIn('src="statistics/generic_16s/phylogenetic_diversity/phylogenetic_diversity.html"', document)
        self.assertIn("Unweighted UniFrac p", document)
        self.assertIn("SEPP · sepp-refs-silva-128.qza", document)
        self.assertIn("16s/core_diversity/core_diversity/exported/faith_pd_vector.tsv", document)
        # The ordinary diversity dashboard is still the one embedded above it.
        self.assertIn('src="statistics/generic_16s/diversity_view/diversity_profile.html"', document)

    def test_report_names_the_target_permanova_a_profile_comparison(self):
        stats = {"samples": 6, "features": 5, "group_sizes": {"A": 3, "B": 3},
                 "permanova": {"pseudo_f": 1.2, "p_value": 0.3}, "dispersion_test": {"f": 0.5, "p_value": 0.6}}
        document = render_html({"generated_at_utc": "2026-12-12T12:00:00+00:00", "file_count": 5, "summaries": [
            {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 6, "libraries": 12}},
            {"file": "run_provenance.json", "data": {"parameters": {"analysis_mode": "combined_16s_target_panel"}}},
            {"file": "statistics/ion_16s/cohort_statistics/ion_16s.statistics_summary.json", "data": stats},
            {"file": "statistics/ion_target_species/cohort_statistics/ion_target_species.statistics_summary.json",
             "data": stats},
        ], "ion_assay": {}})
        self.assertIn("<h3>Target profile comparison</h3>", document)
        self.assertIn("not a diversity measure", document)
        self.assertIn("<h3>16S community (Bray-Curtis)</h3>", document)
        self.assertNotIn("<h3>ion target species</h3>", document)
        self.assertNotIn("Target Species diversity", document)

    def test_taxonomy_profile_supports_every_rank_and_composition_view(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            table = tmp / "features.tsv"
            taxonomy = tmp / "taxonomy.tsv"
            table.write_text("feature_id\tS1\tS2\nA\t10\t2\nB\t1\t9\n")
            taxonomy.write_text(
                "feature_id\tconsensus_taxonomy\n"
                "A\td__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Lactobacillaceae; g__Lactobacillus; s__Lactobacillus acidophilus\n"
                "B\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides; s__Bacteroides uniformis\n"
            )
            samples, features = taxonomy_read_table(table)
            taxonomy_profile_render(samples, taxonomy_aggregate(samples, features, load_taxonomy(taxonomy)), tmp / "taxonomy.html")
            document = (tmp / "taxonomy.html").read_text()
            self.assertIn('data-rank="phylum"', document)
            self.assertIn('data-rank="species"', document)
            self.assertIn("taxa by sample", document)
            self.assertIn("row z-score", document)
            self.assertIn("Cohort mean", document)
            self.assertIn("Lactobacillus", document)
            data = taxonomy_aggregate(samples, features, load_taxonomy(taxonomy))
            summary = write_abundance_tables(samples, data, tmp / "abundance")
            self.assertEqual(summary["total_feature_table_reads"], 22)
            abundance = (tmp / "abundance" / "taxonomy_rank_abundance.tsv").read_text()
            self.assertIn("read_count\trelative_abundance_percent", abundance)
            self.assertIn("Lactobacillus acidophilus", abundance)
            self.assertIn('"grouping":null', document)  # no metadata: original order, no group bar

    def test_taxonomy_profile_orders_and_colour_codes_samples_by_group(self):
        from gmp_group_bands import load_groups, sample_grouping as group_layout
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            meta = tmp / "metadata.csv"
            meta.write_text("sample_id,group\nP1,Healthy\nP2,Case\nP3,Healthy\nP4,Case\n")
            samples = ["P1_16S", "P2_16S", "P3_16S", "P4_16S", "P5_16S"]  # P5 has no group
            groups = load_groups(meta, "group", "Case,Healthy")
            layout = group_layout(samples, groups)
            self.assertEqual([samples[i] for i in layout["order"]], ["P2_16S", "P4_16S", "P1_16S", "P3_16S", "P5_16S"])
            self.assertEqual(layout["groups"], ["Healthy", "Case", "Healthy", "Case", "No group"])
            self.assertEqual(layout["group_order"], ["Case", "Healthy", "No group"])
            self.assertEqual(layout["colors"]["Case"], groups.color("Case"))
            self.assertIsNone(load_groups(meta, "no_such_column"))
            self.assertIsNone(load_groups(tmp / "missing.csv", "group"))
            table = tmp / "features.tsv"
            table.write_text("feature_id\t" + "\t".join(samples) + "\nA\t1\t2\t3\t4\t5\n")
            taxonomy = tmp / "taxonomy.tsv"
            taxonomy.write_text("feature_id\tconsensus_taxonomy\nA\td__Bacteria; p__Bacillota; g__Blautia\n")
            names, features = taxonomy_read_table(table)
            taxonomy_profile_render(names, taxonomy_aggregate(names, features, load_taxonomy(taxonomy)), tmp / "t.html", groups)
            page = (tmp / "t.html").read_text(encoding="utf-8")
            self.assertIn('"group_order":["Case","Healthy","No group"]', page)
            self.assertIn("coloured bar under each group spans its samples", page)
            self.assertIn("function groupBands(", page)
            # Heatmap sample names turn vertical and shrink to the column width when columns are narrow.
            self.assertIn("up=cw<15", page)
            self.assertIn("rotate(${up?-90:-45}", page)
            self.assertIn("group-legend", page)

    def test_group_bands_draw_one_labelled_bar_per_group(self):
        from gmp_group_bands import runs, svg_bands
        self.assertEqual(runs(["A", "A", "B", "B", "B", "No group"]), [("A", 0, 1), ("B", 2, 4), ("No group", 5, 5)])
        self.assertEqual(runs([]), [])
        svg = svg_bands([("Case", 10, 110), ("Healthy", 110, 130)], {"Case": "#0d5b48", "Healthy": "#c0622b"}, 50,
                        counts={"Case": 4, "Healthy": 1})
        self.assertEqual(svg.count("<rect"), 2)  # one bar per group, not one per sample
        self.assertIn('width="100.0"', svg)
        self.assertIn("Case (n=4)", svg)
        self.assertIn('fill="#c0622b"', svg)
        self.assertIn("<title>Healthy (n=1)</title>", svg)  # too narrow for the label: shortened, full name on hover

    def test_function_view_orders_samples_by_group_under_group_bands(self):
        from gmp_function_view import render as function_render
        from gmp_group_bands import load_groups
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            meta = tmp / "metadata.csv"
            meta.write_text("sample_id,group\nP1,Healthy\nP2,Case\nP3,Healthy\n")
            table = tmp / "metacyc_pathway_abundance.tsv"
            table.write_text("pathway\tP1_16S\tP2_16S\tP3_16S\nPWY-1\t5\t1\t3\nPWY-2\t2\t4\t6\n")
            out = tmp / "f.html"
            function_render("PICRUSt2", "predicted", {"metacyc_pathway_abundance": table}, out, load_groups(meta, "group", "Case,Healthy"))
            page = out.read_text(encoding="utf-8")
            self.assertLess(page.index('"P2_16S"'), page.index('"P1_16S"'))  # Case first
            self.assertEqual(page.count('class="group-band"'), 4)  # Case + Healthy, on the heatmap and on the bars
            self.assertIn("Healthy (n=2)", page)
            function_render("PICRUSt2", "predicted", {"metacyc_pathway_abundance": table}, out)
            self.assertNotIn('class="group-band"', out.read_text(encoding="utf-8"))

    def test_domain_composition_separates_bacteria_eukaryota_and_organelles(self):
        from gmp_taxonomy_profile import domain_composition
        features = {"A": [8, 0], "B": [2, 6], "C": [0, 4]}
        taxonomy = {
            "A": {"domain": "Bacteria", "phylum": "Bacillota"},
            "B": {"domain": "Eukaryota", "phylum": "Cnidaria"},
            "C": {"domain": "Bacteria", "phylum": "Cyanobacteria", "order": "Chloroplast"},
        }
        result = domain_composition(["S1", "S2"], features, taxonomy)
        self.assertAlmostEqual(result["per_sample"]["S1"]["bacteria"], 0.8)
        self.assertAlmostEqual(result["per_sample"]["S2"]["bacteria"], 0.0)
        self.assertAlmostEqual(result["per_sample"]["S2"]["organelle"], 0.4)
        self.assertAlmostEqual(result["pooled"]["eukaryota"], 0.4)

    def test_report_html_embeds_function_and_phylogeny_sections(self):
        report = {
            "generated_at_utc": "2026-07-12T12:00:00+00:00", "file_count": 5,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 2, "libraries": 2}},
                {"file": "run_provenance.json", "data": {"parameters": {"analysis_mode": "generic_16s"}}},
                {"file": "picrust2.functional_summary.json", "data": {
                    "method": "PICRUSt2", "evidence": "predicted",
                    "interpretation": "Predicted only", "tables": {"ko": {"features": 10, "samples": 2}}
                }},
                {"file": "phylogeny_view_summary.json", "data": {"tips": 10}},
                {"file": "generic_16s.diversity_summary.json", "data": {
                    "samples": 2, "features": 10, "metadata_complete": False,
                    "group_sizes": {}, "inferential_allowed": False,
                }},
            ],
        }
        document = render_html(report)
        self.assertIn("Functional profile", document)
        self.assertIn("Predicted from 16S", document)
        self.assertIn('src="16s/phylogeny_view/phylogeny_tree.html"', document)
        self.assertIn('src="statistics/generic_16s/diversity_view/diversity_profile.html"', document)
        self.assertIn("PICRUSt2 KO profile", document)

    def test_ion_report_separates_s_pool_picrust_from_t_pool_reference_potential(self):
        report = {
            "generated_at_utc": "2026-08-02T12:00:00+00:00", "file_count": 8,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 2, "libraries": 4}},
                {"file": "run_provenance.json", "data": {"parameters": {"analysis_mode": "ion_ampliseq_microbiome_health", "read_type": "short"}}},
                {"file": "picrust2.functional_summary.json", "data": {
                    "method": "PICRUSt2", "evidence": "predicted", "source_branch": "ion_16s_s_pool",
                    "status": "PASS", "interpretation": "Predicted", "tables": {"ko": {"features": 3, "samples": 2}},
                }},
                {"file": "target_functional_summary.json", "data": {
                    "method": "Target Species reference-functional potential", "evidence": "reference_inferred",
                    "source_branch": "ion_target_species_t_pool", "status": "PASS",
                    "interpretation": "Reference potential", "tables": {"target_metabolite": {"features": 4, "samples": 2}},
                }},
            ], "ion_assay": {},
        }
        document = render_html(report)
        self.assertIn("Combined 16S Community and Target Panel", document)
        self.assertIn("Predicted from 16S community (S-pool) only", document)
        self.assertIn("Reference-inferred from Target Species (T-pool)", document)
        self.assertIn("target_functional_profile.html", document)
        self.assertIn("not measured gene, pathway, flux, or metabolite abundance", document)
        self.assertIn("Target metabolite potential", document)

    def test_report_marks_requested_missing_picrust_as_partial(self):
        report = {
            "generated_at_utc": "2026-08-02T12:00:00+00:00", "file_count": 8,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 2, "libraries": 4}},
                {"file": "run_provenance.json", "data": {"parameters": {
                    "analysis_mode": "ion_ampliseq_microbiome_health", "read_type": "short",
                    "run_picrust2": True,
                }}},
            ], "ion_assay": {},
        }
        document = render_html(report)
        self.assertIn(">PARTIAL<", document)
        self.assertIn(">INCOMPLETE<", document)
        self.assertIn("PICRUSt2 was enabled, but no output was recorded", document)

    def test_report_explains_unplaceable_picrust_and_failed_16s_identity(self):
        report = {
            "generated_at_utc": "2026-08-02T12:00:00+00:00", "file_count": 8,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 2, "libraries": 4}},
                {"file": "run_provenance.json", "data": {"parameters": {
                    "analysis_mode": "ion_ampliseq_microbiome_health", "read_type": "short", "run_picrust2": True,
                }}},
                {"file": "picrust2.functional_summary.json", "data": {
                    "method": "PICRUSt2", "evidence": "predicted", "source_branch": "ion_16s_s_pool", "tables": {},
                    "status": "NOT_AVAILABLE", "warnings": ["no ASV met the reference-alignment threshold"],
                }},
                {"file": "taxonomy_abundance_summary.json", "data": {"domain_composition": {
                    "pooled": {"bacteria": 0.05, "eukaryota": 0.35, "unassigned": 0.59, "organelle": 0.01},
                    "per_sample": {"S1": {"bacteria": 0.02}, "S2": {"bacteria": 0.08}},
                }}},
            ], "ion_assay": {},
        }
        document = render_html(report)
        self.assertIn(">PARTIAL<", document)
        self.assertIn(">NOT AVAILABLE<", document)
        self.assertIn("Resuming the run will give the same result", document)
        self.assertIn("16S identity check failed", document)
        self.assertNotIn("probably interrupted", document)

    def test_report_explains_picrust_stopped_by_memory_cap(self):
        reason = ("PICRUSt2 was stopped because it needed more than the 18.5 GB memory limit set to protect the computer. "
                  "Taxonomy, diversity and Target Species results are unaffected.")
        document = render_html({
            "generated_at_utc": "2026-08-02T12:00:00+00:00", "file_count": 3,
            "summaries": [
                {"file": "validation_summary.json", "data": {"status": "PASS", "samples": 2, "libraries": 4}},
                {"file": "run_provenance.json", "data": {"parameters": {
                    "analysis_mode": "ion_ampliseq_microbiome_health", "read_type": "short", "run_picrust2": True,
                }}},
                {"file": "picrust2.functional_summary.json", "data": {
                    "method": "PICRUSt2", "evidence": "predicted", "source_branch": "ion_16s_s_pool", "tables": {},
                    "status": "NOT_AVAILABLE", "warnings": [reason],
                }},
            ], "ion_assay": {},
        })
        self.assertIn(">STOPPED: MEMORY<", document)
        self.assertIn("18.5 GB memory limit", document)
        self.assertIn("not a property of the samples", document)
        self.assertNotIn("ran to completion", document)

    def test_metadata_expands_sample_to_library_identifier(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "metadata.csv").write_text("sample_id,group,control_type\nS1,A,sample\n")
            (tmp / "samplesheet.csv").write_text("sample_id,library_id\nS1,S1_16S\n")
            expand_metadata_run(tmp / "metadata.csv", tmp / "samplesheet.csv", tmp / "expanded.csv", tmp / "qiime.tsv")
            with (tmp / "expanded.csv").open() as handle:
                row = next(csv.DictReader(handle))
            self.assertEqual(row["sample_id"], "S1_16S")
            self.assertEqual(row["biological_sample_id"], "S1")
            self.assertTrue((tmp / "qiime.tsv").read_text().startswith("sample-id\t"))

    def test_negative_control_enrichment_flags_contaminant(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "table.tsv").write_text(
                "feature_id\tS1\tS2\tBLANK1\tBLANK2\n"
                "clean\t10\t10\t0\t0\ncontaminant\t0\t1\t20\t20\n"
            )
            (tmp / "metadata.csv").write_text(
                "sample_id,control_type\nS1,sample\nS2,sample\n"
                "BLANK1,extraction_blank\nBLANK2,library_blank\n"
            )
            summary = contaminant_run(tmp / "table.tsv", tmp / "metadata.csv", tmp / "out", 2, 10, 0.5, True)
            self.assertEqual(summary["suspected_contaminants"], 1)
            filtered = (tmp / "out" / "analysis_feature_table.tsv").read_text()
            self.assertIn("clean", filtered)
            self.assertNotIn("contaminant\t", filtered)

    def test_target_species_vendor_ids_map_to_target_library(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            (tmp / "metadata.csv").write_text(
                "sample_id,biological_sample_id,library_id,marker_type\n"
                "S1_TARGET,S1,S1_TARGET,target_species\n"
            )
            (tmp / "target.tsv").write_text(
                "sample_id\tspecies\traw_count\tnormalized_count\n"
                "S1\tSpecies alpha\t100\t0.75\n"
            )
            output = tmp / "wide.tsv"
            raw_output = tmp / "raw.tsv"
            target_wide_run([tmp / "target.tsv"], tmp / "metadata.csv", output, raw_output)
            text = output.read_text()
            self.assertIn("feature_id\tS1_TARGET", text)
            self.assertIn("Species alpha\t0.75", text)
            self.assertIn("Species alpha\t100.0", raw_output.read_text())


if __name__ == "__main__":
    unittest.main()
