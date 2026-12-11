import csv
import json
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
sys.path.insert(0, str(ROOT))

import gmp_gmrepo  # noqa: E402
import gmp_group_summary  # noqa: E402
import studio.server as studio_server  # noqa: E402

DETAILS = {
    "stats": {"phenotype1_term": "Health", "phenotype2_term": "Tuberculosis", "markers": 5},
    "projects": [{"project_id": "PRJ16S", "markers": 4}, {"project_id": "PRJWGS", "markers": 2}],
    "alldata": [
        {"project_id": "PRJ16S", "experiment_type": "16S", "taxon_rank_level": "genus", "ncbi_taxon_id": 1,
         "scientific_name": "Faecalibacterium", "LDA": -4.1, "conflict": 0, "nrproj": 1},
        {"project_id": "PRJ16S", "experiment_type": "16S", "taxon_rank_level": "genus", "ncbi_taxon_id": 2,
         "scientific_name": "Klebsiella", "LDA": 3.5, "conflict": 0, "nrproj": 1},
        {"project_id": "PRJ16S", "experiment_type": "16S", "taxon_rank_level": "genus", "ncbi_taxon_id": 3,
         "scientific_name": "Clostridium", "LDA": 3.0, "conflict": 0, "nrproj": 1},
        {"project_id": "PRJ16S", "experiment_type": "16S", "taxon_rank_level": "genus", "ncbi_taxon_id": 4,
         "scientific_name": "Barnesiella", "LDA": 2.5, "conflict": 1, "nrproj": 2},
        {"project_id": "PRJWGS", "experiment_type": "mNGS", "taxon_rank_level": "genus", "ncbi_taxon_id": 4,
         "scientific_name": "Barnesiella", "LDA": -3.0, "conflict": 1, "nrproj": 2},
        {"project_id": "PRJWGS", "experiment_type": "mNGS", "taxon_rank_level": "genus", "ncbi_taxon_id": 5,
         "scientific_name": "Akkermansia", "LDA": -2.2, "conflict": 0, "nrproj": 1},
        {"project_id": "PRJWGS", "experiment_type": "mNGS", "taxon_rank_level": "species", "ncbi_taxon_id": 1,
         "scientific_name": "Faecalibacterium", "LDA": -4.0, "conflict": 0, "nrproj": 1},
    ],
}


def genus_row(taxon, values):
    return {"taxon": taxon, "sample_percent": values}


class GmrepoSnapshotTest(unittest.TestCase):
    def test_snapshot_records_provenance_and_direction(self):
        with tempfile.TemporaryDirectory() as directory:
            meta = gmp_gmrepo.write_snapshot(DETAILS, "D006262", "D014376", Path(directory))
            path = Path(directory) / "D006262_vs_D014376.tsv"
            rows = list(csv.DictReader(path.open(), delimiter="\t"))
            self.assertEqual(meta["rows"], 7)
            self.assertEqual(meta["phenotype2"]["term"], "Tuberculosis")
            self.assertIn("No licence statement", meta["terms"])
            self.assertEqual({r["enriched_in"] for r in rows if r["scientific_name"] == "Klebsiella"}, {"Tuberculosis"})
            installed = gmp_gmrepo.installed_snapshots(Path(directory))
            self.assertEqual(len(installed), 1)
            path.write_text(path.read_text() + "tampered\n")
            self.assertEqual(gmp_gmrepo.installed_snapshots(Path(directory)), [])

    def test_rejects_non_mesh_ids(self):
        with self.assertRaises(ValueError):
            gmp_gmrepo.snapshot_path("../../etc", "D014376")

    def test_markers_use_genus_rows_and_flag_disagreeing_projects(self):
        with tempfile.TemporaryDirectory() as directory:
            gmp_gmrepo.write_snapshot(DETAILS, "D006262", "D014376", Path(directory))
            markers = gmp_gmrepo.load_markers(Path(directory) / "D006262_vs_D014376.tsv")
        self.assertEqual(markers["skipped_species_rows"], 1)
        self.assertEqual(markers["genera"]["barnesiella"]["direction"], "mixed")
        self.assertEqual(markers["genera"]["klebsiella"]["enriched_in"], "Tuberculosis")
        self.assertEqual(markers["genera"]["faecalibacterium"]["enriched_in"], "Health")

    def test_name_matching(self):
        self.assertEqual(gmp_gmrepo.name_key("g__Blautia_A"), "blautia")
        self.assertEqual(gmp_gmrepo.name_key("[Eubacterium] hallii group"), "eubacterium hallii group")
        self.assertEqual(gmp_gmrepo.loose_key("Clostridium sensu stricto 1"), "clostridium")
        self.assertEqual(gmp_gmrepo.loose_key("Escherichia-Shigella"), "escherichia")


class GmrepoComparisonTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        gmp_gmrepo.write_snapshot(DETAILS, "D006262", "D014376", Path(self.tmp.name))
        self.markers = gmp_gmrepo.load_markers(Path(self.tmp.name) / "D006262_vs_D014376.tsv")
        self.samples = [f"H{i}" for i in range(6)] + [f"T{i}" for i in range(6)]
        self.group_of = lambda s: "Healthy" if s.startswith("H") else "TB"
        healthy_high = {**{f"H{i}": 10.0 + i for i in range(6)}, **{f"T{i}": 0.5 for i in range(6)}}
        tb_high = {**{f"H{i}": 0.1 for i in range(6)}, **{f"T{i}": 5.0 + i for i in range(6)}}
        self.rows = [
            genus_row("Faecalibacterium", healthy_high),        # GMrepo Health, here Healthy -> supported
            genus_row("Klebsiella", healthy_high),              # GMrepo TB, here Healthy -> opposite
            genus_row("Clostridium sensu stricto 1", tb_high),  # similar-name match, same direction
            genus_row("Barnesiella", tb_high),                  # GMrepo projects disagree
            genus_row("Prevotella", tb_high),                   # not a marker: study-only finding
        ]

    def tearDown(self):
        self.tmp.cleanup()

    def test_verdicts(self):
        result = gmp_gmrepo.compare(self.markers, self.rows, self.samples, self.group_of, "Healthy", "TB",
                                    permutations=199, seed=3)
        by = {r["gmrepo_genus"]: r for r in result["comparison"]}
        self.assertTrue(by["Faecalibacterium"]["verdict"].startswith("Same direction, supported"))
        self.assertEqual(by["Klebsiella"]["verdict"], "Opposite direction, significant")
        self.assertEqual(by["Clostridium"]["match"], "similar name")
        self.assertTrue(by["Clostridium"]["verdict"].startswith("Same direction"))
        self.assertEqual(by["Barnesiella"]["verdict"], "GMrepo projects disagree")
        self.assertEqual(by["Akkermansia"]["verdict"], "Not detected in this study")
        self.assertEqual([r["taxon"] for r in result["study_only_significant"]], ["Prevotella"])
        self.assertEqual((result["n1"], result["n2"]), (6, 6))

    def test_small_groups_are_not_tested(self):
        result = gmp_gmrepo.compare(self.markers, self.rows, self.samples[:2] + self.samples[6:8], self.group_of,
                                    "Healthy", "TB", permutations=99)
        self.assertFalse(result["testable"])
        by = {r["gmrepo_genus"]: r for r in result["comparison"]}
        self.assertEqual(by["Faecalibacterium"]["verdict"], "Too few samples to test")

    def test_group_summary_section_requires_user_matched_groups(self):
        groups = type("G", (), {"order": ["Healthy", "TB"], "of": staticmethod(self.group_of)})()
        s16 = {"status": "AVAILABLE", "genus_all": self.rows, "included": self.samples}
        path = Path(self.tmp.name) / "D006262_vs_D014376.tsv"
        missing = gmp_group_summary.gmrepo_section(s16, groups, path, "Healthy", "", 99, 1)
        self.assertEqual(missing["status"], "NOT_AVAILABLE")
        unknown = gmp_group_summary.gmrepo_section(s16, groups, path, "Healthy", "TB,Latent", 99, 1)
        self.assertIn("Latent", unknown["reason"])
        ok = gmp_group_summary.gmrepo_section(s16, groups, path, "healthy", "tb", 99, 1)
        self.assertEqual(ok["status"], "AVAILABLE")
        self.assertEqual(ok["groups2"], ["TB"])
        sheets = gmp_group_summary.gmrepo_sheet(ok)
        self.assertEqual([s["name"] for s in sheets], ["GMrepo comparison", "Study-only differences", "GMrepo about"])
        self.assertEqual(sheets[0]["rows"][1][0], "TB vs Healthy")
        html = gmp_group_summary.gmrepo_html(ok)
        self.assertIn("Context, not validation", html)
        self.assertIn('data-export-name="GMrepo overview"', html)
        self.assertEqual(gmp_group_summary.gmrepo_html({"status": "NOT_ENABLED"}), "")

    def test_several_groups_each_compared_with_the_reference(self):
        samples = self.samples + [f"L{i}" for i in range(4)]
        group_of = lambda s: {"H": "Healthy", "T": "TB", "L": "Latent"}[s[0]]  # noqa: E731
        rows = [{"taxon": r["taxon"], "sample_percent": {**r["sample_percent"], **{f"L{i}": 1.0 for i in range(4)}}}
                for r in self.rows]
        groups = type("G", (), {"order": ["Healthy", "TB", "Latent"], "of": staticmethod(group_of)})()
        s16 = {"status": "AVAILABLE", "genus_all": rows, "included": samples}
        path = Path(self.tmp.name) / "D006262_vs_D014376.tsv"
        section = gmp_group_summary.gmrepo_section(s16, groups, path, "Healthy", ["TB", "Latent"], 99, 1)
        self.assertEqual([c["group2"] for c in section["comparisons"]], ["TB", "Latent"])
        self.assertEqual([c["n2"] for c in section["comparisons"]], [6, 4])
        compact = gmp_group_summary.gmrepo_compact(section)
        self.assertNotIn("comparison", compact["comparisons"][0])
        html = gmp_group_summary.gmrepo_html(section)
        self.assertEqual(html.count('class="gmrepo-detail"'), 2)
        labels = {row[0] for row in gmp_group_summary.gmrepo_sheet(section)[0]["rows"][1:]}
        self.assertEqual(labels, {"TB vs Healthy", "Latent vs Healthy"})

    def test_suggestions_only_for_clear_names(self):
        self.assertEqual(gmp_gmrepo.suggest_groups("Health", "Tuberculosis", ["HC", "TB", "LTBI"]),
                         {"group1": "HC", "group2": ["TB"], "basis": "Suggested from group names; check before running."})
        unclear = gmp_gmrepo.suggest_groups("Health", "Tuberculosis", ["0M", "Latent", "Healthy"])
        self.assertEqual((unclear["group1"], unclear["group2"]), ("Healthy", []))
        none = gmp_gmrepo.suggest_groups("Health", "Tuberculosis", ["A", "B"])
        self.assertEqual((none["group1"], none["group2"], none["basis"]), ("", [], ""))
        two = gmp_gmrepo.suggest_groups("Health", "Obesity", ["Control", "Healthy", "Obese"])
        self.assertEqual((two["group1"], two["group2"]), ("", ["Obese"]))

    def test_matching_rules_work_for_any_condition(self):
        names = gmp_gmrepo.term_names("Colitis, Ulcerative")
        self.assertTrue({"colitis, ulcerative", "ulcerative colitis", "uc"} <= names)
        self.assertIn("colorectal cancer", gmp_gmrepo.term_names("Colorectal Neoplasms", {}))
        self.assertIn("inflammatory bowel disease", gmp_gmrepo.term_names("Inflammatory Bowel Diseases", {}))
        disease_vs_disease = gmp_gmrepo.suggest_groups("Colitis, Ulcerative", "Crohn Disease", ["UC", "CD", "Control"])
        self.assertEqual((disease_vs_disease["group1"], disease_vs_disease["group2"]), ("UC", ["CD"]))
        aliases = json.loads((ROOT / "config" / "gmrepo_phenotype_aliases.json").read_text())
        self.assertIn("health", aliases)
        self.assertGreater(len([k for k in aliases if not k.startswith("_")]), 40)

    def test_comparisons_ranked_by_fit_to_study_groups(self):
        comparisons = [
            {"mesh_id1": "D006262", "term1": "Health", "mesh_id2": "D003424", "term2": "Crohn Disease", "markers": 50, "projects": 3},
            {"mesh_id1": "D006262", "term1": "Health", "mesh_id2": "D003093", "term2": "Colitis, Ulcerative", "markers": 80, "projects": 4},
            {"mesh_id1": "D003093", "term1": "Colitis, Ulcerative", "mesh_id2": "D003424", "term2": "Crohn Disease", "markers": 20, "projects": 1},
            {"mesh_id1": "D006262", "term1": "Health", "mesh_id2": "D009765", "term2": "Obesity", "markers": 90, "projects": 5},
        ]
        ranked = gmp_gmrepo.suggest_comparisons(comparisons, ["Control", "UC", "CD"])
        self.assertEqual([c["term2"] for c in ranked], ["Colitis, Ulcerative", "Crohn Disease", "Crohn Disease"])
        self.assertEqual(ranked[-1]["group1"], "UC")
        self.assertEqual(gmp_gmrepo.suggest_comparisons(comparisons, ["A", "B"]), [])


class GmrepoPipelineAndStudioTest(unittest.TestCase):
    def test_pipeline_wiring(self):
        module = (ROOT / "modules" / "statistics" / "group_summary.nf").read_text()
        self.assertIn("--gmrepo-markers 'gmrepo/${gmrepo_tsv}'", module)
        config = (ROOT / "nextflow.config").read_text()
        for name in ("gmrepo_markers", "gmrepo_group1", "gmrepo_group2"):
            self.assertIn(f"params.{name} = null", config)
        self.assertIn("--gmrepo_markers needs --gmrepo_group1 and --gmrepo_group2", (ROOT / "main.nf").read_text())
        self.assertEqual((ROOT / "assets" / "gmrepo_not_selected.tsv").read_text(), "")

    def test_studio_validation(self):
        payload = {
            "project_name": "gm", "analysis_mode": "generic_16s", "read_type": "short", "primer_status": "absent",
            "silva_classifier": "/data/silva.qza", "metadata_enabled": True,
            "sequence_files": [{"path": "/data/A_R1.fastq.gz"}, {"path": "/data/A_R2.fastq.gz"},
                               {"path": "/data/B_R1.fastq.gz"}, {"path": "/data/B_R2.fastq.gz"}],
            "metadata": [{"sample_id": "A", "group": "Healthy"}, {"sample_id": "B", "group": "TB"}],
            "gmrepo_markers": "/data/D006262_vs_D014376.tsv", "gmrepo_group1": "Healthy", "gmrepo_group2": "Healthy",
        }
        issues = " ".join(validate(payload))
        self.assertIn("at least one different group", issues)
        payload["gmrepo_group2"] = "Latent"
        self.assertIn("must be study groups", " ".join(validate(payload)))
        payload["gmrepo_group2"] = "TB"
        self.assertFalse([i for i in validate(payload) if "GMrepo" in i])
        with tempfile.TemporaryDirectory() as directory:
            params = studio_server.create_params(payload, Path(directory))
        self.assertEqual((params["gmrepo_group1"], params["gmrepo_group2"]), ("Healthy", "TB"))

    def test_report_ignores_backup_copies(self):
        import gmp_report
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            for folder, marker in (("statistics/group_summary", "current"), ("report_backup_before_x/group_summary", "old")):
                (out / folder).mkdir(parents=True)
                (out / folder / "group_summary.json").write_text(json.dumps({"status": "AVAILABLE", "which": marker}))
            found = [s for s in gmp_report.collect(out)["summaries"] if s["file"].endswith("group_summary.json")]
        self.assertEqual([s["data"]["which"] for s in found], ["current"])

    def test_studio_page_has_gmrepo_controls(self):
        html = (ROOT / "studio" / "static" / "index.html").read_text(encoding="utf-8")
        script = (ROOT / "studio" / "static" / "app.js").read_text(encoding="utf-8")
        self.assertIn('name="gmrepo_markers"', html)
        self.assertIn("You confirm or change every match", html)
        self.assertIn('id="gmrepo-search"', html)
        self.assertIn('id="comparison-panel"', html)
        self.assertIn("/api/gmrepo/fetch", script)
        self.assertIn("/comparisons/metadata", script)
        # Nothing study-specific is built in: no comparison is pre-selected for every user.
        for specific in ("D014376", "Tuberculosis"):
            self.assertNotIn(specific, script)
            self.assertNotIn(specific, html)


class FinishedRunComparisonTest(unittest.TestCase):
    """Updating a finished run's comparisons rebuilds, keeps a backup, and restores on failure."""

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.runs = Path(self.tmp.name) / "runs"
        self.run = self.runs / "r1"
        results = self.run / "results"
        (results / "statistics" / "group_summary").mkdir(parents=True)
        (results / "statistics" / "group_summary" / "old.txt").write_text("old")
        for name in ("gut_microbiome_report.json", "gut_microbiome_report.html", "gut_microbiome_report_portable.html"):
            (results / name).write_text("old report")
        (self.run / "metadata.csv").write_text(
            "sample_id,group,timepoint,control_type\nA,Healthy,0M,sample\nB,TB,0M,sample\nC,TB,6M,sample\nN,,,negative\n")
        (self.run / "params.json").write_text("{}")
        self.patches = [patch.object(studio_server, "RUNS", self.runs),
                        patch.object(studio_server, "reconcile_run_state",
                                     side_effect=lambda run_id: {"status": "completed", "analysis_mode": "generic_16s"})]
        for p in self.patches:
            p.start()

    def tearDown(self):
        for p in self.patches:
            p.stop()
        self.tmp.cleanup()

    def fake_run(self, report_exit):
        def run(args, **kwargs):
            script = Path(args[1]).name
            if script == "gmp_group_summary.py":
                out = Path(args[args.index("--output-dir") + 1])
                (out / "new.txt").write_text("new")
                return type("R", (), {"returncode": 0})()
            (self.run / "results" / "gut_microbiome_report.html").write_text("new report")
            return type("R", (), {"returncode": report_exit})()
        return run

    def update(self, report_exit):
        metadata, _ = studio_server._active_metadata("r1")
        settings = {"group_column": "timepoint", "gmrepo_markers": "", "gmrepo_group1": "", "gmrepo_group2": []}
        (self.run / "comparisons").mkdir(exist_ok=True)
        with patch.object(studio_server.subprocess, "run", side_effect=self.fake_run(report_exit)):
            studio_server._run_comparison_update("r1", metadata, settings)
        return json.loads((self.run / "comparisons" / "job.json").read_text())

    def test_columns_offered_for_grouping(self):
        columns = {c["column"]: c["groups"] for c in studio_server.grouping_columns(self.run / "metadata.csv")}
        self.assertEqual(columns, {"group": {"Healthy": 1, "TB": 2}, "timepoint": {"0M": 2, "6M": 1}})

    def test_success_keeps_backup(self):
        job = self.update(0)
        self.assertEqual(job["status"], "completed")
        summary = self.run / "results" / "statistics" / "group_summary"
        self.assertTrue((summary / "new.txt").is_file())
        backup = self.run / "results" / job["backup"]
        self.assertTrue((backup / "group_summary" / "old.txt").is_file())
        self.assertEqual((backup / "gut_microbiome_report.html").read_text(), "old report")
        self.assertFalse((self.run / "results" / "statistics" / "group_summary.updating").exists())

    def test_failed_report_restores_previous_version(self):
        job = self.update(1)
        self.assertEqual(job["status"], "failed")
        summary = self.run / "results" / "statistics" / "group_summary"
        self.assertTrue((summary / "old.txt").is_file())
        self.assertFalse((summary / "new.txt").exists())
        self.assertEqual((self.run / "results" / "gut_microbiome_report.html").read_text(), "old report")

    def test_launch_validates_choices(self):
        with patch.object(studio_server, "gmrepo") as module:
            module.return_value.installed_snapshots.return_value = []
            with self.assertRaises(ValueError):
                studio_server.launch_comparison_update("r1", {"group_column": "notes"})
            with self.assertRaises(ValueError):
                studio_server.launch_comparison_update("r1", {"group_column": "group", "gmrepo_markers": "/etc/passwd"})


def validate(payload):
    with patch.object(studio_server, "native_path", side_effect=lambda p: Path(p)):
        return studio_server.validate_payload(payload, check_files=False)["issues"]


if __name__ == "__main__":
    unittest.main()
