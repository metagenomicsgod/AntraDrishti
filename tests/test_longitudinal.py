import csv
import json
import random
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import gmp_longitudinal as lon  # noqa: E402
import gmp_report as report  # noqa: E402


def write_inputs(folder: Path, timepoints=("T0", "T1", "T2"), drop=(), extra_rows=None, order_column=True):
    """Two groups x three subjects x timepoints. Genus Up rises at T2 in group A only."""
    samples, meta, table = [], [], {"asvA": [], "asvB": [], "asvUp": []}
    for g, group in enumerate(("A", "B")):
        for s in range(3):
            subject = f"{group}{s + 1}"
            for t, tp in enumerate(timepoints):
                sample = f"{subject}-{t}_16S"
                if sample in drop:
                    continue
                samples.append(sample)
                meta.append({"sample_id": sample, "group": group, "subject_id": subject,
                             "timepoint": tp if order_column else "", "control_type": "sample"})
                rise = 300 if (group == "A" and t == 2) else 0
                table["asvA"].append(500 + 40 * s + 10 * t)
                table["asvB"].append(400 + 25 * s - 5 * t + 30 * g)
                table["asvUp"].append(100 + rise + 7 * s)
    for row in extra_rows or []:
        meta.append(row)
    tab = folder / "table.tsv"
    tab.write_text("# Constructed from biom file\n#OTU ID\t" + "\t".join(samples) + "\n"
                   + "".join(f"{f}\t" + "\t".join(str(v) for v in values) + "\n" for f, values in table.items()))
    tax = folder / "taxonomy.tsv"
    tax.write_text("feature_id\tconsensus_taxonomy\n"
                   "asvA\td__Bacteria; p__Firmicutes; c__Clostridia; o__X; f__Y; g__Roseburia\n"
                   "asvB\td__Bacteria; p__Bacteroidota; c__Bacteroidia; o__X; f__Y; g__Bacteroides\n"
                   "asvUp\td__Bacteria; p__Proteobacteria; c__Gammaproteobacteria; o__X; f__Y; g__Parasutterella\n")
    md = folder / "metadata.csv"
    with md.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=["sample_id", "group", "subject_id", "timepoint", "control_type"])
        writer.writeheader()
        writer.writerows(meta)
    return tab, tax, md


def run(folder: Path, **kwargs):
    tab, tax, md = write_inputs(folder, **{k: kwargs.pop(k) for k in list(kwargs)
                                           if k in ("timepoints", "drop", "extra_rows", "order_column")})
    options = dict(group_column="group", subject_column="subject_id", timepoint_column="timepoint", order=[],
                   baseline="", group_order=[], distance_dir=None, permutations=199, seed=3, depth=0)
    options.update(kwargs)
    summary = lon.run(tab, tax, md, folder / "out", **options)
    return summary, folder / "out"


def tsv(path: Path) -> list[dict]:
    with path.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


class WilcoxonTest(unittest.TestCase):
    def test_matches_r_reference_example(self):
        # R ?wilcox.test, depression example: V = 40, two-sided p = 0.03906.
        x = [1.83, 0.50, 1.62, 2.48, 1.68, 1.88, 1.55, 3.06, 1.30]
        y = [0.878, 0.647, 0.598, 2.05, 1.06, 1.29, 1.06, 3.14, 1.29]
        result = lon.wilcoxon_signed_rank([a - b for a, b in zip(x, y)])
        self.assertEqual(result["v"], 40)
        self.assertAlmostEqual(result["p_value"], 0.0390625, places=6)

    def test_small_samples_and_zeros(self):
        self.assertAlmostEqual(lon.wilcoxon_signed_rank([1, 2, 3, 4, 5])["p_value"], 2 / 32)
        self.assertEqual(lon.wilcoxon_signed_rank([0, 0])["p_value"], 1.0)
        tied = lon.wilcoxon_signed_rank([1, 1, -1, 2, 0])
        self.assertEqual(tied["n_nonzero"], 4)
        self.assertLessEqual(tied["p_value"], 1.0)

    def test_normal_approximation_for_large_n(self):
        result = lon.wilcoxon_signed_rank([i + 0.5 for i in range(30)])
        self.assertEqual(result["method"], "normal approximation")
        self.assertLess(result["p_value"], 1e-4)


class OrderTest(unittest.TestCase):
    def test_numbered_labels_are_ordered_by_number(self):
        order, source, problem = lon.timepoint_order(["Day 30", "Day 0", "Day 120", "Day 60"], [])
        self.assertEqual(order, ["Day 0", "Day 30", "Day 60", "Day 120"])
        self.assertEqual(problem, "")

    def test_words_need_an_order(self):
        order, _, problem = lon.timepoint_order(["Before", "During", "After"], [])
        self.assertIsNone(order)
        self.assertIn("timepoint_order", problem)
        order, _, problem = lon.timepoint_order(["before", "After", "During"], ["Before", "During", "After"])
        self.assertEqual(order, ["Before", "During", "After"])

    def test_values_missing_from_the_order_are_reported(self):
        _, _, problem = lon.timepoint_order(["Before", "Later"], ["Before", "After"])
        self.assertIn("Later", problem)


class PermanovaTest(unittest.TestCase):
    def test_repeat_samples_do_not_count_as_independent_people(self):
        # Four subjects, five near-identical samples each; subjects differ, groups do not.
        rng = random.Random(1)
        centres = [0.0, 1.0, 0.1, 1.1]  # A1, A2, B1, B2: group means are equal
        points, labels, blocks = [], [], []
        for index, centre in enumerate(centres):
            for _ in range(5):
                points.append(centre + rng.uniform(-0.01, 0.01))
                labels.append("A" if index < 2 else "B")
                blocks.append(f"S{index}")
        dist = [[abs(a - b) for b in points] for a in points]
        between = lon.permanova(dist, labels, blocks, "between", 199, random.Random(2))
        self.assertGreater(between["p_value"], 0.3)

    def test_within_subject_permutation_keeps_labels_inside_subject(self):
        points = [0, 0.1, 0.2, 5, 5.1, 5.2]
        labels = ["T0", "T1", "T2", "T0", "T1", "T2"]
        blocks = ["S1"] * 3 + ["S2"] * 3
        dist = [[abs(a - b) for b in points] for a in points]
        result = lon.permanova(dist, labels, blocks, "within", 99, random.Random(0))
        self.assertIsNotNone(result["p_value"])
        self.assertGreaterEqual(result["p_value"], 1 / 100)


class RunTest(unittest.TestCase):
    def test_change_tests_and_files(self):
        with tempfile.TemporaryDirectory() as directory:
            summary, out = run(Path(directory))
            self.assertEqual(summary["status"], "AVAILABLE")
            self.assertEqual(summary["timepoints"], ["T0", "T1", "T2"])
            self.assertEqual(summary["subjects_per_group"], {"A": 3, "B": 3})
            means = {(r["group"], r["timepoint"], r["taxon"]): float(r["mean_change_percentage_points"])
                     for r in tsv(out / "mean_change_genus.tsv")}
            self.assertGreater(means[("A", "T2", "Parasutterella")], 10)
            self.assertLess(abs(means[("B", "T2", "Parasutterella")]), 2)
            self.assertEqual(means[("A", "T0", "Parasutterella")], 0.0)
            tests = tsv(out / "paired_alpha_tests.tsv")
            self.assertTrue({"shannon", "observed_features", "simpson", "chao1", "ace", "inverse_simpson"}
                            <= {r["metric"] for r in tests})
            self.assertEqual(len([r for r in tests if r["metric"] == "shannon"]), 4)  # 2 groups x 2 later timepoints
            self.assertTrue(all(r["note"] for r in tests))  # 3 subjects per group
            perm = tsv(out / "permanova.tsv")
            self.assertEqual({r["permutation"] for r in perm}, {"within subject (strata)", "whole subjects"})
            self.assertIn("<svg", (out / "longitudinal.html").read_text(encoding="utf-8"))

    def test_missing_timepoint_and_missing_baseline(self):
        with tempfile.TemporaryDirectory() as directory:
            summary, out = run(Path(directory), drop=("A1-1_16S", "B2-0_16S"))
            self.assertEqual(summary["status"], "AVAILABLE")
            self.assertEqual(summary["subjects_without_baseline"], ["B2"])
            self.assertIn({"subject_id": "A1", "timepoint": "T1"}, summary["missing_subject_timepoints"])
            change = tsv(out / "change_from_baseline_phylum.tsv")
            self.assertNotIn("B2", {r["subject_id"] for r in change})
            shannon_b = [r for r in tsv(out / "paired_alpha_tests.tsv")
                         if r["metric"] == "shannon" and r["group"] == "B" and r["timepoint"] == "T1"]
            self.assertEqual(shannon_b[0]["subjects"], "2")

    def test_no_timepoints_or_no_repeats_is_not_available(self):
        with tempfile.TemporaryDirectory() as directory:
            summary, out = run(Path(directory), order_column=False)
            self.assertEqual(summary["status"], "NOT_AVAILABLE")
            self.assertIn("no sample has both", summary["reason"])
            self.assertTrue((out / "longitudinal.html").is_file())
        with tempfile.TemporaryDirectory() as directory:
            summary, _ = run(Path(directory), timepoints=("Before", "During", "After"))
            self.assertEqual(summary["status"], "NOT_AVAILABLE")
            self.assertIn("timepoint_order", summary["reason"])
        with tempfile.TemporaryDirectory() as directory:
            summary, _ = run(Path(directory), timepoints=("Before", "During", "After"),
                             order=["Before", "During", "After"], baseline="During")
            self.assertEqual(summary["status"], "AVAILABLE")
            self.assertEqual(summary["baseline"], "During")

    def test_group_that_changes_within_subject_is_pooled(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            tab, tax, md = write_inputs(folder)
            with md.open(encoding="utf-8") as handle:
                rows = list(csv.DictReader(handle))
            for row in rows:  # group now describes the phase, not the person
                row["group"] = "on_treatment" if row["timepoint"] == "T1" else "off_treatment"
            with md.open("w", newline="", encoding="utf-8") as handle:
                writer = csv.DictWriter(handle, fieldnames=list(rows[0]))
                writer.writeheader()
                writer.writerows(rows)
            summary = lon.run(tab, tax, md, folder / "out", "group", "subject_id", "timepoint", [], "", [], None,
                              99, 1, 0)
            self.assertEqual(summary["groups"], [lon.ALL_SUBJECTS])
            self.assertFalse(summary["group_between_subjects"])
            self.assertTrue(any("changes within" in w for w in summary["warnings"]))

    def test_controls_are_excluded_and_unifrac_used_when_present(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            tab, tax, md = write_inputs(folder, extra_rows=[{"sample_id": "NEG_16S", "group": "", "subject_id": "NEG",
                                                             "timepoint": "T0", "control_type": "negative_control"}])
            samples = tab.read_text().splitlines()[1].split("\t")[1:]
            dist_dir = folder / "distances"
            dist_dir.mkdir()
            for name in ("weighted_unifrac", "unweighted_unifrac"):
                lines = ["\t" + "\t".join(samples)]
                for i, a in enumerate(samples):
                    lines.append(a + "\t" + "\t".join(f"{abs(i - j) / len(samples):.4f}" for j in range(len(samples))))
                (dist_dir / f"{name}_distance_matrix.tsv").write_text("\n".join(lines) + "\n")
            (dist_dir / "faith_pd_vector.tsv").write_text("\tfaith_pd\n" + "".join(f"{s}\t{i + 1}\n"
                                                                                  for i, s in enumerate(samples)))
            summary = lon.run(tab, tax, md, folder / "out", "group", "subject_id", "timepoint", [], "", [],
                              dist_dir, 99, 1, 0)
            self.assertIn("weighted_unifrac", summary["distances"])
            self.assertIn("faith_pd", summary["alpha_metrics"])
            self.assertEqual(summary["subjects"], 6)  # NEG control left out


class ReportTest(unittest.TestCase):
    def test_over_time_view_and_diversity_note(self):
        data = {"status": "AVAILABLE", "subjects": 6, "subjects_per_group": {"A": 3, "B": 3},
                "timepoints": ["T0", "T1"], "baseline": "T0", "missing_subject_timepoints": [],
                "paired_tests": 2, "paired_tests_q_below_0_05": 0, "warnings": ["check this"],
                "permanova": [{"distance": "bray_curtis", "test": "group", "group": "between groups",
                               "timepoint": "all", "subjects": 6, "r2": 0.1, "p_value": 0.5, "q_value": 0.5}]}
        fake = {"summaries": [{"file": "generic_16s.longitudinal_summary.json", "data": data}]}
        items = report._longitudinal_items(fake)
        panel = report._longitudinal_panel(items)
        self.assertIn("statistics/generic_16s/longitudinal/longitudinal.html", panel)
        self.assertIn("check this", panel)
        self.assertIn("Over time view", report._longitudinal_note(items))
        off = {"summaries": [{"file": "generic_16s.longitudinal_summary.json",
                              "data": {"status": "NOT_AVAILABLE", "reason": "no sample has both x"}}]}
        self.assertEqual(report._longitudinal_panel(report._longitudinal_items(off)), "")
        self.assertEqual(report._longitudinal_note(report._longitudinal_items(off)), "")


if __name__ == "__main__":
    unittest.main()
