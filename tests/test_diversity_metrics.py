import math
import random
import sys
import tempfile
import unittest
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))

import gmp_diversity_metrics as dm  # noqa: E402
import gmp_diversity_view as view  # noqa: E402
import gmp_statistics as stats  # noqa: E402


class AlphaTest(unittest.TestCase):
    COUNTS = [10, 5, 3, 2, 2, 1, 1, 1, 0, 0]

    def test_chao1_bias_corrected(self):
        # S = 8, F1 = 3, F2 = 2: 8 + 3*2 / (2*3) = 9 (vegan estimateR S.chao1)
        self.assertAlmostEqual(dm.chao1(self.COUNTS), 9.0)
        self.assertIsNone(dm.chao1([0.5, 0.25, 0.25]))

    def test_ace_by_hand(self):
        # All 8 taxa rare (<= 10): N_rare = 25, F1 = 3, C = 1 - 3/25 = 0.88
        # sum i(i-1)F_i = 10*9 + 5*4 + 3*2 + 2*2*1*2 = 90 + 20 + 6 + 4 = 120
        gamma = max(8 / 0.88 * 120 / (25 * 24) - 1, 0)
        self.assertAlmostEqual(dm.ace(self.COUNTS), 8 / 0.88 + 3 / 0.88 * gamma)
        self.assertIsNone(dm.ace([1, 1, 1]))  # all singletons: undefined
        self.assertEqual(dm.ace([20, 30]), 2.0)

    def test_coverage_inverse_simpson_fisher(self):
        self.assertAlmostEqual(dm.goods_coverage(self.COUNTS), 1 - 3 / 25)
        values = dm.alpha_metrics([5, 5, 5, 5])
        self.assertAlmostEqual(values["inverse_simpson"], 4.0)
        self.assertAlmostEqual(values["simpson"], 0.75)
        self.assertAlmostEqual(values["evar"], 1.0)
        self.assertAlmostEqual(values["pielou"], 1.0)
        a = dm.fisher_alpha(self.COUNTS)
        self.assertAlmostEqual(a * math.log(1 + 25 / a), 8, places=6)
        self.assertIsNone(dm.fisher_alpha([1, 1, 1]))

    def test_gini_and_rarity(self):
        self.assertAlmostEqual(dm.gini([0, 0, 0, 1]), 0.75)
        self.assertAlmostEqual(dm.gini([1, 1, 1, 1]), 0.0)
        values = dm.alpha_metrics([9990, 5, 5])  # two taxa at 0.05 %
        self.assertAlmostEqual(values["low_abundance_rarity"], 0.001)


class BetaTest(unittest.TestCase):
    def test_jensen_shannon_bounds(self):
        self.assertAlmostEqual(dm.jensen_shannon([1, 0], [0, 1]), 1.0)
        self.assertAlmostEqual(dm.jensen_shannon([2, 2], [5, 5]), 0.0)

    def test_aitchison_is_scale_invariant(self):
        d = dm.aitchison_matrix([[10, 20, 30], [100, 200, 300], [30, 20, 10]], pseudocount=0.0)
        self.assertAlmostEqual(d[0][1], 0.0)
        self.assertGreater(d[0][2], 1)

    def test_nmds_recovers_planar_points(self):
        rng = random.Random(4)
        points = [[rng.uniform(0, 10), rng.uniform(0, 10)] for _ in range(12)]
        dist = [[math.dist(a, b) for b in points] for a in points]
        coords, stress = dm.nmds(dist, seed=1)
        self.assertLess(stress, 0.05)
        self.assertEqual(len(coords), 12)

    def test_anosim_separates_groups(self):
        points = [0, 0.1, 0.2, 0.15, 5, 5.1, 5.2, 5.05]
        labels = ["A"] * 4 + ["B"] * 4
        dist = [[abs(a - b) for b in points] for a in points]
        result = dm.anosim(dist, labels, 199, random.Random(1))
        self.assertAlmostEqual(result["r"], 1.0)
        self.assertLess(result["p_value"], 0.05)


class RankTestTest(unittest.TestCase):
    def test_kruskal_matches_r_example(self):
        # R ?kruskal.test: Kruskal-Wallis chi-squared = 0.77143, df = 2, p-value = 0.68
        x = [2.9, 3.0, 2.5, 2.6, 3.2]
        y = [3.8, 2.7, 4.0, 2.4]
        z = [2.8, 3.4, 3.7, 2.2, 2.0]
        result = dm.kruskal_wallis(x + y + z, ["x"] * 5 + ["y"] * 4 + ["z"] * 5)
        self.assertAlmostEqual(result["h"], 0.77143, places=4)
        self.assertAlmostEqual(result["p_value"], 0.68, places=2)

    def test_chi2_sf_known_values(self):
        self.assertAlmostEqual(dm.chi2_sf(3.841459, 1), 0.05, places=5)
        self.assertAlmostEqual(dm.chi2_sf(5.991465, 2), 0.05, places=5)

    def test_rank_sum_exact_matches_enumeration(self):
        x, y = [1.1, 2.3, 5.0, 7.2], [3.3, 4.4, 6.6, 8.8, 9.9]
        observed = dm.rank_sum(x, y)
        self.assertEqual(observed["method"], "exact")
        combined = x + y
        u_obs = observed["w"]
        u_values = []
        for chosen in combinations(range(9), 4):
            r = dm.ranks(combined)
            u_values.append(sum(r[i] for i in chosen) - 10)
        expected_lo = min(u_obs, 20 - u_obs)
        p = 2 * sum(u <= expected_lo for u in u_values) / len(u_values)
        self.assertAlmostEqual(observed["p_value"], min(1.0, p))

    def test_rank_sum_with_ties_uses_normal(self):
        self.assertEqual(dm.rank_sum([1, 1, 2], [2, 3, 3])["method"], "normal approximation")

    def test_alpha_group_tests_rows(self):
        rows = [{"g": g, "shannon": v} for g, v in zip("AAABBBCCC", [1, 1.2, 1.1, 2, 2.2, 2.1, 3, 3.1, 3.2])]
        out = dm.alpha_group_tests(rows, "g", ["shannon"], ["A", "B", "C"])
        self.assertEqual([r["comparison"] for r in out], ["all groups", "A vs B", "A vs C", "B vs C"])
        self.assertTrue(all(r["q_value"] is not None for r in out[1:]))


def write_table(folder: Path) -> tuple[Path, Path]:
    table = folder / "table.tsv"
    samples = [f"S{i}" for i in range(8)]
    rows = {"f1": [50, 60, 55, 52, 5, 8, 6, 7], "f2": [10, 12, 9, 11, 60, 55, 58, 62],
            "f3": [1, 2, 1, 0, 2, 1, 1, 2], "f4": [0, 1, 2, 1, 0, 0, 1, 1]}
    table.write_text("#OTU ID\t" + "\t".join(samples) + "\n"
                     + "".join(f"{k}\t" + "\t".join(map(str, v)) + "\n" for k, v in rows.items()))
    meta = folder / "meta.csv"
    meta.write_text("sample_id,group\n" + "".join(f"S{i},{'A' if i < 4 else 'B'}\n" for i in range(8)))
    return table, meta


class IntegrationTest(unittest.TestCase):
    def test_dashboard_has_new_metrics_and_nmds(self):
        with tempfile.TemporaryDirectory() as directory:
            table, meta = write_table(Path(directory))
            data = view.calculate(table, meta, "group")
            keys = [m[0] for m in data["alpha_metrics"]]
            for key in ("chao1", "ace", "inverse_simpson", "fisher_alpha", "evar", "gini_dominance",
                        "low_abundance_rarity", "goods_coverage"):
                self.assertIn(key, keys)
            self.assertEqual(list(data["beta"]), ["Bray-Curtis", "Jaccard", "Jensen-Shannon", "Aitchison"])
            self.assertIn("nmds", data["beta"]["Bray-Curtis"])
            out = Path(directory) / "view.html"
            view.render(data, out, "box", "nmds")
            page = out.read_text(encoding="utf-8")
            self.assertIn('data-beta-view="nmds"', page)
            self.assertIn("Chao1", page)

    def test_relative_tables_drop_count_metrics(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            table = folder / "rel.tsv"
            table.write_text("#OTU ID\tA\tB\tC\nf1\t0.5\t0.2\t0.3\nf2\t0.5\t0.8\t0.7\n")
            data = view.calculate(table, None, "group")
            keys = [m[0] for m in data["alpha_metrics"]]
            self.assertNotIn("chao1", keys)
            self.assertIn("shannon", keys)

    def test_cohort_statistics_alpha_tests_and_anosim(self):
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            table, meta = write_table(folder)
            summary = stats.run(table, meta, folder / "out", "group", 99, 17, 3)
            self.assertIsNotNone(summary["anosim"])
            self.assertIn("chao1", summary["alpha_metrics"])
            self.assertTrue(summary["alpha_group_tests"])
            header = (folder / "out" / "alpha_group_tests.tsv").read_text().splitlines()[0]
            self.assertTrue(header.startswith("metric\tcomparison"))
            self.assertEqual(summary["repeated_subjects"], 0)

    def test_report_panel_shows_anosim_alpha_tests_and_repeat_note(self):
        import gmp_report as report
        with tempfile.TemporaryDirectory() as directory:
            folder = Path(directory)
            table, meta = write_table(folder)
            meta.write_text("sample_id,group,subject_id\n"
                            + "".join(f"S{i},{'A' if i < 4 else 'B'},P{i // 2}\n" for i in range(8)))
            summary = stats.run(table, meta, folder / "out", "group", 99, 17, 3)
            self.assertEqual(summary["repeated_subjects"], 4)
            results = folder / "results"
            (results / "statistics" / "generic_16s").mkdir(parents=True)
            (results / "statistics" / "generic_16s" / "generic_16s.statistics_summary.json").write_text(
                __import__("json").dumps(summary), encoding="utf-8")
            page = report.render_html(report.collect(results))
            self.assertIn("ANOSIM p", page)
            self.assertIn("sampled more than once", page)
            self.assertIn("Kruskal-Wallis", page)


if __name__ == "__main__":
    unittest.main()
