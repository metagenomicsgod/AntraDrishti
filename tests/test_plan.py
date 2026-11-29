import json
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))
from gmp_plan import build


class PlanTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalog = json.loads((ROOT / "config" / "process_catalog.json").read_text())

    def test_combined_panel_plan_contains_supported_branches(self):
        plan = build(self.catalog, "ion_16s_pool", {})
        self.assertIn("ion_asv_inference", {step["id"] for step in plan})
        target_plan = build(self.catalog, "ion_target_species_pool", {})
        self.assertIn("target_species_import", {step["id"] for step in target_plan})

    def test_removed_analysis_branch_is_rejected(self):
        with self.assertRaises(ValueError):
            build(self.catalog, "removed_mode", {})


if __name__ == "__main__":
    unittest.main()
