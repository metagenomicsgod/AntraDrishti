import importlib.util
import json
import sys
import tempfile
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "bin"))


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


phylo = load("gmp_phylogeny", ROOT / "bin" / "gmp_phylogeny.py")

TAXONOMY = {
    "asv1": "d__Bacteria; p__Bacillota; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__Blautia",
    "asv2": "d__Bacteria; p__Bacillota; c__Clostridia; o__Lachnospirales; f__Lachnospiraceae; g__Blautia",
    "asv3": "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides",
    "asv4": "d__Bacteria; p__Bacillota; c__Clostridia; o__Oscillospirales; f__Ruminococcaceae; g__uncultured",
    "asv5": "d__Bacteria; p__Pseudomonadota; c__Alphaproteobacteria; o__Rickettsiales; f__Mitochondria; g__Mitochondria",
    "asv6": "d__Bacteria; p__Cyanobacteriota; c__Cyanobacteriia; o__Chloroplast; f__Chloroplast",
    "asv7": "d__Eukaryota; p__Ascomycota",
    "asv8": "d__Bacteria",
    "asv9": "Unassigned",
}


def write_inputs(folder: Path):
    tax = folder / "taxonomy.tsv"
    tax.write_text("feature_id\tconsensus_taxonomy\n" + "".join(f"{k}\t{v}\n" for k, v in TAXONOMY.items()))
    table = folder / "table.tsv"
    rows = {"asv1": (50, 10, 0, 5), "asv2": (5, 0, 0, 0), "asv3": (10, 40, 30, 20), "asv4": (8, 8, 8, 8),
            "asv5": (1, 0, 0, 0), "asv6": (0, 2, 0, 0), "asv7": (0, 0, 3, 0), "asv8": (4, 0, 0, 0), "asv9": (0, 0, 0, 6)}
    table.write_text("# Constructed from biom file\n#OTU ID\tS1_16S\tS2_16S\tS3_16S\tS4_16S\n"
                     + "".join(f"{k}\t" + "\t".join(map(str, v)) + "\n" for k, v in rows.items()))
    return tax, table


class NewickTest(unittest.TestCase):
    def test_parse_prune_roundtrip(self):
        root = phylo.parse_newick("((a:0.1,b:0.2)x:0.05,('c d':0.3,(e:0.1,ref1:0.4):0.2):0.1);")
        self.assertEqual({t["name"] for t in phylo.tips(root)}, {"a", "b", "c d", "e", "ref1"})
        pruned = phylo.prune(root, {"a", "b", "e"})
        text = phylo.to_newick(pruned)
        again = phylo.parse_newick(text)
        self.assertEqual({t["name"] for t in phylo.tips(again)}, {"a", "b", "e"})
        e = next(t for t in phylo.tips(again) if t["name"] == "e")
        self.assertAlmostEqual(e["length"], 0.1 + 0.2 + 0.1)  # two unary nodes collapsed, lengths summed
        self.assertIn("'c d'", phylo.to_newick(phylo.parse_newick("('c d':1,x:2);")))

    def test_deep_tree_does_not_recurse(self):
        text = "(" * 5000 + "a:1,b:1" + "):1,c:1" * 4999 + "):1;"
        root = phylo.parse_newick(text)
        self.assertEqual(len(phylo.tips(root)), 5001)
        self.assertEqual(len(phylo.tips(phylo.prune(root, {"a", "b"}))), 2)


class OffTargetTest(unittest.TestCase):
    def test_classes(self):
        got = {k: phylo.offtarget_class(v) for k, v in TAXONOMY.items()}
        self.assertEqual(got["asv5"], "mitochondria")
        self.assertEqual(got["asv6"], "chloroplast")
        self.assertEqual(got["asv7"], "eukaryota")
        self.assertEqual(got["asv8"], "unassigned")
        self.assertEqual(got["asv9"], "unassigned")
        self.assertIsNone(got["asv1"])
        self.assertIsNone(got["asv4"])

    def test_genus_labels(self):
        self.assertEqual(phylo.genus_label(TAXONOMY["asv1"]), "Blautia")
        self.assertEqual(phylo.genus_label(TAXONOMY["asv4"]), "Ruminococcaceae (unnamed genus)")
        self.assertEqual(phylo.genus_label(TAXONOMY["asv8"]), "")

    def test_keep_offtarget_writes_no_ids(self):
        with tempfile.TemporaryDirectory() as tmp:
            tax, _ = write_inputs(Path(tmp))
            result = phylo.offtarget(tax, Path(tmp) / "ids.tsv", Path(tmp) / "s.json", exclude=False)
            self.assertEqual(result["flagged_total"], 5)
            self.assertEqual((Path(tmp) / "ids.tsv").read_text().strip().splitlines(), ["feature-id\tofftarget_class"])


class SummariseAndFigureTest(unittest.TestCase):
    def run_pipeline(self, folder: Path, method: str, multi_region: bool, reference=None):
        tax, table = write_inputs(folder)
        ids, osum = folder / "ids.tsv", folder / "off.json"
        phylo.offtarget(tax, ids, osum)
        flagged = set(line.split("\t")[0] for line in ids.read_text().splitlines()[1:])
        tree_table = folder / "tree_table.tsv"
        # asv4 is "not placed" by the reference: absent from the tree and the tree table.
        tree_table.write_text("".join(l for l in table.read_text().splitlines(True)
                                      if l.split("\t")[0] not in flagged | {"asv4"}))
        tree = folder / "tree.nwk"
        tree.write_text("(((asv1:0.01,asv2:0.02):0.1,ref1:0.2):0.05,((asv3:0.1,ref2:0.1):0.3,ref3:0.4):0.1);")
        qc = phylo.summarise(tree, table, tree_table, ids, osum, method, reference, multi_region,
                             folder / "asv.nwk", folder / "long.tsv", folder / "qc.json")
        return qc, tax, table

    def test_sepp_summary(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            ref = folder / "sepp-refs-gg-13-8.qza"; ref.write_bytes(b"not the real file")
            qc, *_ = self.run_pipeline(folder, "sepp", True, ref)
            self.assertEqual(qc["asvs_in_tree"], 3)
            self.assertEqual(qc["asvs_unplaced"], 1)
            self.assertEqual(qc["offtarget"]["asvs"]["unassigned"], 2)
            self.assertEqual(qc["reference_tips_in_full_tree"], 3)
            self.assertFalse(qc["reference"]["matches_pinned_checksum"])
            self.assertFalse(qc["valid_for_publication"])  # checksum mismatch is a hard stop
            tips = {t["name"] for t in phylo.tips(phylo.parse_newick((folder / "asv.nwk").read_text()))}
            self.assertEqual(tips, {"asv1", "asv2", "asv3"})

    def test_denovo_multi_region_is_not_publishable(self):
        with tempfile.TemporaryDirectory() as tmp:
            qc, *_ = self.run_pipeline(Path(tmp), "denovo", True)
            self.assertFalse(qc["valid_for_publication"])
            self.assertIn("different 16S regions", qc["reasons"][0])
            qc2, *_ = self.run_pipeline(Path(tmp), "denovo", False)
            self.assertTrue(qc2["valid_for_publication"])

    def test_large_phylum_unassigned_share_blocks_publication(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            qc, *_ = self.run_pipeline(folder, "denovo", False)
            self.assertTrue(qc["valid_for_publication"])  # 10 of 218 reads unassigned
            # Same run where most of the gut reads lost their phylum (as when databases disagree on names).
            tax = folder / "taxonomy.tsv"
            tax.write_text(tax.read_text().replace("p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; "
                                                   "f__Bacteroidaceae; g__Bacteroides", "").replace("Bacteria; \n", "Bacteria\n"))
            ids, osum = folder / "ids.tsv", folder / "off.json"
            phylo.offtarget(tax, ids, osum)
            tree = folder / "tree.nwk"
            qc = phylo.summarise(tree, folder / "table.tsv", folder / "tree_table.tsv", ids, osum, "denovo", None,
                                 False, folder / "asv.nwk", folder / "long.tsv", folder / "qc.json")
            self.assertFalse(qc["valid_for_publication"])
            self.assertIn("no phylum", qc["reasons"][0])

    def test_figure_with_groups_and_itol(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            qc, tax, table = self.run_pipeline(folder, "denovo", False)
            meta = folder / "metadata.csv"
            meta.write_text("sample_id,group\nS1,Control\nS2,Control\nS3,Case\nS4,Case\n")
            summary = folder / "view.json"; summary.write_text(json.dumps({"tips": 3}))
            result = phylo.figure(folder / "asv.nwk", tax, table, meta, "group", folder / "qc.json",
                                  folder / "fig.html", folder / "genus.tsv", folder / "itol", 50, summary)
            self.assertEqual(result["genera"], 2)  # Blautia (2 ASVs) + Bacteroides
            # Rings follow the study's group order: the sheet's order, or --group-order.
            self.assertEqual(result["groups"], ["Control", "Case"])
            self.assertIn("FIELD_LABELS\tControl\tCase", (folder / "itol" / "group_heatmap.txt").read_text())
            ordered = phylo.figure(folder / "asv.nwk", tax, table, meta, "group", folder / "qc.json",
                                   folder / "fig2.html", folder / "genus2.tsv", folder / "itol2", 50,
                                   group_order="Case,Control")
            self.assertEqual(ordered["groups"], ["Case", "Control"])
            self.assertIn("group_heatmap.txt", result["itol_files"])
            genus_tree = phylo.parse_newick((folder / "itol" / "genus_tree.nwk").read_text())
            self.assertEqual({t["name"] for t in phylo.tips(genus_tree)}, {"Blautia", "Bacteroides"})
            page = (folder / "fig.html").read_text()
            self.assertIn("substitutions per site", page)
            self.assertIn("Download SVG", page)
            merged = json.loads(summary.read_text())
            self.assertEqual(merged["tips"], 3)
            self.assertIn("tree_qc", merged)
            self.assertEqual(merged["tree_figure"]["genera"], 2)


class PlacementConflictTest(unittest.TestCase):
    """An ASV whose tree neighbours belong to another phylum than its name is flagged."""

    def taxonomy(self):
        tax = {f"b{i}": "d__Bacteria; p__Bacteroidota; c__Bacteroidia; o__Bacteroidales; f__Bacteroidaceae; g__Bacteroides"
               for i in range(6)}
        tax.update({f"p{i}": "d__Bacteria; p__Pseudomonadota; c__Gammaproteobacteria; o__Burkholderiales; "
                             "f__Comamonadaceae; g__Comamonas" for i in range(6)})
        # A Bacillota name placed inside the Pseudomonadota clade, as Lactococcus was in the SEPP test run.
        tax["odd"] = "d__Bacteria; p__Bacillota; c__Bacilli; o__Lactobacillales; f__Streptococcaceae; g__Lactococcus"
        return tax

    TREE = "((b0:0.1,b1:0.1,b2:0.1,b3:0.1,b4:0.1,b5:0.1):0.2,(p0:0.1,p1:0.1,p2:0.1,(p3:0.1,odd:0.05):0.02,p4:0.1,p5:0.1):0.2);"

    def test_misplaced_asv_is_flagged_and_consistent_ones_are_not(self):
        conflicts = phylo.placement_conflicts(phylo.parse_newick(self.TREE), self.taxonomy())
        self.assertEqual(set(conflicts), {"odd"})
        self.assertEqual(conflicts["odd"]["assigned_phylum"], "Bacillota")
        self.assertEqual(conflicts["odd"]["tree_clade_phylum"], "Pseudomonadota")
        self.assertEqual(conflicts["odd"]["clade_support"], 1.0)
        self.assertGreaterEqual(conflicts["odd"]["clade_classified_asvs"], phylo.CONFLICT_MIN_NEIGHBOURS)

    def test_mixed_or_small_neighbourhoods_are_not_flagged(self):
        tax = self.taxonomy()
        # Only 3 classified neighbours in the whole tree: too few to judge.
        self.assertEqual(phylo.placement_conflicts(phylo.parse_newick("(odd:0.1,(p0:0.1,p1:0.1,p2:0.1):0.1);"), tax), {})
        # Neighbours split 50/50 between phyla: below the 80% support rule.
        mixed = "((odd:0.1,(b0:0.1,b1:0.1,b2:0.1,p0:0.1,p1:0.1,p2:0.1):0.1):0.1,(b3:0.1,b4:0.1):0.1);"
        self.assertNotIn("odd", phylo.placement_conflicts(phylo.parse_newick(mixed), tax))

    def test_summary_qc_and_figure_report_the_conflict(self):
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            tax = self.taxonomy()
            (folder / "tax.tsv").write_text("feature_id\tconsensus_taxonomy\n" + "".join(f"{k}\t{v}\n" for k, v in tax.items()))
            table = "#OTU ID\tS1_16S\tS2_16S\n" + "".join(f"{k}\t10\t5\n" for k in tax)
            (folder / "table.tsv").write_text(table); (folder / "tree_table.tsv").write_text(table)
            (folder / "tree.nwk").write_text(self.TREE)
            (folder / "ids.tsv").write_text("feature-id\tofftarget_class\n")
            (folder / "off.json").write_text(json.dumps({"excluded": True, "flagged": {}}))
            qc = phylo.summarise(folder / "tree.nwk", folder / "table.tsv", folder / "tree_table.tsv", folder / "ids.tsv",
                                 folder / "off.json", "sepp", None, True, folder / "asv.nwk", folder / "long.tsv",
                                 folder / "qc.json", taxonomy=folder / "tax.tsv", conflicts_out=folder / "conflicts.tsv")
            self.assertEqual(qc["taxonomy_conflict_asvs"], 1)
            self.assertAlmostEqual(qc["taxonomy_conflict_reads_share"], round(1 / 13, 4))
            self.assertTrue(any("clade of a different phylum" in w for w in qc["warnings"]))
            rows = (folder / "conflicts.tsv").read_text().splitlines()
            self.assertEqual(rows[0].split("\t"), phylo.CONFLICT_COLUMNS)
            self.assertEqual(rows[1].split("\t")[:4], ["odd", "Lactococcus", "Bacillota", "Pseudomonadota"])
            result = phylo.figure(folder / "asv.nwk", folder / "tax.tsv", folder / "table.tsv", None, "group",
                                  folder / "qc.json", folder / "fig.html", folder / "genus.tsv", folder / "itol", 50)
            self.assertEqual(result["genera_placed_in_other_phylum"], ["Lactococcus"])
            self.assertIn("placed in a clade of another phylum", (folder / "fig.html").read_text(encoding="utf-8"))
            genus_rows = {r.split("\t")[0]: r.split("\t") for r in (folder / "genus.tsv").read_text().splitlines()}
            self.assertEqual(genus_rows["Lactococcus"][7], "Pseudomonadota")
            self.assertEqual(genus_rows["Comamonas"][7], "")


class LabelLayoutTest(unittest.TestCase):
    def test_rectangular_tree_sizes_label_column_to_the_longest_name(self):
        source = (ROOT / "bin" / "gmp_phylogeny.py").read_text(encoding="utf-8")
        self.assertIn("labelW=labelWidth(svg,shown,11)", source)
        self.assertNotIn("labelW=170", source)

    def test_taxonomy_dendrogram_labels_sit_above_their_edge(self):
        source = (ROOT / "bin" / "gmp_tree_view.py").read_text(encoding="utf-8")
        self.assertIn("y:n.children.length?n.y-5:n.y+3", source)
        self.assertIn("paint-order:stroke", source)


class ReportTest(unittest.TestCase):
    def test_section(self):
        report = load("gmp_report", ROOT / "bin" / "gmp_report.py")
        old = report.phylogeny_section({"tips": 10, "named_tips": 9})
        self.assertIn("Taxonomy hierarchy", old)
        self.assertNotIn('id="phylogeny"', old)  # no real-tree claim for results without tree QC
        qc = {"method": "sepp", "method_text": "SEPP", "valid_for_publication": True, "asvs_in_tree": 5,
              "asvs_total": 7, "on_target_reads_in_tree": 0.97, "offtarget": {"excluded": True, "asvs": {}, "reads": {}},
              "reference": {"name": "SILVA 128 SEPP reference", "sha256": "ab" * 32}, "warnings": [], "reasons": []}
        html = report.phylogeny_section({"tips": 5, "tree_qc": qc, "tree_figure": {"genera": 4}})
        self.assertIn("phylogeny_figure.html", html)
        self.assertIn("Janssen", html)
        self.assertIn("Tree QC passed", html)
        bad = report.phylogeny_section({"tree_qc": dict(qc, method="denovo", valid_for_publication=False,
                                                         reasons=["De novo alignment of ASVs from different 16S regions"])})
        self.assertIn("not suitable for publication", bad)


class WiringTest(unittest.TestCase):
    def test_pipeline(self):
        module = (ROOT / "modules" / "generic_16s" / "phylogeny.nf").read_text()
        self.assertIn("qiime fragment-insertion sepp", module)
        self.assertIn("--p-exclude-ids", module)
        self.assertIn("gmp_phylogeny.py figure", module)
        self.assertIn("--conflicts phylogeny/taxonomy_tree_conflicts.tsv", module)
        self.assertIn("emit: taxonomy_conflicts", module)
        self.assertIn("--metadata ${metadata} --group-column '${params.statistics_group_column}' ${group_order}", module)
        main = (ROOT / "main.nf").read_text()
        self.assertIn("ION_16S_PHYLOGENY.out.table", main)  # UniFrac/Faith use the filtered tree table
        self.assertIn("GENERIC_16S_PHYLOGENY.out.table", main)
        config = (ROOT / "nextflow.config").read_text()
        self.assertIn("params.phylogeny_method = 'auto'", config)
        schema = json.loads((ROOT / "nextflow_schema.json").read_text())
        text = json.dumps(schema)
        for key in ("phylogeny_method", "sepp_reference", "phylogeny_exclude_offtarget", "phylogeny_figure_genera"):
            self.assertIn(key, text)

    def test_studio_choice(self):
        sys.path.insert(0, str(ROOT))
        import studio.server as server
        with tempfile.TemporaryDirectory() as tmp:
            server.SEPP_DIR = Path(tmp)
            self.assertEqual(server.phylogeny_choice({}), {"phylogeny_method": "denovo"})
            (Path(tmp) / "sepp-refs-gg-13-8.qza").write_bytes(b"x")
            (Path(tmp) / "sepp-refs-silva-128.qza").write_bytes(b"x")
            best = server.phylogeny_choice({})
            self.assertTrue(best["sepp_reference"].endswith("sepp-refs-silva-128.qza"))
            gg = server.phylogeny_choice({"phylogeny_reference": "sepp-refs-gg-13-8.qza"})
            self.assertTrue(gg["sepp_reference"].endswith("sepp-refs-gg-13-8.qza"))
            self.assertEqual(server.phylogeny_choice({"phylogeny_reference": "denovo"}), {"phylogeny_method": "denovo"})
            with self.assertRaises(ValueError):
                server.phylogeny_choice({"phylogeny_reference": "missing.qza"})
        page = (ROOT / "studio" / "static" / "index.html").read_text(encoding="utf-8")
        self.assertIn('name="phylogeny_reference"', page)

    def test_studio_memory_defaults_fit_this_machine(self):
        import studio.server as server
        limit = server.machine_limits()["memory_gb"]
        defaults = server.memory_defaults()
        for value in defaults.values():
            self.assertLessEqual(int(value.split()[0]), limit or 20)
        with tempfile.TemporaryDirectory() as tmp:
            params = server.create_params({"analysis_mode": "generic_16s"}, Path(tmp))
        self.assertEqual(params["memory_high"], defaults["memory_high"])
        if limit:
            self.assertEqual(params["max_memory"], f"{limit} GB")
            self.assertGreaterEqual(params["max_cpus"], 1)

    def test_runs_list_refreshes_while_a_run_is_active(self):
        # The run monitor polls every 3 s; the Runs list must too, or the two show different percentages.
        script = (ROOT / "studio" / "static" / "app.js").read_text(encoding="utf-8")
        self.assertIn("scheduleRunsRefresh(active > 0)", script)
        self.assertIn("function scheduleRunsRefresh(active)", script)


if __name__ == "__main__":
    unittest.main()
