import json
import os
import re
import tempfile
import unittest
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


class PipelineStructureTests(unittest.TestCase):
    def test_all_local_includes_exist(self):
        missing = []
        for source in [ROOT / "main.nf", *ROOT.glob("workflows/*.nf")]:
            text = source.read_text(encoding="utf-8")
            for relative in re.findall(r"from\s+['\"]([^'\"]+)['\"]", text):
                target = (source.parent / relative).with_suffix(".nf")
                if not target.exists():
                    missing.append(f"{source.relative_to(ROOT)} -> {target}")
        self.assertEqual(missing, [])

    def test_every_included_process_supports_the_stub_matrix(self):
        # tests/stub_matrix/run.sh runs the whole graph with -stub-run. Processes without a
        # stub run their real script, which is only acceptable for stdlib-Python steps.
        real_in_stub_run = {"VALIDATE_INPUTS_PROCESS", "ROUTE_VALIDATED_MANIFEST", "EXPAND_LIBRARY_METADATA"}
        sources = {ROOT / "main.nf", *ROOT.glob("workflows/*.nf")}
        for source in list(sources):
            for relative in re.findall(r"from\s+['\"]([^'\"]+)['\"]", source.read_text(encoding="utf-8")):
                sources.add((source.parent / relative).with_suffix(".nf").resolve())
        missing = []
        for source in sources:
            text = source.read_text(encoding="utf-8")
            for match in re.finditer(r"^process (\w+) \{\s*$(.*?)^\}", text, re.M | re.S):
                if match.group(1) not in real_in_stub_run and not re.search(r"^\s*stub:\s*$", match.group(2), re.M):
                    missing.append(match.group(1))
        self.assertEqual(sorted(missing), [])

    def test_nextflow_parameters_are_declared(self):
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        declared = set(re.findall(r"params\.([A-Za-z0-9_]+)\s*=", config))
        used = set()
        for source in [ROOT / "main.nf", *ROOT.glob("workflows/*.nf"), *ROOT.glob("modules/**/*.nf")]:
            used.update(re.findall(r"params\.([A-Za-z0-9_]+)", source.read_text(encoding="utf-8")))
        self.assertEqual(sorted(used - declared), [])

    def test_schema_and_config_cover_scientific_switches(self):
        schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        properties = schema["properties"]
        required = {
            "run_picrust2",
            "run_target_function", "ion_target_function_database",
            "picrust2_min_feature_count", "picrust2_min_prevalence", "picrust2_max_features",
            "silva_classifier", "gtdb_ssu_classifier", "greengenes2_classifier",
            "ncbi_16s_classifier", "database_manifest",
            "run_ancombc2", "ancombc2_min_group_size", "ancombc2_prevalence_cutoff",
            "ancombc2_alpha", "ancombc2_reference_level", "ancombc2_contrasts",
            "diversity_alpha_view", "diversity_beta_view",
        }
        self.assertEqual(sorted(required - properties.keys()), [])

    def test_picrust2_filters_only_its_private_input_copy(self):
        module = (ROOT / "modules/generic_16s/picrust2.nf").read_text(encoding="utf-8")
        self.assertIn("gmp_picrust2_filter.py", module)
        self.assertIn("--min-total-count ${params.picrust2_min_feature_count}", module)
        self.assertIn("--min-prevalence ${params.picrust2_min_prevalence}", module)
        self.assertIn("--max-features ${params.picrust2_max_features}", module)
        self.assertIn("--audit-json picrust2/feature_filter_summary.json", module)
        self.assertIn("feature-table.filtered.biom", module)
        self.assertIn("dna-sequences.filtered.fasta", module)

    def test_picrust2_uses_native_scratch_and_retries_external_termination(self):
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("scratch = true", config)
        self.assertIn("maxRetries = 2", config)
        self.assertIn("task.exitStatus in [137, 143]", config)
        self.assertIn("task.attempt <= 2 ? 'retry' : 'ignore'", config)

    def test_picrust2_places_asvs_in_bounded_epa_ng_chunks(self):
        module = (ROOT / "modules/generic_16s/picrust2.nf").read_text(encoding="utf-8")
        shim = (ROOT / "bin/gmp_epa_ng_chunked.sh").read_text(encoding="utf-8")
        self.assertIn("gmp_epa_ng_chunked.sh epa_ng_chunked/epa-ng", module)
        self.assertIn('export PATH="\\$PWD/epa_ng_chunked:\\$PATH"', module)
        self.assertLess(module.index("epa_ng_chunked:"), module.index("picrust2_pipeline.py"))
        self.assertIn('exec "$real" "${args[@]}"', shim)
        self.assertNotIn("\r\n", shim)

    def test_picrust2_runs_under_memory_cap_and_reports_overrun_without_retry(self):
        module = (ROOT / "modules/generic_16s/picrust2.nf").read_text(encoding="utf-8")
        helper = (ROOT / "bin/gmp_memory_capped.sh").read_text(encoding="utf-8")
        self.assertIn("bin/gmp_memory_capped.sh picrust2_pipeline.py", module)
        self.assertIn("grep -q '^memory_cap_exceeded'", module)
        self.assertIn("memory limit set to protect the computer", module)
        self.assertIn('-p MemoryMax="${cap_mb}M"', helper)
        self.assertIn("-p OOMPolicy=kill", helper)
        self.assertIn('exec "$@"', helper)  # uncapped fallback without systemd
        self.assertNotIn("\r\n", helper)

    def test_memory_cap_helper_passes_through_results(self):
        import subprocess
        import shutil
        if shutil.which("bash") is None or not Path("/proc/meminfo").exists():
            self.skipTest("needs Linux bash")
        helper = str(ROOT / "bin/gmp_memory_capped.sh")
        with tempfile.TemporaryDirectory() as tmp:
            env = {**os.environ, "GMP_MEMORY_CAP_STATUS": str(Path(tmp) / "status")}
            ok = subprocess.run(["bash", helper, "python3", "-c", "print('hi')"], capture_output=True, text=True, env=env)
            failed = subprocess.run(["bash", helper, "python3", "-c", "import sys; sys.exit(3)"], env=env)
        self.assertEqual((ok.returncode, ok.stdout.strip()), (0, "hi"))
        self.assertEqual(failed.returncode, 3)

    def test_wsl_profile_keeps_optional_picrust_from_blocking_core_report(self):
        config = (ROOT / "config/wsl-stable.config").read_text(encoding="utf-8")
        self.assertIn("task.attempt <= 2 ? 'retry' : 'ignore'", config)

    def test_studio_launcher_runs_as_persistent_daemon(self):
        launcher = (ROOT / "studio/start-linux.sh").read_text(encoding="utf-8")
        self.assertIn("nohup setsid python3 studio/server.py", launcher)
        self.assertIn("studio.pid", launcher)
        self.assertIn("/api/health", launcher)
        self.assertIn("--foreground", launcher)

    def test_windows_launchers_open_studio_as_an_app_with_desktop_icon(self):
        windows = ROOT / "windows"
        helper = (windows / "studio-window.ps1").read_text(encoding="utf-8")
        self.assertIn("function Open-StudioWindow", helper)
        self.assertIn("--app=", helper)
        # Every launcher opens the same app window, never a bare browser tab.
        for name in ("start-studio-native.ps1", "start-studio.ps1", "open-studio.ps1"):
            script = (windows / name).read_text(encoding="utf-8")
            self.assertIn("studio-window.ps1", script, name)
            self.assertNotIn("Start-Process $url\n", script.replace("\r\n", "\n"), name)
        shortcut = (windows / "create-desktop-shortcut.ps1").read_text(encoding="utf-8")
        self.assertIn("--headless powershell.exe", shortcut)  # no console window on double-click
        self.assertIn("antradrishti.ico", shortcut)
        self.assertIn("-Stop", shortcut)
        self.assertIn("CommonDesktopDirectory", shortcut)  # -AllUsers
        self.assertIn("create-desktop-shortcut.ps1", (ROOT / "START_ANTRADRISHTI_STUDIO.cmd").read_text(encoding="utf-8"))
        icon = (windows / "antradrishti.ico").read_bytes()
        self.assertEqual(icon[:4], b"\x00\x00\x01\x00")  # ICO header
        self.assertEqual(icon, (ROOT / "studio/static/favicon.ico").read_bytes())

    def test_windows_studio_converts_run_files_before_launch_and_resume(self):
        server = (ROOT / "studio/server.py").read_text(encoding="utf-8")
        launch = server[server.index("def launch_run("):server.index("def resume_run(")]
        resume = server[server.index("def resume_run("):]
        self.assertIn("convert_run_files_for_wsl(run_dir)", launch)
        self.assertLess(launch.index("convert_run_files_for_wsl"), launch.index("build_command("))
        self.assertIn("convert_run_files_for_wsl(run_dir, backup=True)", resume)
        self.assertLess(resume.index("convert_run_files_for_wsl"), resume.index("build_command("))

    def test_primer_site_suggestion_needs_a_click_to_apply(self):
        page = (ROOT / "studio/static/index.html").read_text(encoding="utf-8")
        app = (ROOT / "studio/static/app.js").read_text(encoding="utf-8")
        self.assertIn('id="accept-primer-suggestion"', page)
        self.assertIn("result.suggestion", app)
        # The suggestion leaves the choice on auto; only the Confirm button sets already_trimmed.
        block = app[app.index("result.suggestion"):app.index("accept.onclick")]
        self.assertNotIn("'already_trimmed'", block)
        self.assertIn("$('[name=\"primer_status\"]').value = 'already_trimmed'", app[app.index("accept.onclick"):])

    def test_studio_browser_reconnects_after_temporary_server_loss(self):
        app = (ROOT / "studio/static/app.js").read_text(encoding="utf-8")
        self.assertIn("Studio disconnected", app)
        self.assertIn("state.runConnectionLost = false", app)
        self.assertIn("last confirmed snapshot", app)

    def test_stale_run_pid_validation_rejects_linux_pid_reuse(self):
        server = (ROOT / "studio/server.py").read_text(encoding="utf-8")
        self.assertIn('"nextflow" in command and "main.nf" in command', server)

    def test_studio_linux_launcher_is_detached_and_health_checked(self):
        launcher = (ROOT / "studio/start-linux.sh").read_text(encoding="utf-8")
        self.assertIn("nohup setsid python3 studio/server.py", launcher)
        self.assertIn("studio.pid", launcher)
        self.assertIn("/api/health", launcher)
        self.assertIn("--foreground", launcher)

    def test_protected_launcher_detaches_without_powershell_pid_expansion(self):
        launcher = (ROOT / "windows/run-nextflow-protected.ps1").read_text(encoding="utf-8")
        starter = (ROOT / "windows/start-nextflow-attached.sh").read_text(encoding="utf-8")
        runner = (ROOT / "windows/nextflow-detached-runner.sh").read_text(encoding="utf-8")
        self.assertIn("start-nextflow-attached.sh", launcher)
        self.assertIn("Start-Process", launcher)
        self.assertIn("-WindowStyle Hidden", launcher)
        self.assertNotIn("pid=`$!", launcher)
        self.assertIn("exec bash", starter)
        self.assertIn("trap write_status EXIT", runner)
        self.assertIn("trap 'exit 143' TERM", runner)
        self.assertIn("gut_microbiome_report.html", runner)
        self.assertIn("nextflow_status=97", runner)

    def test_only_two_analysis_modes_are_public(self):
        server = (ROOT / "studio/server.py").read_text(encoding="utf-8")
        modes = (ROOT / "bin/gmp_modes.py").read_text(encoding="utf-8")
        self.assertIn('PUBLIC_MODES = {"generic_16s", COMBINED_PANEL_MODE}', server)
        self.assertIn("PUBLIC_MODES = {GENERIC_16S_MODE, COMBINED_PANEL_MODE}", modes)

    def test_bam_is_normalized_before_sequence_analysis(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        normalizer = (ROOT / "workflows/normalize_reads.nf").read_text(encoding="utf-8")
        self.assertIn("NORMALIZE_READS(libraries)", main)
        self.assertIn("analysis_libraries = NORMALIZE_READS.out.libraries", main)
        self.assertIn("BAM_TO_FASTQ(bam_files)", normalizer)
        # One converted FASTQ must still travel as a list, or the 16S step splits its path into folder names.
        self.assertIn("reads instanceof List ? reads : [reads]", normalizer)
        self.assertIn("input_type.fastq.mix(converted)", normalizer)

    def test_study_group_summary_runs_with_metadata_and_feeds_report(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        module = (ROOT / "modules/statistics/group_summary.nf").read_text(encoding="utf-8")
        report = (ROOT / "bin/gmp_report.py").read_text(encoding="utf-8")
        self.assertIn("include { STUDY_GROUP_SUMMARY } from './modules/statistics/group_summary'", main)
        self.assertIn("STUDY_GROUP_SUMMARY(metadata_file, group_summary_inputs.collect(), gmrepo_files)", main)
        self.assertIn(".mix(group_report_inputs)", main)
        self.assertIn(".mix(ION_16S_PICRUST2.out.results)", main)
        self.assertIn("--group-column '${params.statistics_group_column}'", module)
        self.assertIn('"group_summary*.json"', report)
        # Group results live inside each analysis tab, not in a separate view.
        self.assertIn('_group_block(study_groups, "sixteen_s"', report)
        self.assertIn('_group_block(study_groups, "target_species"', report)
        self.assertIn('_group_block(study_groups, "functions"', report)
        self.assertNotIn('("groups", "Study groups")', report)
        self.assertIn("path 'group_summary/*.html', emit: html", module)

    def test_generic_16s_primer_state_controls_cutadapt(self):
        workflow = (ROOT / "workflows/generic_16s_short.nf").read_text(encoding="utf-8")
        self.assertIn("it[0].primer_status == 'present'", workflow)
        self.assertIn("CUTADAPT_16S(primer_state.trim)", workflow)

    def test_statistics_use_library_level_metadata(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        self.assertIn("EXPAND_LIBRARY_METADATA(metadata_file, validation.samplesheet)", main)
        self.assertIn("analysis_metadata = EXPAND_LIBRARY_METADATA.out.expanded", main)

    def test_phylogenetic_diversity_requires_reviewed_depth(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        self.assertRegex(main, r"GENERIC_16S_PHYLOGENY\(\s*GENERIC_16S_SHORT\.out\.rep_seqs,")
        self.assertIn("params.qiime_sampling_depth > 0", main)
        # Faith PD/UniFrac reach the report through the view step, in both 16S branches.
        for branch in ("GENERIC_16S", "ION_16S"):
            self.assertIn(f"{branch}_PHYLO_DIVERSITY_VIEW(", main)
            self.assertIn(f".mix({branch}_PHYLO_DIVERSITY_VIEW.out.summary)", main)
        module = (ROOT / "modules/generic_16s/phylogeny.nf").read_text(encoding="utf-8")
        self.assertIn("core_diversity/exported/*.tsv", module)
        self.assertIn("gmp_phylo_diversity.py", module)
        self.assertIn('name="qiime_sampling_depth"', (ROOT / "studio/static/index.html").read_text(encoding="utf-8"))

    def test_target_species_pool_has_no_diversity_view(self):
        # A fixed panel of selected organisms is not a community: no alpha/beta diversity for it.
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        self.assertNotIn("ION_TARGET_DIVERSITY_VIEW", main)
        self.assertNotIn("ion_target_species/diversity_view", (ROOT / "bin/gmp_report.py").read_text(encoding="utf-8"))

    def test_functional_branches_and_html_tree_are_connected(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        report = (ROOT / "bin/gmp_report.py").read_text(encoding="utf-8")
        self.assertIn("GENERIC_16S_PICRUST2", main)
        self.assertIn("ION_16S_PICRUST2", main)
        self.assertIn("ION_TARGET_FUNCTION_SUMMARY", main)
        self.assertIn("gmp_target_function.py", (ROOT / "modules/ion/target_function.nf").read_text(encoding="utf-8"))
        self.assertIn("GENERIC_16S_PHYLOGENY_VIEW", main)
        self.assertIn("phylogeny_tree.html", report)

    def test_final_report_is_connected(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        report = (ROOT / "modules/reporting/final_report.nf").read_text(encoding="utf-8")
        self.assertIn("FINAL_PROVENANCE_REPORT(report_inputs)", main)
        self.assertIn("gut_microbiome_report.html", report)
        self.assertIn("RUN_PROVENANCE(parameters_json, database_manifest_file)", main)

    def test_conda_environment_files_are_present(self):
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        referenced = set(re.findall(r"envs/([A-Za-z0-9_.-]+\.yml)", config))
        self.assertTrue(referenced)
        for name in referenced:
            path = ROOT / "envs" / name
            self.assertTrue(path.is_file(), name)
            text = path.read_text(encoding="utf-8")
            self.assertIn("channels:", text)
            self.assertIn("dependencies:", text)

    def test_qiime_manifest_json_does_not_serialize_nextflow_arraybag(self):
        for relative in ("modules/ion/qiime2_16s.nf", "modules/generic_16s/qiime2_denoise.nf"):
            text = (ROOT / relative).read_text(encoding="utf-8")
            self.assertNotIn("toJson(records)", text)
            self.assertIn("toJson(cleanRecords)", text)

    def test_tuple_batches_disable_collect_flattening(self):
        ion = (ROOT / "workflows/ion_ampliseq.nf").read_text(encoding="utf-8")
        generic = (ROOT / "workflows/generic_16s_short.nf").read_text(encoding="utf-8")
        self.assertGreaterEqual(ion.count("collect(flat: false)"), 2)
        self.assertGreaterEqual(generic.count("collect(flat: false)"), 2)

    def test_memory_tiers_are_configurable_for_workstations_and_hpc(self):
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        for name in ("memory_low", "memory_medium", "memory_high"):
            self.assertIn(f"params.{name}", config)
        self.assertIn("params.memory_medium = '12 GB'", config)
        self.assertIn("params.memory_high = '14 GB'", config)

    def test_task_requests_are_capped_to_the_machine_not_refused(self):
        # Without a cap Nextflow refuses e.g. a 20 GB request on a 19.5 GB WSL VM.
        config = (ROOT / "nextflow.config").read_text(encoding="utf-8")
        self.assertIn("resourceLimits", config)
        self.assertIn("System.getenv('GMP_MAX_MEMORY')", config)
        self.assertIn("System.getenv('GMP_MAX_CPUS')", config)
        self.assertIn("params.max_memory = null", config)
        activate = (ROOT / "activate-linux.sh").read_text(encoding="utf-8")
        self.assertIn('export GMP_MAX_MEMORY="${mem_limit_gb} GB"', activate)
        self.assertIn('export GMP_MAX_CPUS="$(nproc)"', activate)
        schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        self.assertIn("max_memory", schema["properties"])
        self.assertIn("max_cpus", schema["properties"])

    def test_multiqc_output_matches_named_report_directory(self):
        module = (ROOT / "modules/shared/multiqc.nf").read_text(encoding="utf-8")
        self.assertIn("--filename multiqc_report.html", module)
        self.assertIn("path 'multiqc_report_data'", module)

    def test_qiime_2026_pyro_emits_base_transition_statistics(self):
        module = (ROOT / "modules/ion/qiime2_16s.nf").read_text(encoding="utf-8")
        self.assertIn("--o-base-transition-stats ion_16s/base_transition_stats.qza", module)
        self.assertIn("path 'ion_16s/base_transition_stats.qza'", module)

    def test_qiime_2026_generic_dada2_emits_transition_stats_and_uses_threads(self):
        module = (ROOT / "modules/generic_16s/qiime2_denoise.nf").read_text(encoding="utf-8")
        self.assertEqual(module.count("--o-base-transition-stats qiime2/base_transition_stats.qza"), 2)
        self.assertEqual(module.count("--p-n-threads ${task.cpus}"), 2)

    def test_generic_deblur_path_joins_pairs_and_uses_static_error_model(self):
        module = (ROOT / "modules/generic_16s/qiime2_denoise.nf").read_text(encoding="utf-8")
        schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        self.assertIn("qiime vsearch merge-pairs", module)
        self.assertIn("--o-unmerged-sequences qiime2/unjoined.qza", module)
        self.assertIn("qiime quality-filter q-score", module)
        self.assertEqual(module.count("qiime deblur denoise-16S"), 2)
        self.assertIn("--deblur-safe-ids", module)
        self.assertEqual(module.count("qiime feature-table rename-ids"), 2)
        self.assertEqual(module.count("--o-table qiime2/asv_table_deblur.qza"), 2)
        self.assertIn("--m-metadata-column library-id", module)
        self.assertIn("amplicon_denoiser", schema["properties"])
        self.assertIn("deblur_trim_length", schema["properties"])

    def test_generic_unoise3_path_is_wired_to_vsearch(self):
        module = (ROOT / "modules/generic_16s/qiime2_denoise.nf").read_text(encoding="utf-8")
        helper = (ROOT / "bin/gmp_unoise.py").read_text(encoding="utf-8")
        schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        self.assertIn("'${denoiser}' == 'unoise3'", module)
        self.assertIn("bin/gmp_unoise.py", module)
        self.assertIn("--input-format BIOMV210Format", module)
        for flag in ("--cluster_unoise", "--uchime3_denovo", "--usearch_global", "--fastq_maxee"):
            self.assertIn(flag, helper)
        self.assertIn("unoise3", schema["properties"]["amplicon_denoiser"]["enum"])
        for key in ("unoise_maxee", "unoise_minsize", "unoise_alpha"):
            self.assertIn(key, schema["properties"])
        self.assertIn("['dada2', 'deblur', 'unoise3']", main)

    def test_final_report_waits_for_multiqc_data(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        self.assertIn(".mix(SHARED_QC.out.data)", main)

    def test_mock_community_quality_gate_is_connected(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        module = (ROOT / "modules/statistics/mock_quality.nf").read_text(encoding="utf-8")
        schema = json.loads((ROOT / "nextflow_schema.json").read_text(encoding="utf-8"))
        self.assertIn("GENERIC_16S_MOCK_QUALITY", main)
        self.assertIn("ION_16S_MOCK_QUALITY", main)
        self.assertIn(".mix(mock_quality_report_inputs)", main)
        self.assertIn("gmp_mock_quality.py", module)
        self.assertIn("mock_expected_composition", schema["properties"])

    def test_ancombc2_is_real_optional_16s_process(self):
        main = (ROOT / "main.nf").read_text(encoding="utf-8")
        module = (ROOT / "modules/statistics/ancombc2.nf").read_text(encoding="utf-8")
        script = (ROOT / "bin/gmp_ancombc2.R").read_text(encoding="utf-8")
        environment = (ROOT / "envs/ancombc2.yml").read_text(encoding="utf-8")
        self.assertIn("GENERIC_16S_ANCOMBC2", main)
        self.assertIn("ION_16S_ANCOMBC2", main)
        self.assertIn("COHORT_STATISTICS.out.analysis_table", main)
        self.assertIn("Rscript ${projectDir}/bin/gmp_ancombc2.R", module)
        self.assertIn("ANCOMBC::ancombc2", script)
        self.assertIn("pseudo_sens = TRUE", script)
        self.assertIn("neg_lb = FALSE", script)
        self.assertIn('p_adj_method = "BH"', script)
        self.assertIn('args[["contrasts"]]', script)
        self.assertIn("bioconductor-ancombc=2.12.0", environment)
        self.assertIn("bioconductor-treesummarizedexperiment=2.18.0", environment)
        self.assertIn("bioconductor-mia=1.18.0", environment)
        self.assertIn("bioconductor-phyloseq=1.54.0", environment)
        self.assertIn("bioconductor-microbiome=1.32.0", environment)
        self.assertIn("r-rbiom=2.2.1", environment)

    def test_ancombc2_environment_smoke_is_pinned(self):
        smoke = (ROOT / "tests/ancombc2_environment_smoke.nf").read_text(encoding="utf-8")
        self.assertIn("envs/ancombc2.yml", smoke)
        self.assertIn("ANCOMBC=2.12.0", smoke)
        self.assertIn("MIA=1.18.0", smoke)
        self.assertIn("PHYLOSEQ=1.54.0", smoke)
        self.assertIn("MICROBIOME=1.32.0", smoke)
        self.assertIn("RBIOM=2.2.1", smoke)
        self.assertIn("RBIOM_UNIFRAC_EXPORT=PASS", smoke)
        self.assertIn("ANCOMBC_DATA_SANITY_CHECK=PASS", smoke)
        self.assertIn("ancombc2_environment_check.R", smoke)
        self.assertIn("--report-self-test", smoke)
        self.assertIn("ancombc2_report_smoke/ancombc2_report.html", smoke)
        script = (ROOT / "bin/gmp_ancombc2.R").read_text(encoding="utf-8")
        self.assertIn("width:100%%", script)
        self.assertIn("ANCOM-BC2 report renderer self-test", script)


if __name__ == "__main__":
    unittest.main()
