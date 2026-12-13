# AntraDrishti

**Insight into the intestinal microbiome**

*Integrated community and targeted-species analysis for gut microbiome research.*

AntraDrishti is a reproducible gut microbiome analysis pipeline and local Studio
for Generic 16S studies and combined 16S community plus targeted-species panels.

Source repository: <https://github.com/metagenomicsgod/AntraDrishti>

AntraDrishti is open-source research software distributed under the
[BSD 3-Clause License](LICENSE). It is not a medical device and its outputs must
not be used for diagnosis, individual risk prediction or treatment selection.
See the [public-release policy](docs/PUBLIC_RELEASE.md),
[contribution guide](CONTRIBUTING.md) and [citation metadata](CITATION.cff).

## AntraDrishti Studio graphical interface

The local web interface creates samplesheets, metadata and parameter files,
validates a study, launches Nextflow and monitors its execution trace.

From Ubuntu/WSL:

```bash
cd AntraDrishti
chmod +x studio/start-linux.sh
./studio/start-linux.sh --restart
```

Then open `http://localhost:8080`. Alternatively, from Windows PowerShell run
`./windows/start-studio.ps1`; it waits for the health check and opens the browser
when Studio is ready. Studio runs persistently inside Ubuntu, so the launching
terminal may be closed. Check it with `./studio/start-linux.sh --status`, restart
it after code updates with `./studio/start-linux.sh --restart`, and stop it with
`./studio/start-linux.sh --stop`.

For the most reliable one-click Windows launch, double-click
`START_ANTRADRISHTI_STUDIO.cmd` in the project folder. It applies a process-only
PowerShell policy bypass and starts the Studio web server directly on Windows,
avoiding WSL localhost-forwarding problems. Nextflow analyses launched from the
interface are still dispatched to Ubuntu/WSL. The launcher opens Studio after
the health check succeeds and keeps the window open when startup fails so the
complete diagnostic remains visible.

On its first successful start it also puts two icons on the desktop:

- **AntraDrishti Studio** starts the server if it is not running and opens Studio
  in its own app window (Edge or Chrome app mode, AntraDrishti logo on the
  taskbar). No terminal window appears and nothing runs in the background before
  you click it. If Studio cannot start, a message box shows the error and the log.
- **Stop AntraDrishti Studio** shuts the server down. Closing the Studio window
  leaves the server running (about 40 MB) until you stop it or restart Windows.

To create the icons yourself, or for every user of the computer from an
administrator PowerShell (each user still needs Ubuntu/WSL to run analyses):

```powershell
powershell -ExecutionPolicy Bypass -File windows\create-desktop-shortcut.ps1
powershell -ExecutionPolicy Bypass -File windows\create-desktop-shortcut.ps1 -AllUsers
```

If Studio is healthy inside WSL but Windows cannot open `localhost`, restart it
on the WSL network interface:

```bash
ANTRADRISHTI_STUDIO_HOST=0.0.0.0 ./studio/start-linux.sh --restart
```

The launcher prints the exact `http://<WSL-IP>:8080` address to open. This mode
is intended only as a local Windows-to-WSL fallback; keep Windows Firewall
enabled and do not expose the port through a router.

Version 0.7.1 supports two public analysis modes:

- `generic_16s`
- `combined_16s_target_panel` — Combined 16S Community and Target Panel

Every successful Studio run produces two report forms: `gut_microbiome_report.html`
for use with the complete results directory, and
`gut_microbiome_report_portable.html`, a single self-contained file with the
interactive taxonomy, phylogeny, diversity and functional dashboards plus the
linked report tables embedded. The portable report opens in a modern browser
without AntraDrishti Studio, Nextflow, QIIME 2 or Linux. PubMed links still require an
internet connection.

In the portable report, companion HTML applications such as the complete
MultiQC report are downloaded as real `.html` files when selected. Open the
downloaded file in the browser; this avoids the incomplete-loading behavior
that some browsers apply to temporary `blob:` HTML pages.

After a command-line run, the same portable file can be generated without
rerunning analysis:

```bash
python3 bin/gmp_report.py --results RESULTS_DIR \
  --output RESULTS_DIR/gut_microbiome_report.json \
  --html RESULTS_DIR/gut_microbiome_report.html \
  --portable-html RESULTS_DIR/gut_microbiome_report_portable.html
```

Executable analysis currently supports short reads, including single/paired
compressed FASTQ and single/paired-read BAM. Long and hybrid branches remain in
the design catalog but fail fast until their executable workflows are added.

AntraDrishti separates file paths, biological sample IDs, library IDs, and temporary
tool identifiers. User files therefore do not need to be renamed for Deblur:
the pipeline creates collision-safe aliases, runs Deblur, and restores the
original library IDs before downstream analysis. Studio can infer mates from
standard R1/R2 or `_1`/`_2` filenames; when filenames do not encode pairing,
declare the R1 and R2 paths explicitly in the supplied samplesheet.

For validated runs, Studio also accepts an optional mock-community expected
composition. AntraDrishti then quantifies rank-wise taxon recovery, false positives,
abundance error and Bray-Curtis agreement and places a positive-control gate in
the final report. See [quality controls](docs/quality_controls.md).

## Linux installation

Nextflow execution is supported on Linux, WSL2, and Linux HPC systems. After
installing Java 21, run:

On Windows, complete [the WSL2 setup guide](docs/wsl_setup.md) first. Merely
installing the WSL application is insufficient: Virtual Machine Platform,
firmware virtualization and a Linux distribution must all be available.

```bash
chmod +x bootstrap-linux.sh
./bootstrap-linux.sh --with-micromamba
source ./activate-linux.sh
```

The bootstrap command also downloads the pinned SILVA 138.2 classifier and the
accession-documented public competitive Target Species reference, verifies their
SHA-256 checksums and records source/license notices. A later Studio launch
repeats this check and installs missing public references automatically. No
classifier or reference path entry is required in Studio.

Execution profiles currently include `local`, `docker`, `apptainer`, and `slurm`.
The `local`, `docker`, `apptainer`, and `slurm` profiles expect tools to be
provisioned externally. The bootstrap command above installs Micromamba for
automatic per-process environments on Linux. Use `-profile conda`; environment
specifications are under `envs/`.
The activation script also points Micromamba and Python-based download clients
to Ubuntu's system CA bundle, avoiding invalid certificate paths embedded in
some Micromamba builds. It stores Nextflow Conda environments under Ubuntu's
native `~/.cache/gut-microbiome-pipeline/conda` directory; large environments
must not be linked under `/mnt/c` because Windows-mounted filesystem metadata
operations are substantially slower.

The default resource tiers fit a 16 GB WSL workstation (`4 GB` low, `12 GB`
medium, `14 GB` high). Override `memory_low`, `memory_medium`, and
`memory_high` in `params.yml` or on the command line for larger Linux/HPC
systems.

No task is ever refused for asking more than the machine has: `source
./activate-linux.sh` measures this machine (memory minus 1 GB, and its CPU count)
and Nextflow caps any larger request to that (`process.resourceLimits`). Set
`--max_memory` / `--max_cpus` to choose the ceiling yourself, for example on an
HPC login node whose size differs from the compute nodes.

Run a deployment check before production analysis:

```bash
python bin/gmp_doctor.py --analysis-mode generic_16s \
  --path references/silva_classifier.qza \
  --output deployment_check.json
```

Validate all references required by a configured branch before starting it:

```bash
python bin/gmp_database_manifest.py \
  --manifest config/databases.yml \
  --analysis-mode generic_16s \
  --base-dir . \
  --output-dir database_readiness
```

For Ion runs that import an existing Ion Reporter Target Species table, the
mode requires the 16S classifiers only. Add `--ion-target-raw` when mapping the
raw Target Species pool against the licensed kit-compatible reference.

After installing a real classifier, build the pinned QIIME 2 environment and
verify the classifier plus every required amplicon action without consuming
sample data:

```bash
nextflow run tests/qiime2_environment_smoke.nf \
  -profile conda \
  --classifier references/silva_classifier.qza \
  --outdir tests/smoke/qiime2-environment
```

Generic 16S execution requires a region-compatible QIIME 2 SILVA classifier.
Optional GTDB, Greengenes2 and NCBI RefSeq 16S classifiers add independent
assignments. Pinned, checksum-verified QIIME 2 classifiers for SILVA (including
a human-stool weighted variant), GTDB r220 and Greengenes2 2024.09 can be
installed from Studio (**References and analysis options → 16S taxonomy
databases → Install**) or from the command line:

```bash
python3 bin/setup_references.py --list-classifiers
python3 bin/setup_references.py --classifier gtdb_r220 --classifier greengenes2_2024_09
```

`--taxonomy_primary` chooses which database's lineage drives the taxonomy
tables, diversity labels and report (`silva`, `gtdb_ssu`, `greengenes2`,
`ncbi_refseq_16s`), or `consensus` (default) for the deepest lineage that no
database contradicts. A rank is kept when two or more databases agree on it, or
when one database names it (down to genus) and the others stopped higher up
because their confidence was too low; species always needs two databases.
These ranks are marked `uncontested` in the `status` column.
`consensus_taxonomy.tsv` always lists every database's
assignment side by side, and disagreements are written to
`taxonomy_conflicts.tsv`. Databases use different names for the same
organisms (GTDB `Bacillota_A`, SILVA `Bacillota`, Greengenes2 splits
`Prevotella`/`Segatella` differently), so a consensus is often cut back to a
higher rank; choose one main database unless you need the cross-database
agreement.

```bash
nextflow run main.nf \
  --input project_input/samplesheet.csv \
  --metadata project_input/metadata.csv \
  --silva_classifier references/silva_classifier.qza \
  --gtdb_ssu_classifier references/classifiers/gtdb_r220.qza \
  --greengenes2_classifier references/classifiers/greengenes2_2024_09_full_length.qza \
  --taxonomy_primary silva \
  --database_manifest config/databases.yml \
  --outdir results \
  -profile conda
```

### Phylogenetic tree

ASVs are placed onto a curated full-length 16S reference tree with SEPP
(`--sepp_reference references/sepp/sepp-refs-silva-128.qza`; see
`references/README.md`). This is required for Ion 16S panel data, whose ASVs come
from several variable regions and cannot be aligned to each other. Without a
reference the tree is built de novo (MAFFT + FastTree), and the report marks it
not suitable for publication when the data are multi-region.

- Mitochondria, chloroplasts, eukaryotes and phylum-unassigned ASVs are left out
  of the tree, Faith PD and UniFrac (`--phylogeny_exclude_offtarget false` keeps
  them); the taxonomy tables keep them and the report lists the counts.
- `16s/phylogeny/phylogeny/phylogeny_qc.json`: method, reference checksum, placed
  and unplaced ASVs and reads, long terminal branches, and whether the tree is
  suitable for publication.
- `16s/phylogeny_view/phylogeny_figure.html`: genus-level tree with true branch
  lengths and a scale bar, clades coloured by phylum, rings for mean abundance,
  prevalence and group means; SVG/PNG download. `itol/` holds the same tree and
  annotation files for iTOL.
- The former dendrograms are built from taxonomic names, so the report now calls
  them "Taxonomy hierarchy", not a phylogeny.

### Comparison with published disease markers (GMrepo, optional)

[GMrepo](https://gmrepo.humangut.info/) lists, for pairs of conditions, the
genera that differed between them in curated human gut studies (LEfSe, per
project). AntraDrishti can check each of those genera in your 16S data: is it
detected, which of your groups has more of it, is the difference significant
here (two-sided permutation test, Benjamini-Hochberg across all genera
tested), and does the direction agree with GMrepo. Genera that differ in your
study but are not GMrepo markers are listed separately. This is context for a
discussion, not validation: GMrepo's studies used other cohorts, regions and
methods.

GMrepo has 184 comparisons with marker genera: Health against about 160
conditions, and some conditions against each other (for example ulcerative
colitis vs Crohn disease). Any of them can be used.

```bash
python3 bin/gmp_gmrepo.py suggest Control IBD UC   # comparisons that fit your group names
python3 bin/gmp_gmrepo.py list --search colitis    # or search all of them
python3 bin/gmp_gmrepo.py fetch <MeSH-1> <MeSH-2>  # IDs from 'suggest' or 'list'
nextflow run main.nf ... \
  --gmrepo_markers references/gmrepo/<MeSH-1>_vs_<MeSH-2>.tsv \
  --gmrepo_group1 <your reference group> \
  --gmrepo_group2 <group>[,<group>...]             # each compared with the reference
```

You confirm which study group matches each GMrepo phenotype. Studio lists the
comparisons that fit your group names first and pre-ticks a group only when its
name clearly is that condition: the full MeSH name, its natural word order
("ulcerative colitis"), or a common abbreviation from
`config/gmrepo_phenotype_aliases.json` (Control/HC for Health, IBD, T2D, …).
Add your own abbreviations there. Each compared group is tested separately
against the reference group, and the report opens with an overview of every
GMrepo marker genus across those comparisons.

**Finished runs.** Open the run in Studio's Runs page and use *Study
comparisons*: choose the metadata column that defines the groups (or upload a
new metadata sheet), optionally a GMrepo comparison and the matching groups,
and click *Update comparisons and report*. The group pages, workbook and report
are rebuilt from the run's results in about a minute, without re-running
Nextflow; the previous version is kept in `results/report_backup_<time>/`. The snapshot keeps the fetch date, SHA-256 and citation, which go
into the report. GMrepo publishes no licence statement, so snapshots stay in
the git-ignored `references/gmrepo/` and are not redistributed. Cite Dai D. et
al., *Nucleic Acids Res* 2022;50(D1):D777–D784. Results appear in the 16S
study-group page, `statistics/group_summary/gmrepo_marker_comparison.tsv` and
the group workbook. In Studio, open "Compare with published disease markers".

For generic 16S rows with `primer_status=present`, set `primer_forward` and,
for paired reads, `primer_reverse` in `params.yml`. Cutadapt removes these
primers before DADA2. Rows marked `already_trimmed` or `absent` bypass trimming;
an unknown 16S primer status is rejected during validation.

MAFFT/FastTree phylogeny is generated for every 16S run. After reviewing the
DADA2 depth distribution, set `qiime_sampling_depth` above zero to additionally
run QIIME 2 core phylogenetic diversity (Faith PD and weighted/unweighted
UniFrac). A zero value deliberately skips rarefaction rather than selecting an
unreviewed depth automatically.

The unified HTML report embeds a searchable rectangular view of the rooted tree.
PICRUSt2 2.6.3 functional prediction is enabled by default (`run_picrust2: true`)
and reports KO, EC, MetaCyc pathway abundance, pathway coverage, and weighted
NSTI tables. Set `run_picrust2: false` to skip it. PICRUSt2 outputs are predicted
functional potential from 16S marker genes, not direct gene measurements.
To avoid spending phylogenetic-placement time on likely artefactual or
sample-private ASVs, the PICRUSt2-only copy of the ASV table retains features
with at least 10 total reads and presence in at least two samples by default
(`picrust2_min_feature_count: 10`, `picrust2_min_prevalence: 2`). The unfiltered
taxonomy, diversity and differential-abundance inputs are not changed. The
report output includes `feature_filter_summary.json` with the thresholds and
before/after feature counts. For workstation stability, at most the 2,000 most
abundant eligible ASVs are placed by default (`picrust2_max_features: 2000`).
Set this to `0` to disable the cap. The audit records the retained read fraction,
and PICRUSt2 runs on native Linux scratch storage instead of the slower `/mnt/c`
filesystem. Exit codes 137 and 143 are retried twice.

For the Combined 16S Community and Target Panel, functional evidence is always separated by assay pool:

- The 16S Gene Pool (S-pool) can enter PICRUSt2 and produces predicted KO, EC,
  MetaCyc pathway abundance/coverage, and weighted NSTI results.
- The Target Species Pool (T-pool) never enters PICRUSt2. Optionally set
  `run_target_function: true` and provide `ion_target_function_database` to
  combine target-species abundance with a frozen species-to-function reference.
  Accepted feature types include KO, EC, MetaCyc, AGORA2-style reactions,
  metabolite production/consumption potential, and curated traits.

The T-pool output is explicitly named **detection-weighted reference functional
potential**. It is not gene abundance, pathway activity, metabolic flux, or
metabolite concentration. Measured metabolite abundance requires metabolomics.
The database schema and an illustrative, non-biological row are documented in
`references/ion_target_function/README.md`.

```bash
nextflow run main.nf \
  -profile conda -resume \
  -params-file project_input/params.json \
  --run_picrust2 true \
  --run_target_function true \
  --ion_target_function_database references/ion_target_function/target_function_reference.tsv
```

Combined-panel execution uses the two FASTQ/BAM pools in the samplesheet. If the
Ion Reporter/Torrent Suite Target Species table has already been exported, add:

```bash
nextflow run main.nf \
  --input project_input/samplesheet.csv \
  --analysis_mode combined_16s_target_panel \
  --ion_target_results ion_results/target_species.csv \
  --outdir results \
  -profile conda
```

BAM libraries are retained for SAMtools QC and converted reproducibly to FASTQ
with `samtools fastq` before DADA2, fastp, taxonomic or functional analysis.

For raw Target Species reads, AntraDrishti installs its public competitive
whole-genome reference automatically. It was assembled from 101 public GenBank
`GCA` assemblies and includes 3,338 sequence records plus complete accession
provenance. It represents 66 of 72 verified public current panel labels; missing
targets remain explicit zero rows, and off-panel genomes act only as competitive
decoys. This is a research mapping reference, not a complete vendor-validated
amplicon reference.

Install a compatible custom/licensed reference and its metadata at
AntraDrishti's standard local paths in one command:

```bash
python3 bin/setup_references.py \
  --target-reference /path/to/licensed_target_reference.fasta \
  --target-metadata /path/to/target_reference_metadata.tsv
```

Large local files remain excluded from Git; the public bundle is distributed as
a versioned GitHub Release asset. A compatible vendor Target Species result table
can be selected in Studio instead.

When neither vendor result tables nor the exact target reference are available,
AntraDrishti can run an explicitly labelled 16S panel research screen:

```bash
nextflow run main.nf \
  --input project_input/samplesheet.csv \
  --analysis_mode combined_16s_target_panel \
  --ion_target_strategy 16s_panel_screen \
  --silva_classifier references/silva_classifier.qza \
  --outdir results \
  -profile conda
```

This fallback screens the verified public panel catalogue against species-level
assignments from the S-pool 16S consensus and reports absolute feature-table read
counts. Raw T-pool reads receive QC only. It is not equivalent to Ion Reporter
Target Species detection, does not use vendor amplicon normalization, and is
prominently labelled as such in the report. The vendor advertises 73 targets,
while its current webpage exposes 72 organism labels. The official 2023 MHRA
flyer Table 1 additionally lists `Cloacibacillus porcorum`; AntraDrishti therefore
retains 73 manufacturer-documented rows and reports missing reference support
explicitly. Every Ion report also includes a searchable, non-diagnostic table
of ecological roles and reported research associations for all 73 species,
with evidence scope, interpretation guardrails and read-supported/not-detected
status kept separate.

Set `database_manifest` to the completed project copy of
`config/databases.yml`. Every completed run publishes `run_provenance.json`,
containing the resolved parameters, database-manifest checksum and SHA-256
fingerprints for pipeline scripts, workflows, modules, schemas and environment
specifications.
When supplied, the manifest is validated before analysis: required entries must
have non-placeholder release, source and SHA-256 fields; paths must exist; and
checksums for file-backed references must match. Directory-backed databases
retain their declared release/checksum and should be distributed with the
provider's checksum or a separately checksummed file manifest.

## Create ready-to-fill templates

```bash
python bin/gmp_input.py create-templates \
  --mode combined_16s_target_panel \
  --output-dir project_input
```

Replace all `EXAMPLE` rows in `samplesheet.csv` and `metadata.csv`.
Fill database/reference paths in `params.yml`, then load it with
`nextflow run main.nf -params-file project_input/params.yml -profile apptainer`.

For execution, always provide `--analysis_mode` (`generic_16s` or
`combined_16s_target_panel`). The validation-only command may
omit it.

## Validate without Nextflow

```bash
python bin/gmp_input.py validate \
  --samplesheet project_input/samplesheet.csv \
  --metadata project_input/metadata.csv \
  --base-dir . \
  --output-dir validation
```

Relative sequence paths are resolved from `--base-dir` (or from the samplesheet
directory when the option is omitted) and are written as absolute paths in the
canonical validated manifest.

## Run through Nextflow

```bash
nextflow run main.nf \
  --input project_input/samplesheet.csv \
  --metadata project_input/metadata.csv \
  --validate_only true \
  --outdir results
```

## Workspace-local runtime

This workspace includes a portable Eclipse Temurin Java 21 runtime and Nextflow 26.04.6.
Check the installation from PowerShell:

```powershell
powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\run-nextflow.ps1 -version
```

Nextflow officially targets POSIX environments. On Windows, run production workflows
inside WSL2 or Linux/HPC. The PowerShell launcher is suitable for checking the installed
version; process execution is not considered supported until WSL2 is enabled.

## Current implementation status

Implemented and locally tested: templates, samplesheet/metadata validation, file
existence, gzip/FASTQ structure checks, checksums, Ion dual-pool/barcode
validation, canonical CSV/JSON manifests, deterministic assay routing, dependency
gates, and complete process-plan generation.

Implemented as Nextflow processes: FastQC/SAMtools/MultiQC; QIIME 2 DADA2 for
standard and Ion 16S reads; SILVA plus optional GTDB SSU, Greengenes2 and NCBI
RefSeq 16S taxonomy with conflict-aware consensus; Target Species import;
PICRUSt2 2.6.3 predicted 16S functional profiles; target-organism
reference-functional potential; and embedded HTML phylogeny viewing. ASV and
Target Species tables feed separate exploratory
diversity/PERMANOVA/dispersion/FDR-controlled statistics outputs.
Generic and Ion 16S branches can additionally evaluate positive-control mock
communities against user-defined detection and compositional-accuracy gates.
Eligible generic and Ion 16S cohorts can optionally run the pinned ANCOMBC
2.12.0 implementation with sensitivity analysis; ineligible designs are
reported as `NOT_RUN` rather than being assigned differential-abundance claims.
With metadata, the 16S community, Target Species and Functional profile report
tabs each end with descriptive study-group results (samples ordered group by
group, low-depth libraries excluded); see [statistics](docs/statistics.md#study-group-results).

Database paths required by selected branches are checked before sequence tasks
are launched.

Deterministic routing produces separate JSON manifests for generic 16S and the
combined-panel 16S and Target Species pools. Each
library receives an explicit QC plan in `routing/routing_plan.tsv`.

Validation also emits `validated_samplesheet.csv`; downstream Nextflow modules will
use this canonical table to stage sequence files as tracked process inputs.

The full scientific process is defined in `config/process_catalog.json` and
documented in `docs/complete_process.md`. Tool execution must still be verified
on Linux before this pipeline is used for real biological analysis.

Copy `config/databases.yml`, replace every `REPLACE_ME`, and record the resulting
manifest with each run. Statistics and assay-specific inference rules are defined
in `docs/statistics.md`.

## Linux smoke test

```bash
nextflow run main.nf \
  -profile test \
  --input tests/smoke/samplesheet.csv \
  --metadata tests/smoke/metadata.csv \
  --outdir smoke_results
```

This validation-only fixture checks Nextflow parsing, input validation, canonical
manifest creation and output publishing without downloading biological databases.
Completed analysis runs also publish `gut_microbiome_report.html` and
`gut_microbiome_report.json` at the top of the results directory.

## Supervised recovery

Studio launches and resumes always load `config/wsl-stable.config`: PICRUSt2 is
limited to 4 CPUs and 12 GB, the local executor queue is serialized, Linux
scratch is used, and exit codes 137/143 are retried twice. The workflow is
started without an interactive stdin or terminal hangup dependency. If Studio,
its terminal, or WSL is nevertheless stopped externally, the next Studio API
refresh reconciles the stale `RUNNING` record to `FAILED`, preserves the
Nextflow cache, refreshes any partial report, and enables **Resume failed run**.

AntraDrishti Studio includes a bounded Recovery Agent for failed runs. It can retry
validated transient network failures automatically, proposes conservative
scheduler-memory changes only after user approval, and stops for scientific,
input, database, software-environment, and unknown failures. It never executes
AI-generated commands or bypasses validation. Optional, privacy-redacted AI
explanations and the complete permission policy are documented in
`docs/recovery-agent.md`.
