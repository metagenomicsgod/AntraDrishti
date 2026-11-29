# Reference database preparation

Reference databases are intentionally not stored in the source repository.
Keep each downloaded release under this directory and record its release,
source, local path, and checksum in a project copy of `config/databases.yml`.

## Combined-panel and generic 16S

Use a QIIME 2-compatible SILVA classifier whose training environment is
compatible with the QIIME 2 release used by the pipeline. For the combined-panel
multi-region 16S pool, use an appropriate full-length classifier. For a generic
single-region assay, a classifier extracted and trained for the actual primer
region is preferred.

Place the selected artifact at:

```text
references/silva_classifier.qza
```

The pipeline uses the official QIIME 2 2026.1 amplicon environment. Use the
SILVA 138.2 SSURef NR99 uniform full-length classifier trained with QIIME 2
2025.7 for the Ion multi-region pool; SILVA lists QIIME 2 2026.1 as compatible
with that classifier. Review the SILVA license before
downloading. Do not substitute a placeholder text file for a QIIME artifact in
a real run.

After downloading, record its SHA-256 checksum:

```bash
sha256sum references/silva_classifier.qza
```

Update `silva_classifier.release`, `source`, and `sha256` in the project database
manifest, then validate Ion vendor-import readiness:

```bash
python3 bin/gmp_database_manifest.py \
  --manifest config/databases.yml \
  --analysis-mode combined_16s_target_panel \
  --base-dir . \
  --output-dir database_readiness/ion
```

Add `--ion-target-raw` only when the Target Species FASTQ/BAM pool will be
mapped locally. That route additionally requires the licensed kit-compatible
target FASTA and its completed `target_reference_metadata.tsv`. Importing an
Ion Reporter Target Species result table does not require that local target
reference.

The command fails before analysis when an entry is absent, still contains a
placeholder, points to a missing path, or has a mismatched checksum for a
file-backed reference.
