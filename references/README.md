# Reference database preparation

Large reference databases are intentionally not stored in the source repository.
The public SILVA classifier and the accession-documented public competitive
Target Species reference are installed automatically by `bootstrap-linux.sh`
or on the first Studio start. The installer downloads from the authoritative
source or the versioned AntraDrishti release, verifies pinned SHA-256 checksums
and writes the required provenance locally.
It can also be run directly:

```bash
python3 bin/setup_references.py
```

Keep every additional downloaded release under this directory and record its
release, source, local path, and checksum in a project copy of
`config/databases.yml`.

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

The automated installer verifies this SHA-256 checksum:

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

## Target Species reference

The automated public bundle is assembled from 101 public NCBI GenBank `GCA`
assemblies and includes its full source-accession table, checksums and NCBI data
usage notice. It represents 66 of 72 verified public current panel labels and
uses additional genomes as competitive decoys. It is a transparent research
mapping reference, not a complete vendor-validated amplicon reference.

Users may replace it with a compatible custom or licensed FASTA and matching
metadata at the standard paths with one command:

```bash
python3 bin/setup_references.py \
  --target-reference /path/to/licensed_target_reference.fasta \
  --target-metadata /path/to/target_reference_metadata.tsv
```

A compatible vendor Target Species results table may instead be imported through
Studio. The third supported route is the clearly labelled 16S panel research
screen; it does not claim vendor-equivalent T-pool detection.
