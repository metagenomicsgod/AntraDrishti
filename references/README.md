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

## Additional 16S taxonomy databases

These pre-trained classifiers come from the official QIIME 2 data resources
(https://library.qiime2.org/data-resources). Each one is pinned to the SHA-256
published there and installed under `references/classifiers/` with an
`*_ATTRIBUTION.txt` file. They need QIIME 2 2024.5 to 2026.1 (scikit-learn 1.4.2).

| ID | Database | Size | Use |
|---|---|---|---|
| `silva_138_2` | SILVA 138.2 SSU Ref NR99, full-length, uniform | ~220 MB | Default; always installed |
| `silva_138_human_stool` | SILVA 138 99%, human-stool weighted | 218 MB | Experimental; may improve precision for stool |
| `gtdb_r220` | GTDB r220, full-length | 203 MB | Genome-based taxonomy |
| `gtdb_r220_human_stool` | GTDB r220, human-stool weighted | 203 MB | Experimental; unreliable for *Bacteroides* |
| `greengenes2_2024_09` | Greengenes2 2024.09, full-length backbone | 180 MB | Any 16S region, including the Ion multi-region kit |
| `greengenes2_2024_09_v4` | Greengenes2 2024.09, V4 515F/806R | 49 MB | Single-amplicon V4 data only |

```bash
python3 bin/setup_references.py --list-classifiers
python3 bin/setup_references.py --classifier gtdb_r220     # or --classifier all
```

Studio offers the same list with Install buttons and writes a per-run database
manifest with the release, source and checksum of exactly the variants used.
Cite each database you use (see its attribution file).

Keep every additional downloaded release under this directory and record its
release, source, local path, and checksum in a project copy of
`config/databases.yml`.

## Phylogenetic tree (SEPP reference trees)

The 16S tree is built by placing each ASV onto a curated full-length reference
tree with SEPP (`qiime fragment-insertion sepp`; Janssen et al. 2018, mSystems).
This is required for the Ion 16S panel: its ASVs come from several variable
regions and cannot be aligned to each other, so a de novo tree is not valid.

Download from the QIIME 2 data resources into `references/sepp/`:

| File | Size | SHA-256 |
|---|---|---|
| `sepp-refs-silva-128.qza` | 181 MB | `d2806713f1a4f7daf51a26a403c726bbfa1d63db511b4be6f1e497acec0a4950` |
| `sepp-refs-gg-13-8.qza` | 50 MB | `e252b83d7d5fbf2a9e14e594768e3578b33b557c34e22b6abc83b324689b1360` |

```bash
mkdir -p references/sepp
curl -fL -o references/sepp/sepp-refs-silva-128.qza https://data.qiime2.org/classifiers/sepp-ref-dbs/sepp-refs-silva-128.qza
sha256sum references/sepp/sepp-refs-silva-128.qza
```

Studio lists every reference in `references/sepp/` and uses the SILVA tree by
default. On the command line pass `--sepp_reference references/sepp/sepp-refs-silva-128.qza`.
The pipeline checks the file against the SHA-256 above and records it in the
tree QC. Without a reference the tree is built de novo (MAFFT + FastTree), which
is acceptable only for single-region data; the report says so.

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
