# AntraDrishti mock-community benchmark

Measures how closely AntraDrishti recovers communities of **known composition**, and
compares it with other 16S workflows run on the same reads. Results feed a methods
paper; they are not a claim of clinical validity.

## Datasets (mockrobiota, Bokulich et al. 2016, doi:10.1128/mSystems.00062-16)

| ID | Community | Why it is included |
|---|---|---|
| mock-12 | 27 strains, V4 (515F/806R); some strains differ by one nucleotide ("Extreme", Callahan et al. 2016) | Tests exact sequence-variant resolution |
| mock-20, mock-22 | 20 strains (BEI HM-782D), even, V4 | Detection and evenness |
| mock-21, mock-23 | Same 20 strains, staggered over three orders of magnitude (BEI HM-783D) | Abundance accuracy and low-abundance recall |

All five are already demultiplexed single samples. Reads are downloaded at run time into
`benchmarks/data/` (git-ignored); only scripts, the manifest and synonym rules are committed.

## Pipelines compared

1. **AntraDrishti, DADA2** — default settings, consensus taxonomy (SILVA + GTDB + Greengenes2).
2. **AntraDrishti, Deblur** — same, Deblur.
3. **QIIME 2 standard workflow** — `dada2 denoise-paired` + `feature-classifier classify-sklearn` with the same SILVA classifier, no consensus (the most common published setup).
4. Later, with approval to install: nf-core/ampliseq.

Each database is also scored on its own, so the effect of the consensus step is visible.

## Pre-registered settings

Settings are fixed **before** any result is seen and are identical across pipelines where the
tools allow. Nothing is tuned on these datasets; if a setting is changed later, every pipeline is
re-run and both versions are reported.

| Setting | Value |
|---|---|
| Primers | Removed with cutadapt where present (515F/806R) |
| DADA2 truncation | Per dataset, fixed in `settings.tsv` before any run: position where the median quality first drops below 25 (nf-core/ampliseq's default rule, measured by `read_profile.py`), capped at 250 bp so no read runs past the V4 fragment. Lengths apply to primer-trimmed reads |
| Deblur trim length | 5th percentile of merged read length, measured by `deblur_trim.sh` on 20,000 pairs merged as the pipeline merges them. Deblur is run only where pairs merge; the 2x301 mocks (20-23) merge at 0.06-0.16% and are recorded as not runnable |
| Classifier | Uniform (not stool-weighted, since mocks are not stool) SILVA 138.2 NR99, GTDB r220 and Greengenes2 2024.09 full-length, as in `config/databases.yml` |
| Other steps | PICRUSt2 off; de novo tree (MAFFT + FastTree); no metadata, so no group statistics |
| Detection threshold | Reported at 0 and at 0.1% relative abundance |

## Running it

```bash
bash benchmarks/fetch_mockrobiota.sh          # ~970 MB of reads plus expected files, with SHA-256 checksums
python3 benchmarks/read_profile.py ...        # quality profiles behind settings.tsv
bash benchmarks/run_benchmark.sh              # every pipeline on every mock, then scores (resumable)
bash benchmarks/rescore_consensus.sh          # re-derive the consensus of finished runs with the current rule
python3 benchmarks/summarise.py               # results/summary.tsv and summary.md
```

Results of the first run are in `RESULTS.md`.

## Scores (`score_mock.py`)

- **Taxa** (genus and species): true/false positives and negatives, precision, recall, F1.
  Unassigned reads are not counted as taxa but are reported as a fraction.
- **Composition**: Bray-Curtis dissimilarity between observed and expected relative
  abundance at genus level (unassigned reads included as their own category).
- **Sequences** (where expected sequences are provided): expected strains recovered by an
  exact-match ASV, fraction of reads in exact and ≤1-mismatch ASVs, and spurious ASVs
  matching no expected strain.
- **Cost**: wall-clock time and peak memory from the Nextflow trace.

## Name matching

Expected taxonomies use SILVA 123 / Greengenes 13_8 names. Names are compared after removing
rank prefixes, database suffixes (`_A`, `_368345`), "sensu stricto" qualifiers and trailing
numbers. Renamed or merged genera are matched only through `genus_synonyms.tsv`, where every
row gives the reason and source. No other fuzzy matching is used.
