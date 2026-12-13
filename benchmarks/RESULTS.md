# Benchmark results — first run (2026-12-13)

Settings: `settings.tsv`, fixed before any run. Software: AntraDrishti at 8d70b14 plus this change,
QIIME 2 2026.1 amplicon, 8 threads (WSL2, 19 GB). Scores at genus level, 0.1% detection threshold.
These are five mock communities on one platform (Illumina V4); they are a benchmark, not a
scientific or clinical validation.

## Genus-level accuracy, mean of mock-20, -21, -22, -23

| Pipeline / taxonomy | F1 | Precision | Recall | Bray-Curtis (lower is better) |
|---|---|---|---|---|
| AntraDrishti DADA2, SILVA | 0.842 | 1.000 | 0.735 | 0.233 |
| QIIME 2 standard (DADA2 + SILVA) | 0.842 | 1.000 | 0.735 | 0.233 |
| AntraDrishti DADA2, Greengenes2 | 0.824 | 1.000 | 0.706 | 0.323 |
| AntraDrishti DADA2, consensus (rule in this change) | 0.804 | 1.000 | 0.676 | 0.300 |
| AntraDrishti DADA2, GTDB r220 | 0.725 | 0.958 | 0.588 | 0.440 |
| AntraDrishti DADA2, consensus (previous rule) | 0.638 | 1.000 | 0.471 | 0.494 |

Per mock (F1): SILVA 0.90 / 0.74 / 0.94 / 0.79; consensus, this change 0.87 / 0.74 / 0.87 / 0.74;
consensus, previous rule 0.69 / 0.58 / 0.69 / 0.58.

## Sequence recovery (AntraDrishti DADA2; identical to QIIME 2 standard)

| Mock | Expected strains recovered exactly | Reads in exact ASVs | Reads in 1-mismatch ASVs | ASVs | Spurious ASVs | Wall time |
|---|---|---|---|---|---|---|
| mock-20 | 19/20 | 97.5% | 2.5% | 22 | 0 | 10.0 min |
| mock-21 | 16/20 | 99.9% | 0.1% | 17 | 0 | 7.9 min |
| mock-22 | 19/20 | 97.5% | 2.2% | 52 | 30 | 8.0 min |
| mock-23 | 18/20 | 99.5% | 0.2% | 47 | 27 | 7.7 min |

## Findings

1. **Denoising and SILVA classification reproduce the standard QIIME 2 workflow exactly**
   (identical ASVs, labels and scores on all five mocks).
2. **The previous consensus rule lost about half the genera.** A database that stopped at
   "Bacteria" (below its confidence threshold) blocked the others: *E. coli* was reported as
   "Bacteria" although SILVA called Escherichia-Shigella. Greengenes2 split suffixes above genus
   (`Pseudomonadales_A_660879`) were not matched to SILVA names. The rule in this change lets
   databases that stop early abstain (down to genus; species still needs two databases), and
   matches split suffixes above genus and SILVA "sensu stricto" genera. Precision stays 1.000.
3. **GTDB r220 makes confident errors on some V4 ASVs**, e.g. *Bacteroides vulgatus* as
   *Nonomuraea* (an actinomycete) at confidence 0.97. The consensus outvotes it.
4. **AntraDrishti's Deblur path cannot use 2x301 V4 reads.** Read pairs longer than the ~253 bp
   fragment overhang each other ("staggered"), and vsearch merging with default settings rejects
   them (0.06-0.16% merge). Deblur ran only on mock-12 (2x251).
5. **mock-22 and -23 (primers on the reads) give 27-30 low-count spurious ASVs**, mock-20 and -21
   (no primers on the reads) none; likely residual primer or adapter after 5'-only primer
   trimming. Not yet investigated.

## Limitations

- **mock-12 is excluded from the means**: every pipeline, including QIIME 2 standard, scores
  genus F1 0.2-0.3 and only 0.4% of reads match its published expected sequences, so its truth
  files appear not to cover V4 as sequenced. Its numbers are in `results/summary.tsv` only.
- Species scores are not comparable across databases: the SILVA classifier assigns no species.
- Expected taxonomies use SILVA 123 names; renamed genera are matched only through
  `genus_synonyms.tsv`, each row with its source and, where added after the first scoring, the
  exact-sequence evidence.
- nf-core/ampliseq, 16SPIP and BioMaS were not run.
