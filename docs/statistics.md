# Statistics interface

Statistics are assay-specific even though they share a report layer.

## Generic and Ion 16S

The executable core uses ASV tables, taxonomy, a phylogenetic tree and metadata
for alpha diversity, beta diversity, PERMANOVA with dispersion testing, and
dependency-light feature-wise exploratory tests. ANCOM-BC2 differential
abundance, MaAsLin2 covariate-adjusted associations and paired/longitudinal
models remain study-specific production extensions and are not labelled as
AntraDrishti results unless an independently validated model has actually run.

## Target Species

Use the vendor-normalized targeted table separately. Report prevalence, normalized
abundance, cross-reactivity warnings and FDR-adjusted group comparisons. Do not
merge targeted counts with ASV counts.

Do not report differential or biomarker results when group is completely confounded
with batch or when sample-size/quality gates fail.

## Executable exploratory statistics

For generic and combined-panel 16S ASV tables, the executable layer calculates
observed features, Shannon and Simpson alpha
diversity, Bray-Curtis distances, a permutation PERMANOVA, a permutation test of
distance-to-group-medoid dispersion, and feature-wise permutation tests with
Benjamini-Hochberg correction. The random seed and permutation count are recorded.

Feature-wise inferential output is forced to non-significant values when a group
is smaller than `statistics_min_group_size` or when the selected group variable is
completely confounded with extraction batch, library batch, or sequencing run.
These tests are an exploratory dependency-light layer, not a replacement for a
pre-registered ANCOM-BC2/MaAsLin2 model with study-specific covariates.

## Study-group results

When metadata is supplied, `STUDY_GROUP_SUMMARY` (`bin/gmp_group_summary.py`)
summarises every analysis by study group and publishes
`statistics/group_summary/`. The report shows each part at the end of its own
tab:

| Report tab | Group section | Page |
|---|---|---|
| 16S community | Mean genus/phylum composition per group, per-sample composition ordered by group, rarefied alpha diversity (observed ASVs, Shannon), genera with the largest between-group gaps | `group_16s.html` |
| Target Species | Libraries with reads / assessable libraries per group, mean within-library abundance, grouped heatmap | `group_target.html` |
| Functional profile | Group means of PICRUSt2 KO/EC/MetaCyc (predicted) and Target reference potential (detection-weighted, not measured) | `group_function.html` |

Downloads: `group_summary.xlsx` holds every group table (all genera and all
function features, per-sample matrices, alpha diversity, exclusions and evidence
wording) with numeric cells. Each figure downloads as SVG, PNG, JPEG, TIFF
(300 dpi) or PDF, each table as CSV, and each page can be saved as PDF. Every
heat-coloured table and heatmap shows its colour scale; downloaded figures keep
the scale and legend inside the image.

`group_summary.html` combines all three. TSV tables (`group_16s_genus.tsv`,
`group_target_species.tsv`, `group_function_*.tsv`, `sample_groups.tsv`) hold the
same numbers.

Rules:

- Groups come from `statistics_group_column` (default `group`). Display order
  follows the metadata sheet unless `statistics_group_order` lists them
  (comma-separated). Samples of one group are always shown together.
- 16S libraries below `group_summary_min_16s_reads` (default 1,000) are left out of
  16S and PICRUSt2 group summaries. Target libraries below
  `group_summary_min_target_reads` panel reads (default 1,000) are left out of
  detection denominators, so absence is never called where depth failed.
- Control samples and samples without a group label are excluded.
- These summaries are descriptive. "Largest differences" ranks the ratio of the
  highest to the lowest group mean to guide review; it is not a test. Confirm
  differences with ANCOM-BC2 or another compositional method.

In Studio, metadata import recognises common group headers (Group, Study group,
Cohort, Condition, Clinical status, Patient group and others). When no header
matches, the column whose values look most like group labels is used and
reported. The **Study group column** picker can switch to any other candidate
column (for example sex or disease stage) or clear the grouping.

## Executable ANCOM-BC2

Set `run_ancombc2: true` to run the separately provisioned ANCOMBC 2.12.0
environment for generic or Ion 16S raw-count tables. The branch uses the
configured metadata group, Benjamini-Hochberg adjustment and the package's
pseudo-count sensitivity analysis. It records the package version, reference
level, prevalence cutoff, group sizes, tested features and discoveries.
Structural-zero screening is enabled with the conservative negative-lower-bound
setting recommended for sparse ASV tables.
The Conda environment pins ANCOMBC 2.12.0, TreeSummarizedExperiment 2.18.0,
mia 1.18.0, phyloseq 1.54.0, microbiome 1.32.0, rbiom 2.2.1 and R 4.5.
ANCOMBC declares phyloseq and microbiome as optional dependencies but requires
them during the TSE data import path used by `ancombc2`. The rbiom pin preserves the
`rbiom::unifrac` export required by mia 1.18.0; newer incompatible rbiom
releases removed that export. The upstream ANCOMBC BioContainer omits required
TreeSummarizedExperiment/mia/phyloseq/microbiome runtime support, so
AntraDrishti intentionally does not advertise that incomplete image as runnable.

With two populated groups, the branch performs one comparison. Multi-group
studies must provide pre-specified `reference:comparison` pairs through
`ancombc2_contrasts`; each pair is fitted independently and labelled in the
combined result table. The branch reports `NOT_RUN` without inventing results
unless each requested comparison meets `ancombc2_min_group_size`, group is not
completely confounded with a recorded batch, and the feature table contains raw
integer counts. The default minimum is five samples per group;
larger, pre-specified cohorts remain preferable. Optional covariate-adjusted or
longitudinal models require a study-specific formula and are not automatically
claimed by this interface.

```yaml
run_ancombc2: true
ancombc2_min_group_size: 5
ancombc2_prevalence_cutoff: 0.1
ancombc2_alpha: 0.05
ancombc2_reference_level: control
ancombc2_contrasts: control:treated,control2:recovered
```

Negative controls (`no_template_control`, `extraction_blank`, and
`library_blank`) are screened for features enriched by prevalence or mean
abundance. Suspected contaminants are reported for every feature space. Removal
is disabled by default and requires `remove_contaminants: true`; the flags,
thresholds, original feature identity and filtered analysis table remain in the
results for audit.

Target Species reports are pivoted into a separate species-by-library matrix.
Vendor biological sample names are resolved to the corresponding Target Species
library through the library metadata bridge. Targeted-panel values are never
merged with 16S ASV counts; they receive an independent contamination and cohort
statistics analysis.
