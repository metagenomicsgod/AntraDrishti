# Quality controls and acceptance gates

AntraDrishti treats negative and positive controls as different evidence.

## Negative controls

Set `control_type` to `negative_control`, `no_template_control`,
`extraction_blank`, or `library_blank` in metadata. AntraDrishti reports features
enriched in controls by prevalence or abundance. Removal is disabled by default;
enable it only with a documented study protocol using `remove_contaminants: true`.

## Positive controls and mock communities

Set `control_type` to `positive_control` and provide
`mock_expected_composition`. The expected-composition CSV/TSV must contain:

```text
sample_id,taxonomy,expected_relative_abundance
MOCK001,d__Bacteria; ...; g__Lactobacillus,0.50
```

Sample identifiers are matched independently of a terminal `_16S` or `-16S`
library suffix. Taxonomy strings should use the same nomenclature as the selected
classifier. A reusable example is in `templates/mock_expected_composition.csv`.

For every rank from domain to the configured required rank, AntraDrishti reports:

- true-positive, false-positive and false-negative taxa;
- taxon detection rate and taxon accuracy rate;
- expected and observed relative abundance; and
- Bray-Curtis dissimilarity.

The default acceptance gate is genus-level taxon detection rate at least 0.80
and Bray-Curtis dissimilarity at most 0.30. These are configurable starting
points, not universal regulatory thresholds. Predefine assay-specific limits
from validation runs before interpreting experimental cohorts.

```yaml
mock_expected_composition: templates/mock_expected_composition.csv
mock_taxonomy_depth: 6
mock_min_taxon_detection_rate: 0.8
mock_max_bray_curtis: 0.3
mock_min_observed_relative_abundance: 0.001
```

A failed positive-control gate is prominently reported but does not delete
results. Investigate primer compatibility, sequencing depth, contamination,
classifier compatibility and expected taxonomy before accepting the run.
