# Complete pipeline process

The machine-readable source of truth is `config/process_catalog.json`. It defines
shared steps, the supported 16S and combined-panel branches, database
requirements, dependencies, and expected outputs.

## Branches

1. Generic short-read 16S
2. Generic long-read 16S
3. Combined-panel 16S community branch
4. Combined-panel Target Species branch
   - independent target-species read counts and normalized abundance
   - optional detection-weighted reference functional potential from a versioned
     species-to-function database; never described as measured function

## Dependency gates

- Ion pool outputs remain separate and are paired by biological `sample_id` only
  during reporting and statistical integration.
- Taxonomy databases are run independently; consensus output records conflicts
  rather than overwriting nomenclature.

## Generate a process plan

```bash
python bin/gmp_plan.py \
  --catalog config/process_catalog.json \
  --branch generic_16s_short \
  --output execution_plan.json
```

The execution plan is deterministic and auditable. Implemented Nextflow modules
follow these scientific dependency rules; catalog entries not yet represented by
an executable module remain planned enhancements and must not be interpreted as
completed analyses.

After a run, generate a compact provenance summary with:

```bash
python bin/gmp_report.py --results results \
  --output results/gut_microbiome_report.json \
  --html results/gut_microbiome_report.html
```
