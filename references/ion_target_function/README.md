# Ion Target Species functional-reference database

AntraDrishti can combine T-pool target-species abundance with a versioned species-to-function table. This produces **detection-weighted reference functional potential**, not measured genes, pathways, metabolic fluxes, or metabolite concentrations.

Supply a TSV or CSV with these required columns:

- `species`
- `feature_type` (`KO`, `EC`, `METACYC`, `AGORA_REACTION`, `METABOLITE`, or `TRAIT`)
- `feature_id`

Optional columns are `feature_name`, `weight`, `direction`, `source`, `source_version`, `evidence_level`, and `reference_id`.

Recommended sources are a frozen eggNOG/KEGG/MetaCyc annotation release for representative genomes and/or AGORA2 genome-scale metabolic reconstructions. Record the exact release and evidence type in every row. Do not mix inferred T-pool scores with PICRUSt2 S-pool output; AntraDrishti reports them separately.

`target_function_reference.example.tsv` demonstrates the schema only and is not a biological database.
