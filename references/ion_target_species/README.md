# Combined-panel Target Species references

This directory contains only small reporting catalogues that may be distributed
with AntraDrishti. It does **not** contain raw study data, downloaded genomes,
vendor software, or a Target Species nucleotide mapping reference.

`panel_species.tsv` records 73 manufacturer-documented organism labels. The
current product webpage displays 72 labels, while Table 1 of the official 2023
research-assay flyer additionally lists `Cloacibacillus porcorum`. AntraDrishti
retains all 73 documented rows and reports unavailable reference support
explicitly rather than silently dropping a label.

Product-documentation source:
<https://documents.thermofisher.com/TFS-Assets/CSD/Flyers/ampliseq-microbiome-health-reseach-flyer.pdf>

The catalogue is **not** a nucleotide mapping database. Raw Target Species pool
mapping requires a compatible reference FASTA that the user is legally entitled
to use and a scaffold-to-species metadata table. Neither file is distributed in
the public repository. An existing compatible vendor Target Species result
table may instead be imported through Studio.

Expected local-only paths are:

```text
references/ion_target_species/target_species_reference.fasta
references/ion_target_species/target_reference_metadata.tsv
```

When a legally obtained FASTA is available, create reproducible metadata with:

```bash
python3 bin/gmp_ion_reference_metadata.py \
  --reference references/ion_target_species/target_species_reference.fasta \
  --catalogue references/ion_target_species/panel_species.tsv \
  --output references/ion_target_species/target_reference_metadata.tsv \
  --summary references/ion_target_species/reference_build_summary.json
```

Validate that private installation before analysis:

```bash
python3 bin/gmp_ion_reference.py validate \
  --reference references/ion_target_species/target_species_reference.fasta \
  --metadata references/ion_target_species/target_reference_metadata.tsv \
  --catalogue references/ion_target_species/panel_species.tsv \
  --output-dir references/ion_target_species/validation
```

Do not commit the FASTA, generated metadata, validation directory, or vendor
exports. The repository `.gitignore` excludes them by default. Users remain
responsible for the source, license, completeness, and assay compatibility of
their installed reference.

`panel_species_context.tsv` supplies a non-diagnostic research-context layer.
It keeps observed read support separate from ecological roles and reported
disease or health research associations; detection is never converted into a
diagnosis, causal claim, individual risk estimate, or treatment recommendation.

`panel_species_references.tsv` stores manually curated PubMed citations for
specific organism-role statements. Reports distinguish fixed citations from
reproducible PubMed search links so that literature searches are not presented
as individually verified sources.
