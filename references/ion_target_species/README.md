# Combined-panel Target Species references

The Git repository contains only small reporting catalogues. The public
competitive Target Species nucleotide reference is distributed separately as a
versioned GitHub Release asset and installed automatically with:

```bash
python3 bin/setup_references.py --public-target
```

The bundle contains no raw study data or vendor software. It contains 3,338
sequence records assembled from 101 public NCBI GenBank `GCA` assemblies,
scaffold-to-species metadata, a complete source-accession table, checksums and
the NCBI data usage notice.

`panel_species.tsv` records 73 manufacturer-documented organism labels. The
current product webpage displays 72 labels, while Table 1 of the official 2023
research-assay flyer additionally lists `Cloacibacillus porcorum`. AntraDrishti
retains all 73 documented rows and reports unavailable reference support
explicitly rather than silently dropping a label.

Product-documentation source:
<https://documents.thermofisher.com/TFS-Assets/CSD/Flyers/ampliseq-microbiome-health-reseach-flyer.pdf>

The catalogue is **not** itself a nucleotide mapping database. The automatically
installed public bundle supplies a transparent competitive whole-genome research
reference and scaffold-to-species metadata. It is not a complete
vendor-validated amplicon reference. An existing compatible vendor Target
Species result table may instead be imported through Studio.

Expected local-only paths are:

```text
references/ion_target_species/target_species_reference.fasta
references/ion_target_species/target_reference_metadata.tsv
```

When a compatible custom FASTA is available, create reproducible metadata with:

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

Do not commit large FASTA files, generated metadata, validation directories, or
vendor exports to normal Git history. The repository `.gitignore` excludes them
by default. The public reference remains a release asset; custom-reference users
remain responsible for source, license, completeness and assay compatibility.

`panel_species_context.tsv` supplies a non-diagnostic research-context layer.
It keeps observed read support separate from ecological roles and reported
disease or health research associations; detection is never converted into a
diagnosis, causal claim, individual risk estimate, or treatment recommendation.

`panel_species_references.tsv` stores manually curated PubMed citations for
specific organism-role statements. Reports distinguish fixed citations from
reproducible PubMed search links so that literature searches are not presented
as individually verified sources.
