# Input templates: Combined 16S Community and Target Panel

Replace all EXAMPLE rows, fill the flat Nextflow parameters, then validate with
`gmp_input.py validate`. For raw Target Species mapping, populate
`target_reference_metadata.tsv` from the exact reference FASTA used by the
compatible target-panel workflow. Each FASTA reference ID must occur once in
the table; include the assay amplicon count when available.

AntraDrishti validates every metadata species label against the shipped, verified
`references/ion_target_species/panel_species.tsv` catalogue. The catalogue alone
cannot be used for read mapping; the matching nucleotide reference is required.
