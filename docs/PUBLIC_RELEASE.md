# Public release checklist

This checklist defines what may enter the public AntraDrishti repository.

## Included

- Nextflow workflows, modules and configuration templates
- Studio source code and static assets
- Python/R helper programs
- environment specifications
- documentation and empty input templates
- small synthetic test fixtures
- public reporting catalogues with recorded provenance

## Excluded

- FASTQ/BAM/CRAM files from laboratory or public studies
- participant metadata, identifiers and local samplesheets
- `work/`, `results/`, `studio-data/`, logs and generated reports
- downloaded SILVA/QIIME artifacts and other reference databases
- user-supplied or vendor-restricted Target Species references
- machine diagnostics, absolute local paths and credentials

Before every release:

```bash
git status --short
git ls-files | python bin/gmp_public_release_audit.py
python -m unittest discover -s tests -p "test_*.py"
```

The release audit fails on tracked sensitive extensions, generated directories,
machine-specific paths, common credential patterns and files larger than the
public-source limit. Review all findings manually; an automated pass does not
replace privacy or license review.

Create an immutable version tag only after CI succeeds. Archive the GitHub
release with Zenodo, then add its DOI to `CITATION.cff` and the README.
