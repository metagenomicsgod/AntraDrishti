# Contributing to AntraDrishti

Thank you for helping improve AntraDrishti. Contributions should preserve its
research-use, assay-aware interpretation and reproducibility guarantees.

## Before opening a pull request

1. Create a focused branch and keep unrelated changes separate.
2. Never commit human sequence data, sample identifiers, Studio runs, analysis
   outputs, credentials, downloaded classifiers, or proprietary references.
3. Add or update tests for every behavior change.
4. Run the local validation suite:

   ```bash
   python -m unittest discover -s tests -p "test_*.py"
   nextflow config -flat >/tmp/antradrishti.resolved.config
   ```

5. Update user documentation when inputs, outputs, parameters, databases or
   interpretation rules change.

## Scientific changes

Pull requests affecting taxonomy, statistics, functional inference, target
mapping or clinical-context text must document the evidence source, version,
expected limitations and a reproducible test fixture. Detection must never be
converted into diagnosis, causality or treatment advice.

## Reporting issues

Use a minimal synthetic example whenever possible. Do not attach identifiable
sample data or restricted reference files. Security concerns should follow
`SECURITY.md` rather than a public issue.

