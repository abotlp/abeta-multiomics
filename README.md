# Aβ multi-omics cell-cycle curation

Reproducible manuscript software for conservative cell-cycle curation of three
secretome and three transcriptome datasets. The scientific implementation is
preserved from historical source commit
`a23578c8e169086c9891cd76e2f1ab4bc595545e`, adapted from
[abotlp/h2o2-secretome](https://github.com/abotlp/h2o2-secretome) at
`d28037a23ae8224ae3830d5e2dc0b2e80848a2ec`.

This repository contains software, configuration, tests and checksum manifests.
Experimental inputs, generated results and annotation snapshots are obtained
separately. See [data access](docs/data_access.md),
[annotation provenance](docs/annotation_provenance.md), and
[software attribution](NOTICE.md).

## Install the verified environment

```bash
conda env create -f environment.yml
conda activate abeta-multiomics
```

The validated versions are Python 3.11.15, pandas 3.0.3, openpyxl 3.1.5 and
NumPy 2.4.6. `requirements.txt` pins the Python dependencies for an existing
Python 3.11.15 environment. These are the versions verified by replay; an
independent November per-run software lock was not available.

## Validate without experimental data

```bash
python -m unittest discover -s tests/public -v
python -m compileall -q scripts tools tests
```

The public tests exercise the historical DNA-replication safeguards, synthetic
one-to-many identifier mapping, checksum rejection, workspace protection and
network blocking. Fictional fixtures are under `tests/fixtures/`.

## Reproduce the manuscript curation

Obtain the exact inputs and 309 annotation files listed in
`reproducibility/input_checksums.tsv` and
`reproducibility/annotation_snapshots.tsv`. Stage only those files in a fresh
workspace outside this checkout, using the paths in the manifests. Then run:

```bash
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace --check-only
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace
```

The runner verifies versions and all input/snapshot hashes before execution. It
copies the scientific code into the workspace and runs all stages,
all 11 original tests, and delivery packaging with network calls blocked.
Outputs and logs remain in that workspace. A workspace containing prior outputs
is refused. See [commands.md](commands.md) for the execution order and offline
adaptation.

The verified reference totals are **100,669 input rows, 5,067 excluded rows and
95,602 retained rows**. The final review disposition contains 6,865 retained
rows, partitioned into 338 borderline, 3,613 broad, 1,259 mapping, 86 contaminant,
440 Aβ-context and 1,129 consensus-review rows. Review subsets are not additional
observations. The separate 349-row contextual-review workbook is an audit subset,
not the final borderline partition.

## Scientific interpretation

Direct cell-cycle/division evidence drives automatic exclusions. Broad
proliferation, DNA repair, stress and contextual descendant evidence are treated
conservatively. GO traversal uses `is_a` and `part_of`; Reactome matching uses
exact curated IDs. The Aβ export layer preserves `historical_filter_decision`
and applies the original Aβ stress-context and cross-omics consensus criteria.
Use final `filter_decision` for the published retained/excluded partition.
See [methodology](docs/methodology.md).

The 18 proteomics intensity columns still require confirmed condition/replicate
mapping before differential or paired multi-omics analysis. That unresolved
metadata does not prevent this identifier annotation and curation workflow.

For citation, reference the associated manuscript and the exact repository
release/version used. No manuscript accession or DOI is invented here.
