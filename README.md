# Cell-cycle filtering for the amyloid-β study

We screened secretome and transcriptome data from HA, HMC3 and SH-SY5Y cells
for protein groups and genes associated with the cell cycle. The aim was to
reduce potential confounding by cell proliferation in culture.

The [filtering rules](docs/methodology.md) explain how the pipeline uses
Gene Ontology and Reactome annotations to decide which rows to exclude or
keep for review across the six datasets.

## Run the tests

Run these commands from the repository root. The tests use small examples
and require no study data.

```bash
conda env create -f environment.yml
conda activate abeta-multiomics
python -m unittest discover -s tests/public -v
```

## Reproduce the filtered tables

Use [v1.0.0](https://github.com/abotlp/abeta-multiomics/releases/tag/v1.0.0)
and the environment above. Request the original tables and annotation snapshots
from the study’s corresponding author. Follow the
[data access instructions](docs/data_access.md) to set up a new directory
outside the repository.

Replace `/path/to/abeta-workspace` with that directory. The first command
checks the files. The second runs all [processing steps](commands.md) offline.

```bash
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace --check-only
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace
```

## Read the results

Each table in `results/annotated/` records the final decision for each row in
`filter_decision`. The [reference run](docs/validation.md) excluded 5,067 of
100,669 rows. Of the 95,602 retained rows, 6,865 were flagged for review.

## Software history

We adapted the filter from [h2o2-secretome](https://github.com/abotlp/h2o2-secretome).
See the [source revisions](docs/software_provenance.md) and [attribution](NOTICE.md).
