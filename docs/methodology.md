# Preserved scientific criteria

Scientific behavior is preserved from historical source
`a23578c8e169086c9891cd76e2f1ab4bc595545e`. Fourteen source files are byte-identical;
five have only recipient-related administrative labels/notes normalized,
including the delivery helper filename and its matching test output path.
All original assertions and filtering parameters remain unchanged.
`reproducibility/scientific_source.tsv` records both historical and published
file hashes and identifies these administrative changes.
`config/datasets.tsv` changes only input paths to generic filenames and the
explanatory input-selection text; dataset IDs, assays, models, formats and
canonical sheet selections are preserved.

Direct or independently supported cell-cycle machinery can justify automatic
exclusion: mitotic cell cycle, cell division, cytokinesis, chromosome
segregation and cell-cycle-linked nuclear DNA replication. Broad proliferation,
regulation, DNA repair and stress evidence do not alone establish exclusion.
GO descendants use only `is_a` and `part_of`; regulatory edges are excluded.
Reactome seeds use exact pathway IDs without an inferred hierarchy.

DNA-damage-tolerance/translesion and mitochondrial-DNA-replication descendants
inherited solely through the DNA-replication seed are review-only. Independent
strict evidence can preserve a strict classification. Broader replication-fork,
meiotic and developmental contexts are treated using the existing configuration.
The original manual review list and Aβ stress-context/gene-consensus logic are
retained unchanged. No new biological criteria are introduced in this export.

The export layer preserves the preceding decision in
`historical_filter_decision`, then produces final `filter_decision`, automatic
exclusion and mutually exclusive review partitions. Historical classifier
categories are evidence fields and must not substitute for the final partition.
The earlier 5,009-exclusion count describes the preserved preceding decisions;
the final workflow excludes 5,067 rows and retains 95,602.

Protein groups retain multiple accessions and authoritative Ensembl mappings.
They are not forced to a single gene or resolved by gene-name guessing. The
original biological-review and cross-omics reconciliation criteria remain
visible in the code and final outputs. Review subsets belong to retained data
and must not be added to retained-row totals.
