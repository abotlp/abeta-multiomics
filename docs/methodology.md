# How the cell-cycle filter works

Expression levels and statistical significance do not affect the filtering
decisions. An annotation alone cannot establish why a protein was detected
in the culture medium.

## Annotation sources and matching

For protein groups, the pipeline uses Gene Ontology (GO) annotations and
Reactome cross-references from each UniProt accession. For transcriptome
rows, it uses GO annotations from Ensembl release 115.
See [annotation sources](annotation_provenance.md).

The [term list](../config/cell_cycle_seed_terms.tsv) marks 10 GO Biological
Process terms and 8 Reactome pathways as `strict`. These cover mitosis, cell
division, chromosome segregation, cytokinesis, cell-cycle transitions,
checkpoints and DNA replication.

Three additional GO terms and two Reactome pathways can flag a row for
review. For example, *cell population proliferation* alone cannot trigger
exclusion.

The [classifier](../scripts/06_annotate_cell_cycle_evidence.py) matches GO terms
and their descendants through `is_a` and `part_of` in go-basic (26 July 2026).
Reactome pathway IDs must match exactly.

## Initial decisions

A strict match normally leads to exclusion. The classifier initially flags
potential contaminants and groups with multiple primary gene names for
review. Two rules also limit exclusions based on GO descendants.

- For [DNA damage tolerance and mitochondrial DNA replication](../config/cell_cycle_nonproliferative_descendant_review.tsv),
  a match through the DNA replication term alone counts only for review.
- A row stays for review if every remaining strict match is a GO descendant
  in a listed [replication fork, meiotic or developmental context](../config/cell_cycle_descendant_context_review_terms.tsv).

## Gene-level decisions across the six datasets

The [mapping step](../scripts/03_build_unified_evidence.py) pools Ensembl gene
IDs from the three transcriptomes. A transcriptome row qualifies for a shared
decision if it has exactly one gene ID.
A protein group qualifies if exactly one of its mapped genes occurs in that
pool. For example, a group mapped to A and B qualifies if only A appears in
the transcriptomes. Rows without a qualifying ID keep their initial decision.

The [export step](../scripts/07_export_results.py) flags a gene for review
and retains all its eligible rows when all three conditions hold.

1. At least one row was initially excluded.
2. A matched annotation name contains `DNA damage`, `DNA repair`, `mismatch repair`,
   `base excision`, `base-excision`, `translesion`, `replication fork`, `senescence`
   or `stress` (case-insensitive).
3. No eligible row for the gene has strict evidence for cell division,
   chromosome segregation, cytokinesis or mitotic spindle involvement.

For [four specified genes](../config/abeta_manual_gene_review.tsv), all
eligible rows are retained and flagged for review regardless of those
conditions. The list gives the reason and UniProt reference for each exception.

After these rules, any remaining exclusion applies to all eligible rows for
that gene across the six datasets. Otherwise, a review flag on any eligible
row applies to all of them.

## Interpreting the results

Use `filter_decision` for the final result. The column `historical_filter_decision`
records the decision before the gene-level rules.

| Final decision | Included in the filtered tables? |
| --- | --- |
| `retain` | Yes |
| `retain_for_review` | Yes, flagged for follow-up |
| `exclude_strict_cell_cycle` | No |

In the [reference run](validation.md), 5,009 initial exclusions became 5,067
final exclusions. The 6,865 rows retained for review comprise 338 borderline
cases, 3,613 broad annotations, 1,259 mapping issues, 86 possible contaminants,
440 Aβ-specific flags and 1,129 flags carried over from other datasets.
The separate 349-row workbook covers the original set of contextual matches.
Those rows can fall into different final review categories.

The filter does not use sample pairing. The condition and replicate assignments
of the 18 intensity columns need separate confirmation for paired analyses.
