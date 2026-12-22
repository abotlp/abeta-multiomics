# Annotation provenance

`reproducibility/annotation_snapshots.tsv` records relative paths, exact sizes
and SHA-256 digests for every required frozen annotation file. Only checksums
and provenance are distributed; the original annotation caches are excluded.

| Source | Frozen provenance |
|---|---|
| GO ontology | go-basic release `2026-07-26`, 32,227,785 bytes. Recorded retrieval 24 August 2026; source URL and checksum are in `config/go_ontology_reference.tsv`. Only `is_a` and `part_of` are traversed. |
| Ensembl identity/GO | Release **115**, September 2025 archive BioMart, dataset `hsapiens_gene_ensembl`; recorded retrieval `2026-11-03T10:00:27+00:00`. 152 identity and 152 GO batches; 29,830 mapped IDs from 30,345 requests, 515 unresolved, 341,068 gene–GO rows. |
| UniProt | 10,738 unique successful records, 631,519,625 bytes. 5,595 records match the upstream cache exactly and carry 17 June 2026 timestamps; 5,143 carry 3 November timestamps. Of the latter, 4,378 record `uniprotkb_search_batch`; 765 lack a method label. No single UniProt release or full response-header history was recorded. |
| Reactome | 35,785 cross-references across 7,096 UniProt accessions, extracted from the frozen UniProt JSON. Exact curated pathway-ID matching, with no stored Reactome hierarchy or separate release identifier. Transcript evidence is Ensembl GO. |

The GO ontology release is distinct from the dates/versions of GO assignments
inside Ensembl or UniProt records. Mixed annotation acquisition dates are
preserved; the pipeline does not claim a uniform contemporary database release.
The saved Ensembl release metadata is reused locally, rather than rechecked
against a moving external service. Exact snapshots reproduce the supplied
annotation state; they do not independently authenticate original acquisition.

Primary endpoint provenance:

- GO: the release URL in `config/go_ontology_reference.tsv`;
- Ensembl: `https://sep2025.archive.ensembl.org/biomart/martservice` and
  `https://sep2025.rest.ensembl.org/info/software?content-type=application/json`;
- UniProt individual records: `https://rest.uniprot.org/uniprotkb/{accession}.json`;
- UniProt batch searches: `https://rest.uniprot.org/uniprotkb/search`.

These URLs document acquisition sources, not commands to refresh annotations.
