# Obtain and stage the inputs

No public accession for the experimental inputs or full frozen annotation
bundle is supplied in this release. Request the required files from the study
team through the associated manuscript's corresponding-author contact and
Data Availability statement. Access and redistribution are determined by the
data owners. This repository does not promise that access will be granted.
If the manuscript's contact details are not yet available, ask the repository
maintainer through GitHub for the applicable access procedure; do not attach
private files to public issues.
Do not use current live annotations in place of the frozen snapshots.

## Experimental files

The nine required files are identified by generic destination names and exact
byte counts/SHA-256 hashes in `reproducibility/input_checksums.tsv`:

- `data/raw/transcriptomics_HA.csv` and its matching `.xlsx` duplicate;
- `data/raw/transcriptomics_HMC3.csv` and its matching `.xlsx` duplicate;
- `data/raw/transcriptomics_SHSY5Y.csv` and its matching `.xlsx` duplicate;
- `data/raw/secretome_HA.xlsx`;
- `data/raw/secretome_HMC3.xlsx`;
- `data/raw/secretome_SHSY5Y.xlsx`.

Copy or rename the delivered files to those paths without editing their bytes.
Transcript CSVs must retain `gene_id`, `N1_CTL`, `N2_CTL`, `N3_CTL`, `N1_Ab42`,
`N2_Ab42`, `N3_Ab42`; XLSX duplicates are required for format validation.
Proteomics workbooks must retain their original columns and sheets, including
`Hoja1` and HMC3's `Statistics` sheet. Preserve the six original intensity-column
headers. The scripts audit existing instrument-style column names; renaming
columns would change the inputs and fail the checksum check.

## Annotation snapshots

Obtain all **309** files listed in
`reproducibility/annotation_snapshots.tsv`, preserving their relative paths:

- GO `data/reference/go/go-basic.obo`, release 2026-07-26;
- Ensembl 115 identity and GO aggregate TSVs, frozen reference metadata, and
  152 identity plus 152 GO BioMart batch responses;
- the complete historical UniProt JSONL cache.

The GO release is identified by its immutable source URL in
`config/go_ontology_reference.tsv`. The selected historical Ensembl/UniProt
bundle is not deposited here; request that exact bundle from the study team.
Reactome evidence is contained in the UniProt snapshot. No additional Reactome
file is required.

Example layout:

```text
/path/to/abeta-workspace/
  data/
    raw/                        # nine files with generic filenames above
    reference/go/go-basic.obo
    external/
      ensembl/                  # all manifest-listed files and biomart_batches/
      uniprot/uniprot_accession_cache.jsonl
```

The fresh workspace must contain only those staged files under `data/`.
Do not stage original results, scientific source directories, personal metadata
or correspondence. The runner creates its own configuration and metadata.

Public synthetic tests can validate the software without access to these
files. Regenerating the manuscript results requires authorized access to the
exact inputs and snapshots. No new biological annotation acquisition is part
of the offline reproduction.
