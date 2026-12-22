# Execute the frozen workflow

Create the environment in `environment.yml`, obtain the files described in
[docs/data_access.md](docs/data_access.md), and stage them in a separate fresh
workspace. Run from the public checkout:

```bash
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace --check-only
python tools/reproduce_offline.py --workspace /path/to/abeta-workspace
```

The runner uses the current environment's Python and records every argument,
exit code and duration in the private workspace's `run-record.json`; individual
stage logs are under `logs/`. It performs this sequence:

1. `00_prepare_inputs.py`: canonical tables, input manifest, sample/QC metadata.
2. `02_fetch_ensembl_annotations.py`: planning, then `--fetch --sleep-seconds 0`
   to assemble all cached Ensembl 115 batch responses.
3. `04_uniprot_accession_mapping.py`: request planning with explicit input,
   output and external-cache paths.
4. `04_bulk_fill_uniprot_cache.py --sleep-seconds 0`: verify the complete cache;
   no accessions are missing and no requests are needed.
5. The accession mapper with `--fetch --retries 4 --sleep-seconds 0`: use only
   the verified local UniProt cache.
6. `05_extract_uniprot_go_reactome_xrefs.py`: local cross-reference extraction.
7. `03_build_unified_evidence.py`: combine evidence and structured mappings.
8. `06_annotate_cell_cycle_evidence.py`: unchanged cell-cycle classifier.
9. `07_export_results.py`: final Aβ decisions, partitions and workbooks.
10. `09_audit_cross_omics_biology.py`: biological audit workbook.
11. Compile scripts and run `python -m unittest discover -s tests -v` inside
    the workspace, where snapshots and regenerated results are available.
12. `08_prepare_manuscript_delivery.py`: package the regenerated delivery.

Recipient-related administrative filenames and labels have been normalized;
the scientific computation is unchanged. No historical output is used as input to a fresh run.

## Offline adaptation

The historical Ensembl script makes a live release-metadata lookup even when
all 304 batch files are cached. `tools/offline_entry.py` imports that script,
substitutes the release **115** from the checksum-verified metadata, and invokes
its normal entry point. It preserves the frozen acquisition metadata after
assembly. Only this metadata lookup is substituted; annotation processing and
classification remain unchanged. Sleep delays are disabled for cache replay.

All stages execute with Python network operations blocked. The runner verifies
all staged input/snapshot hashes again after completion. Running historical
fetch commands directly bypasses these protections and is not the documented
reproduction procedure.

The final packaging script requires the biological audit workbook, so **09 must
precede 08**. Earlier instructions that put 08 first could only succeed when a
previous audit workbook was already present.
