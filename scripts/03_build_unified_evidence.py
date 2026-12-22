#!/usr/bin/env python3
"""Combine transcript Ensembl and protein UniProt evidence for cell-cycle curation."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Any

import pandas as pd


XREF_COLUMNS = [
    "input_accession",
    "uniprot_primary_accession",
    "uniprot_entry_name",
    "primary_gene_name",
    "reviewed_status",
    "organism_scientific_name",
    "organism_taxon_id",
    "xref_source",
    "xref_id",
    "xref_database",
    "xref_description",
    "xref_evidence",
    "xref_properties_json",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--canonical-dir", type=Path, default=Path("data/interim/canonical")
    )
    parser.add_argument(
        "--ensembl-identity",
        type=Path,
        default=Path("data/external/ensembl/ensembl_gene_identity.tsv"),
    )
    parser.add_argument(
        "--ensembl-go",
        type=Path,
        default=Path("data/external/ensembl/ensembl_gene_go.tsv"),
    )
    parser.add_argument(
        "--protein-row-xrefs",
        type=Path,
        default=Path("data/interim/uniprot/all_regulated_go_reactome_xref_summary.tsv"),
    )
    parser.add_argument(
        "--protein-xrefs",
        type=Path,
        default=Path("data/interim/uniprot/uniprot_go_reactome_xrefs.tsv"),
    )
    parser.add_argument(
        "--uniprot-cache",
        type=Path,
        default=Path("data/external/uniprot/uniprot_accession_cache.jsonl"),
    )
    parser.add_argument("--outdir", type=Path, default=Path("data/interim/unified"))
    parser.add_argument("--qc-dir", type=Path, default=Path("results/qc/unified"))
    parser.add_argument(
        "--mapping-dir", type=Path, default=Path("results/identifier_mapping")
    )
    return parser.parse_args()


def clean(value: Any) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return ""
    return str(value).strip()


def join_unique(values: list[Any]) -> str:
    return ";".join(dict.fromkeys(clean(value) for value in values if clean(value)))


def require(path: Path) -> None:
    if not path.exists():
        raise FileNotFoundError(f"Missing required generated input: {path}")


def aggregate_identity(frame: pd.DataFrame) -> pd.DataFrame:
    required = {"ensembl_gene_id", "external_gene_name", "gene_biotype"}
    missing = sorted(required - set(frame.columns))
    if missing:
        raise ValueError("Ensembl identity missing columns: " + ", ".join(missing))
    return (
        frame.groupby("ensembl_gene_id", sort=False, as_index=False)
        .agg(
            external_gene_name=("external_gene_name", lambda values: join_unique(list(values))),
            gene_biotype=("gene_biotype", lambda values: join_unique(list(values))),
        )
    )


def transcript_rows(canonical_dir: Path, identity: pd.DataFrame) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for path in sorted(canonical_dir.glob("transcriptomics_*.tsv")):
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        frame["ensembl_gene_id"] = frame["gene_id"].str.split(".", n=1).str[0]
        frame = frame.merge(identity, on="ensembl_gene_id", how="left", validate="many_to_one")
        frame["external_gene_name"] = frame["external_gene_name"].fillna("")
        frame["gene_biotype"] = frame["gene_biotype"].fillna("")
        unmapped = frame["external_gene_name"].eq("") & frame["gene_biotype"].eq("")
        frame["regulation"] = frame["dataset_id"]
        frame["Genes"] = frame["external_gene_name"]
        frame["accession_tokens"] = frame["ensembl_gene_id"]
        frame["uniprot_primary_accessions"] = ""
        frame["uniprot_mapping_needs_review"] = unmapped
        frame["uniprot_mapping_review_reasons"] = unmapped.map(
            {True: "ensembl_gene_not_returned_by_current_release", False: ""}
        )
        frame["xref_extraction_needs_review"] = unmapped
        frame["xref_extraction_review_reasons"] = unmapped.map(
            {True: "ensembl_gene_not_returned_by_current_release", False: ""}
        )
        frame["identifier_review_reasons"] = frame["uniprot_mapping_review_reasons"]
        frame["is_contaminant_protein_group"] = False
        frame["is_multi_accession_group"] = False
        frame["is_multi_gene_group"] = False
        frame["n_accession_tokens"] = 1
        frame["n_raw_gene_tokens"] = 1
        frames.append(frame)
    if not frames:
        raise FileNotFoundError(f"No transcriptomics tables in {canonical_dir}")
    return pd.concat(frames, ignore_index=True, sort=False)


def transcript_xrefs(go: pd.DataFrame, identity: pd.DataFrame) -> pd.DataFrame:
    required = {"ensembl_gene_id", "go_id"}
    missing = sorted(required - set(go.columns))
    if missing:
        raise ValueError("Ensembl GO table missing columns: " + ", ".join(missing))
    names = identity.set_index("ensembl_gene_id")["external_gene_name"].to_dict()
    records: list[dict[str, str]] = []
    for row in go.drop_duplicates(["ensembl_gene_id", "go_id"]).to_dict("records"):
        gene_id = clean(row["ensembl_gene_id"])
        go_id = clean(row["go_id"])
        records.append(
            {
                "input_accession": gene_id,
                "uniprot_primary_accession": "",
                "uniprot_entry_name": "",
                "primary_gene_name": clean(names.get(gene_id, "")),
                "reviewed_status": "",
                "organism_scientific_name": "Homo sapiens",
                "organism_taxon_id": "9606",
                "xref_source": "GO",
                "xref_id": go_id,
                "xref_database": "Ensembl BioMart",
                "xref_description": "",
                "xref_evidence": "Ensembl BioMart GO annotation",
                "xref_properties_json": "{}",
            }
        )
    return pd.DataFrame(records, columns=XREF_COLUMNS)


def property_map(properties: Any) -> dict[str, list[str]]:
    output: dict[str, list[str]] = {}
    for prop in properties or []:
        if not isinstance(prop, dict):
            continue
        key = clean(prop.get("key"))
        value = clean(prop.get("value"))
        if key and value:
            output.setdefault(key, []).append(value)
    return output


def uniprot_ensembl_mapping(cache_path: Path) -> pd.DataFrame:
    records: list[dict[str, str]] = []
    with cache_path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            cached = json.loads(line)
            input_accession = clean(cached.get("accession"))
            payload = cached.get("payload")
            if cached.get("status") != "ok" or not isinstance(payload, dict):
                continue
            primary = clean(payload.get("primaryAccession"))
            for xref in payload.get("uniProtKBCrossReferences") or []:
                if not isinstance(xref, dict) or clean(xref.get("database")) != "Ensembl":
                    continue
                props = property_map(xref.get("properties"))
                gene_ids = [
                    value.split(".", 1)[0]
                    for value in props.get("GeneId", [])
                    if value.startswith("ENSG")
                ]
                for gene_id in gene_ids:
                    records.append(
                        {
                            "input_accession": input_accession,
                            "resolved_uniprot_primary_accession": primary,
                            "ensembl_gene_id": gene_id,
                            "ensembl_transcript_ids": join_unique(props.get("TranscriptId", [])),
                            "ensembl_protein_ids": join_unique(props.get("ProteinId", [])),
                            "mapping_source": "UniProtKB structured Ensembl cross-reference",
                        }
                    )
    return pd.DataFrame.from_records(
        records,
        columns=[
            "input_accession",
            "resolved_uniprot_primary_accession",
            "ensembl_gene_id",
            "ensembl_transcript_ids",
            "ensembl_protein_ids",
            "mapping_source",
        ],
    ).drop_duplicates()


def append_group_ensembl(
    rows: pd.DataFrame,
    mapping: pd.DataFrame,
    common_gene_ids: set[str] | None = None,
) -> pd.DataFrame:
    mapped_by_accession = (
        mapping.groupby("input_accession")["ensembl_gene_id"]
        .agg(lambda values: list(dict.fromkeys(values)))
        .to_dict()
    )
    additions: list[dict[str, Any]] = []
    for row in rows.to_dict("records"):
        accessions = [token for token in clean(row.get("accession_tokens")).split(";") if token]
        biological = [token for token in accessions if not token.startswith("CON_")]
        ids_by_accession = {token: mapped_by_accession.get(token, []) for token in biological}
        mapped_accessions = [token for token, ids in ids_by_accession.items() if ids]
        all_ids = list(dict.fromkeys(gene_id for ids in ids_by_accession.values() for gene_id in ids))
        common_ids = (
            [gene_id for gene_id in all_ids if gene_id in common_gene_ids]
            if common_gene_ids is not None
            else []
        )
        if not biological:
            status = "contaminant_only"
        elif not mapped_accessions:
            status = "unmapped"
        elif len(mapped_accessions) < len(biological):
            status = "partial_accession_mapping"
        elif len(all_ids) == 1:
            status = "complete_single_ensembl_gene"
        else:
            status = "complete_multiple_ensembl_genes"
        if common_gene_ids is None:
            common_status = "not_evaluated"
        elif len(common_ids) == 1:
            common_status = "unique_common_transcriptome_gene"
        elif len(common_ids) > 1:
            common_status = "multiple_common_transcriptome_genes"
        else:
            common_status = "no_common_transcriptome_gene"
        additions.append(
            {
                "ensembl_gene_ids": ";".join(all_ids),
                "n_ensembl_gene_ids": len(all_ids),
                "ensembl_mapping_status": status,
                "ensembl_mapping_needs_review": status
                not in {"complete_single_ensembl_gene", "contaminant_only"},
                "ensembl_unmapped_accessions": ";".join(
                    token for token in biological if not ids_by_accession[token]
                ),
                "common_transcriptome_ensembl_gene_ids": ";".join(common_ids),
                "n_common_transcriptome_ensembl_gene_ids": len(common_ids),
                "common_transcriptome_mapping_status": common_status,
                "common_transcriptome_mapping_needs_review": common_status
                != "unique_common_transcriptome_gene",
            }
        )
    return pd.concat([rows.reset_index(drop=True), pd.DataFrame(additions)], axis=1)


def run(args: argparse.Namespace) -> None:
    for path in [
        args.ensembl_identity,
        args.ensembl_go,
        args.protein_row_xrefs,
        args.protein_xrefs,
        args.uniprot_cache,
    ]:
        require(path)
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.qc_dir.mkdir(parents=True, exist_ok=True)
    args.mapping_dir.mkdir(parents=True, exist_ok=True)

    identity = aggregate_identity(
        pd.read_csv(args.ensembl_identity, sep="\t", dtype=str, keep_default_na=False)
    )
    go = pd.read_csv(args.ensembl_go, sep="\t", dtype=str, keep_default_na=False)
    transcripts = transcript_rows(args.canonical_dir, identity)
    transcript_go = transcript_xrefs(go, identity)

    proteins = pd.read_csv(
        args.protein_row_xrefs, sep="\t", dtype=str, keep_default_na=False
    )
    protein_xrefs = pd.read_csv(
        args.protein_xrefs, sep="\t", dtype=str, keep_default_na=False
    )
    mapping = uniprot_ensembl_mapping(args.uniprot_cache)
    transcriptome_gene_ids = set(transcripts["ensembl_gene_id"])
    proteins = append_group_ensembl(
        proteins, mapping, common_gene_ids=transcriptome_gene_ids
    )

    unified_rows = pd.concat([transcripts, proteins], ignore_index=True, sort=False).fillna("")
    unified_xrefs = pd.concat(
        [transcript_go, protein_xrefs.reindex(columns=XREF_COLUMNS)],
        ignore_index=True,
        sort=False,
    ).fillna("")
    if unified_rows["row_id"].duplicated().any():
        raise AssertionError("Unified rows contain duplicated row_id values")
    expected = len(transcripts) + len(proteins)
    if len(unified_rows) != expected:
        raise AssertionError("Unified row preservation failed")

    unified_rows.to_csv(args.outdir / "all_rows_xref_summary.tsv", sep="\t", index=False)
    unified_xrefs.to_csv(args.outdir / "all_identifier_xrefs.tsv", sep="\t", index=False)
    mapping.to_csv(args.mapping_dir / "uniprot_to_ensembl_long.tsv", sep="\t", index=False)
    proteins.loc[
        :,
        [
            "row_id",
            "dataset_id",
            "cell_line",
            "Protein.Group",
            "Genes",
            "ensembl_gene_ids",
            "n_ensembl_gene_ids",
            "ensembl_mapping_status",
            "ensembl_mapping_needs_review",
            "ensembl_unmapped_accessions",
            "common_transcriptome_ensembl_gene_ids",
            "n_common_transcriptome_ensembl_gene_ids",
            "common_transcriptome_mapping_status",
            "common_transcriptome_mapping_needs_review",
        ],
    ].to_csv(args.mapping_dir / "protein_group_to_ensembl.tsv", sep="\t", index=False)

    summary: list[dict[str, Any]] = [
        {"section": "rows", "dataset_id": "all", "metric": "unified_rows", "value": len(unified_rows)},
        {"section": "rows", "dataset_id": "all", "metric": "transcriptomics_rows", "value": len(transcripts)},
        {"section": "rows", "dataset_id": "all", "metric": "secretome_rows", "value": len(proteins)},
        {"section": "xrefs", "dataset_id": "all", "metric": "xref_rows", "value": len(unified_xrefs)},
        {"section": "mapping", "dataset_id": "all", "metric": "uniprot_ensembl_edges", "value": len(mapping)},
    ]
    for (dataset_id, status), count in proteins.groupby(
        ["dataset_id", "ensembl_mapping_status"], sort=True
    ).size().items():
        summary.append(
            {
                "section": "protein_group_mapping",
                "dataset_id": dataset_id,
                "metric": status,
                "value": int(count),
            }
        )
    for (dataset_id, status), count in proteins.groupby(
        ["dataset_id", "common_transcriptome_mapping_status"], sort=True
    ).size().items():
        summary.append(
            {
                "section": "cross_omics_common_mapping",
                "dataset_id": dataset_id,
                "metric": status,
                "value": int(count),
            }
        )
    pd.DataFrame(summary).to_csv(args.qc_dir / "unified_evidence_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run(parse_args())
