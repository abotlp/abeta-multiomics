#!/usr/bin/env python3
"""Extract GO and Reactome cross-references from the local UniProt cache."""

from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Any

import pandas as pd


LOG = logging.getLogger(__name__)

DEFAULT_CACHE = Path("data/external/uniprot/uniprot_accession_cache.jsonl")
DEFAULT_IDENTIFIERS = Path("data/interim/all_regulated_identifiers_with_uniprot.tsv")
DEFAULT_OUTDIR = Path("data/interim")
DEFAULT_QC_OUTDIR = Path("results/qc")

CON_PREFIX = "CON_"
HUMAN_SCIENTIFIC_NAME = "Homo sapiens"
HUMAN_TAXON_ID = "9606"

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

SUMMARY_COLUMNS = [
    "metric",
    "value",
    "notes",
]

REQUIRED_IDENTIFIER_COLUMNS = [
    "row_id",
    "accession_tokens",
    "uniprot_mapped_accessions",
    "uniprot_primary_accessions",
    "uniprot_organism_names",
    "uniprot_taxon_ids",
    "uniprot_mapping_review_reasons",
]

ROW_SUMMARY_COLUMNS = [
    "n_go_xrefs",
    "n_reactome_xrefs",
    "go_ids",
    "go_terms",
    "go_evidence_codes",
    "reactome_ids",
    "reactome_terms",
    "has_go_xrefs",
    "has_reactome_xrefs",
    "xref_extraction_needs_review",
    "xref_extraction_review_reasons",
]

GO_DESCRIPTION_KEYS = ["GoTerm", "Description", "EntryName"]
REACTOME_DESCRIPTION_KEYS = ["PathwayName", "Description", "EntryName"]
EVIDENCE_KEYS = ["GoEvidenceType", "Evidence", "EvidenceCode", "evidence"]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Extract local GO and Reactome cross-references from the UniProt JSONL "
            "cache. This does not classify proteins or run enrichment."
        )
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=DEFAULT_CACHE,
        help=f"Local UniProt JSONL cache. Default: {DEFAULT_CACHE}",
    )
    parser.add_argument(
        "--identifiers",
        type=Path,
        default=DEFAULT_IDENTIFIERS,
        help=f"Identifier table with UniProt mapping columns. Default: {DEFAULT_IDENTIFIERS}",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help=f"Directory for generated interim outputs. Default: {DEFAULT_OUTDIR}",
    )
    parser.add_argument(
        "--qc-outdir",
        type=Path,
        default=DEFAULT_QC_OUTDIR,
        help=f"Directory for QC outputs. Default: {DEFAULT_QC_OUTDIR}",
    )
    return parser.parse_args()


def configure_logging() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")


def clean_text(value: Any) -> str:
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def split_semicolon_tokens(value: Any) -> list[str]:
    text = clean_text(value)
    if not text:
        return []
    return [part.strip() for part in text.split(";") if part.strip()]


def join_unique(values: list[Any]) -> str:
    seen: dict[str, None] = {}
    for value in values:
        text = clean_text(value)
        if text:
            seen.setdefault(text, None)
    return ";".join(seen.keys())


def require_inputs(cache_path: Path, identifiers_path: Path) -> None:
    missing = [path for path in [cache_path, identifiers_path] if not path.exists()]
    if missing:
        missing_text = ", ".join(str(path) for path in missing)
        raise FileNotFoundError(
            "Missing required generated input(s): "
            f"{missing_text}. To create them, run in order: "
            "1. scripts/01_row_qc.py; "
            "2. scripts/03_build_local_identifier_table.py; "
            "3. scripts/04_uniprot_accession_mapping.py --fetch."
        )


def require_columns(df: pd.DataFrame, required_columns: list[str], label: str) -> None:
    missing = [column for column in required_columns if column not in df.columns]
    if missing:
        raise ValueError(f"{label} is missing required column(s): {', '.join(missing)}")


def nested_value(mapping: dict[str, Any], *keys: str) -> str:
    value: Any = mapping
    for key in keys:
        if not isinstance(value, dict):
            return ""
        value = value.get(key)
    return clean_text(value)


def reviewed_status(entry_type: str) -> str:
    lowered = entry_type.lower()
    if "reviewed" in lowered and "unreviewed" not in lowered:
        return "reviewed"
    if "unreviewed" in lowered:
        return "unreviewed"
    return clean_text(entry_type)


def name_values(items: list[dict[str, Any]] | None) -> list[str]:
    values: list[str] = []
    for item in items or []:
        if isinstance(item, dict):
            value = clean_text(item.get("value"))
            if value:
                values.append(value)
    return values


def primary_gene_name(payload: dict[str, Any]) -> str:
    names: list[str] = []
    for gene in payload.get("genes") or []:
        if not isinstance(gene, dict):
            continue
        value = nested_value(gene, "geneName", "value")
        if value:
            names.append(value)
    return join_unique(names)


def property_pairs(properties: Any) -> list[dict[str, str]]:
    pairs: list[dict[str, str]] = []
    for prop in properties or []:
        if not isinstance(prop, dict):
            continue
        key = clean_text(prop.get("key"))
        value = clean_text(prop.get("value"))
        if key or value:
            pairs.append({"key": key, "value": value})
    return pairs


def property_values(properties: list[dict[str, str]], keys: list[str]) -> list[str]:
    key_set = set(keys)
    return [prop["value"] for prop in properties if prop["key"] in key_set and prop["value"]]


def evidence_values(xref: dict[str, Any], properties: list[dict[str, str]]) -> list[str]:
    values = property_values(properties, EVIDENCE_KEYS)
    for evidence in xref.get("evidences") or []:
        if not isinstance(evidence, dict):
            continue
        evidence_parts = [
            clean_text(evidence.get("evidenceCode")),
            clean_text(evidence.get("source")),
            clean_text(evidence.get("id")),
        ]
        evidence_text = ":".join(part for part in evidence_parts if part)
        if evidence_text:
            values.append(evidence_text)
    return values


def record_metadata(input_accession: str, payload: dict[str, Any]) -> dict[str, str]:
    entry_type = clean_text(payload.get("entryType"))
    return {
        "input_accession": input_accession,
        "uniprot_primary_accession": clean_text(payload.get("primaryAccession")),
        "uniprot_entry_name": clean_text(payload.get("uniProtkbId")),
        "primary_gene_name": primary_gene_name(payload),
        "reviewed_status": reviewed_status(entry_type),
        "organism_scientific_name": nested_value(payload, "organism", "scientificName"),
        "organism_taxon_id": nested_value(payload, "organism", "taxonId"),
    }


def normalize_xref_source(database: str) -> str:
    if database == "GO":
        return "GO"
    if database == "Reactome":
        return "Reactome"
    return ""


def xref_description(source: str, properties: list[dict[str, str]]) -> str:
    if source == "GO":
        return join_unique(property_values(properties, GO_DESCRIPTION_KEYS))
    if source == "Reactome":
        return join_unique(property_values(properties, REACTOME_DESCRIPTION_KEYS))
    return ""


def parse_cache(
    cache_path: Path,
) -> tuple[
    dict[str, dict[str, str]],
    list[dict[str, str]],
    list[dict[str, object]],
    list[dict[str, object]],
    int,
]:
    metadata_by_input: dict[str, dict[str, str]] = {}
    xref_records: list[dict[str, str]] = []
    parse_failures: list[dict[str, object]] = []
    payload_issues: list[dict[str, object]] = []
    cache_records_read = 0

    with cache_path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            text = line.strip()
            if not text:
                continue
            cache_records_read += 1
            try:
                cache_record = json.loads(text)
            except json.JSONDecodeError as exc:
                parse_failures.append(
                    {"line_number": line_number, "error_message": str(exc)}
                )
                continue

            if not isinstance(cache_record, dict):
                parse_failures.append(
                    {"line_number": line_number, "error_message": "JSON record is not an object"}
                )
                continue

            input_accession = clean_text(cache_record.get("accession"))
            payload = cache_record.get("payload")
            if not isinstance(payload, dict):
                if input_accession:
                    payload_issues.append(
                        {
                            "input_accession": input_accession,
                            "issue": "missing_or_invalid_payload",
                        }
                    )
                continue

            if not input_accession:
                input_accession = clean_text(payload.get("primaryAccession"))
            if not input_accession:
                parse_failures.append(
                    {
                        "line_number": line_number,
                        "error_message": "Missing cache accession and payload primaryAccession",
                    }
                )
                continue

            metadata = record_metadata(input_accession, payload)
            metadata_by_input[input_accession] = metadata

            for xref in payload.get("uniProtKBCrossReferences") or []:
                if not isinstance(xref, dict):
                    payload_issues.append(
                        {"input_accession": input_accession, "issue": "invalid_xref_object"}
                    )
                    continue
                database = clean_text(xref.get("database"))
                source = normalize_xref_source(database)
                if not source:
                    continue
                properties = property_pairs(xref.get("properties"))
                xref_records.append(
                    {
                        **metadata,
                        "xref_source": source,
                        "xref_id": clean_text(xref.get("id")),
                        "xref_database": database,
                        "xref_description": xref_description(source, properties),
                        "xref_evidence": join_unique(evidence_values(xref, properties)),
                        "xref_properties_json": json.dumps(
                            properties, ensure_ascii=True, sort_keys=True
                        ),
                    }
                )

    return metadata_by_input, xref_records, parse_failures, payload_issues, cache_records_read


def load_identifiers(identifiers_path: Path) -> pd.DataFrame:
    identifiers = pd.read_csv(identifiers_path, sep="\t", dtype=str, keep_default_na=False)
    require_columns(identifiers, REQUIRED_IDENTIFIER_COLUMNS, "Identifier table")
    return identifiers


def xrefs_by_accession(xref_records: list[dict[str, str]]) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for record in xref_records:
        grouped.setdefault(record["input_accession"], []).append(record)
    return grouped


def accession_has_non_human_metadata(metadata: dict[str, str]) -> bool:
    organism = clean_text(metadata.get("organism_scientific_name"))
    taxon_id = clean_text(metadata.get("organism_taxon_id"))
    if organism and organism != HUMAN_SCIENTIFIC_NAME:
        return True
    if taxon_id and taxon_id != HUMAN_TAXON_ID:
        return True
    return False


def append_row_level_xref_summary(
    identifiers: pd.DataFrame,
    metadata_by_input: dict[str, dict[str, str]],
    xref_records: list[dict[str, str]],
    payload_issues: list[dict[str, object]],
) -> pd.DataFrame:
    grouped_xrefs = xrefs_by_accession(xref_records)
    payload_issue_accessions = {
        clean_text(issue.get("input_accession")) for issue in payload_issues
    }
    payload_issue_accessions.discard("")

    summary_rows: list[dict[str, object]] = []
    for _, row in identifiers.iterrows():
        accession_tokens = split_semicolon_tokens(row["accession_tokens"])
        mapped_accessions = set(split_semicolon_tokens(row["uniprot_mapped_accessions"]))
        previous_reasons = split_semicolon_tokens(row["uniprot_mapping_review_reasons"])

        go_ids: list[str] = []
        go_terms: list[str] = []
        go_evidence: list[str] = []
        reactome_ids: list[str] = []
        reactome_terms: list[str] = []
        review_reasons: list[str] = []

        for accession in accession_tokens:
            if accession.startswith(CON_PREFIX):
                review_reasons.append("contaminant_prefixed_accession")
                continue

            metadata = metadata_by_input.get(accession)
            accession_xrefs = grouped_xrefs.get(accession, [])
            if accession in mapped_accessions and not accession_xrefs:
                review_reasons.append("no_go_or_reactome_xrefs_for_mapped_accession")
            if accession in mapped_accessions and not metadata:
                review_reasons.append("missing_cache_record_for_mapped_accession")
            if metadata and accession_has_non_human_metadata(metadata):
                review_reasons.append("non_human_or_unexpected_taxon")
            if accession in payload_issue_accessions:
                review_reasons.append("json_payload_issue")

            for xref in accession_xrefs:
                if xref["xref_source"] == "GO":
                    go_ids.append(xref["xref_id"])
                    go_terms.append(xref["xref_description"])
                    go_evidence.extend(split_semicolon_tokens(xref["xref_evidence"]))
                elif xref["xref_source"] == "Reactome":
                    reactome_ids.append(xref["xref_id"])
                    reactome_terms.append(xref["xref_description"])

        if any("contaminant" in reason for reason in previous_reasons):
            review_reasons.append("previous_contaminant_mapping_review")
        if "multiple_primary_gene_names_in_group" in previous_reasons:
            review_reasons.append("multiple_primary_gene_names_in_group")

        unique_go_ids = join_unique(go_ids)
        unique_reactome_ids = join_unique(reactome_ids)
        summary_rows.append(
            {
                "n_go_xrefs": len(split_semicolon_tokens(unique_go_ids)),
                "n_reactome_xrefs": len(split_semicolon_tokens(unique_reactome_ids)),
                "go_ids": unique_go_ids,
                "go_terms": join_unique(go_terms),
                "go_evidence_codes": join_unique(go_evidence),
                "reactome_ids": unique_reactome_ids,
                "reactome_terms": join_unique(reactome_terms),
                "has_go_xrefs": bool(unique_go_ids),
                "has_reactome_xrefs": bool(unique_reactome_ids),
                "xref_extraction_needs_review": bool(review_reasons),
                "xref_extraction_review_reasons": join_unique(review_reasons),
            }
        )

    additions = pd.DataFrame.from_records(summary_rows, columns=ROW_SUMMARY_COLUMNS)
    return pd.concat([identifiers.reset_index(drop=True), additions], axis=1)


def summary_records(
    cache_records_read: int,
    metadata_by_input: dict[str, dict[str, str]],
    xref_records: list[dict[str, str]],
    identifiers: pd.DataFrame,
    row_summary: pd.DataFrame,
    parse_failures: list[dict[str, object]],
    payload_issues: list[dict[str, object]],
) -> list[dict[str, object]]:
    go_records = [record for record in xref_records if record["xref_source"] == "GO"]
    reactome_records = [
        record for record in xref_records if record["xref_source"] == "Reactome"
    ]
    go_accessions = {record["input_accession"] for record in go_records}
    reactome_accessions = {record["input_accession"] for record in reactome_records}
    non_human_accessions = [
        accession
        for accession, metadata in metadata_by_input.items()
        if accession_has_non_human_metadata(metadata)
    ]
    rows_without_xrefs = int(
        (~row_summary["has_go_xrefs"] & ~row_summary["has_reactome_xrefs"]).sum()
    )
    rows_requiring_review = int(row_summary["xref_extraction_needs_review"].sum())
    return [
        {"metric": "cache_records_read", "value": cache_records_read, "notes": "non-empty JSONL lines"},
        {
            "metric": "unique_uniprot_accessions_parsed",
            "value": len(metadata_by_input),
            "notes": "unique input accessions with parseable UniProt payloads",
        },
        {"metric": "go_xrefs_extracted", "value": len(go_records), "notes": "long-form GO rows"},
        {
            "metric": "reactome_xrefs_extracted",
            "value": len(reactome_records),
            "notes": "long-form Reactome rows",
        },
        {"metric": "accessions_with_go_xrefs", "value": len(go_accessions), "notes": ""},
        {
            "metric": "accessions_with_reactome_xrefs",
            "value": len(reactome_accessions),
            "notes": "",
        },
        {"metric": "identifiers_rows_preserved", "value": len(identifiers), "notes": ""},
        {"metric": "rows_with_no_go_or_reactome_xrefs", "value": rows_without_xrefs, "notes": ""},
        {
            "metric": "rows_requiring_xref_extraction_review",
            "value": rows_requiring_review,
            "notes": "",
        },
        {
            "metric": "non_human_accessions",
            "value": len(non_human_accessions),
            "notes": ";".join(non_human_accessions[:20]),
        },
        {
            "metric": "json_parse_failures",
            "value": len(parse_failures),
            "notes": ";".join(str(item.get("line_number")) for item in parse_failures[:20]),
        },
        {
            "metric": "json_payload_issues",
            "value": len(payload_issues),
            "notes": ";".join(
                clean_text(item.get("input_accession")) for item in payload_issues[:20]
            ),
        },
    ]


def report_lines(
    cache_path: Path,
    identifiers_path: Path,
    summary: list[dict[str, object]],
) -> list[str]:
    summary_lookup = {record["metric"]: record["value"] for record in summary}
    return [
        "# UniProt GO/Reactome Cross-Reference Extraction Report",
        "",
        f"- UniProt cache: `{cache_path}`",
        f"- Identifier table: `{identifiers_path}`",
        f"- Cache records read: {summary_lookup['cache_records_read']}",
        f"- Unique UniProt accessions parsed: {summary_lookup['unique_uniprot_accessions_parsed']}",
        f"- GO xrefs extracted: {summary_lookup['go_xrefs_extracted']}",
        f"- Reactome xrefs extracted: {summary_lookup['reactome_xrefs_extracted']}",
        f"- Accessions with GO xrefs: {summary_lookup['accessions_with_go_xrefs']}",
        f"- Accessions with Reactome xrefs: {summary_lookup['accessions_with_reactome_xrefs']}",
        f"- Identifier rows preserved: {summary_lookup['identifiers_rows_preserved']}",
        f"- Rows with no GO/Reactome xrefs: {summary_lookup['rows_with_no_go_or_reactome_xrefs']}",
        f"- Rows requiring xref extraction review: {summary_lookup['rows_requiring_xref_extraction_review']}",
        f"- Non-human accessions: {summary_lookup['non_human_accessions']}",
        f"- JSON parse failures: {summary_lookup['json_parse_failures']}",
        "",
        "This step extracts GO and Reactome cross-references only. It does not classify cell-cycle proteins and does not run enrichment.",
        "",
        "Protein-group rows remain the quantitative unit. The row-level summary preserves the identifier table and appends derived xref summary columns without exploding rows.",
        "",
        "Generated interim and QC outputs remain local and ignored by Git.",
        "",
        "This prepares the next branch, which will use `config/cell_cycle_seed_terms.tsv` to annotate cell-cycle evidence.",
        "",
    ]


def run(args: argparse.Namespace) -> None:
    require_inputs(args.cache, args.identifiers)
    identifiers = load_identifiers(args.identifiers)

    args.outdir.mkdir(parents=True, exist_ok=True)
    args.qc_outdir.mkdir(parents=True, exist_ok=True)

    metadata_by_input, xref_records, parse_failures, payload_issues, cache_records_read = (
        parse_cache(args.cache)
    )
    row_summary = append_row_level_xref_summary(
        identifiers, metadata_by_input, xref_records, payload_issues
    )
    summary = summary_records(
        cache_records_read,
        metadata_by_input,
        xref_records,
        identifiers,
        row_summary,
        parse_failures,
        payload_issues,
    )

    xref_output = args.outdir / "uniprot_go_reactome_xrefs.tsv"
    pd.DataFrame.from_records(xref_records, columns=XREF_COLUMNS).to_csv(
        xref_output, sep="\t", index=False
    )
    LOG.info("Wrote %s", xref_output)

    row_summary_output = args.outdir / "all_regulated_go_reactome_xref_summary.tsv"
    row_summary.to_csv(row_summary_output, sep="\t", index=False)
    LOG.info("Wrote %s", row_summary_output)

    qc_summary_output = args.qc_outdir / "uniprot_go_reactome_xref_summary.tsv"
    pd.DataFrame.from_records(summary, columns=SUMMARY_COLUMNS).to_csv(
        qc_summary_output, sep="\t", index=False
    )
    LOG.info("Wrote %s", qc_summary_output)

    report_output = args.qc_outdir / "uniprot_go_reactome_xref_report.md"
    report_output.write_text(
        "\n".join(report_lines(args.cache, args.identifiers, summary)), encoding="utf-8"
    )
    LOG.info("Wrote %s", report_output)


def main() -> None:
    configure_logging()
    args = parse_args()
    run(args)


if __name__ == "__main__":
    main()
