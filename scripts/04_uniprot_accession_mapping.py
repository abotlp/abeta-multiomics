#!/usr/bin/env python3
"""Build UniProt accession request and optional cached mapping tables."""

from __future__ import annotations

import argparse
import json
import logging
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

import pandas as pd


LOG = logging.getLogger(__name__)

DEFAULT_IDENTIFIERS = Path("data/interim/all_regulated_identifiers_local.tsv")
DEFAULT_TOKENS = Path("data/interim/all_regulated_identifier_tokens_long.tsv")
DEFAULT_OUTDIR = Path("data/interim")
DEFAULT_EXTERNAL_DIR = Path("data/external/uniprot")
DEFAULT_QC_OUTDIR = Path("results/qc")

ACCESSION_TOKEN_TYPE = "protein_group_accession"
CON_PREFIX = "CON_"
UNIPROT_URL_TEMPLATE = "https://rest.uniprot.org/uniprotkb/{accession}.json"
TRANSIENT_HTTP_STATUS = {408, 429, 500, 502, 503, 504}

REQUIRED_IDENTIFIER_COLUMNS = [
    "row_id",
    "source_sheet",
    "regulation",
    "original_excel_row_number",
    "Protein.Group",
    "accession_tokens",
    "first_accession_in_group",
]

REQUIRED_TOKEN_COLUMNS = [
    "row_id",
    "regulation",
    "source_sheet",
    "original_excel_row_number",
    "token_type",
    "token_order",
    "token_value",
]

REQUEST_COLUMNS = [
    "accession",
    "include_in_uniprot_request",
    "request_status",
    "n_token_occurrences",
    "n_rows",
    "example_row_ids",
]

MAPPING_COLUMNS = [
    "input_accession",
    "resolved_uniprot_primary_accession",
    "uniprot_entry_name",
    "reviewed_status",
    "organism_scientific_name",
    "organism_taxon_id",
    "recommended_protein_name",
    "alternative_protein_names",
    "primary_gene_name",
    "synonym_gene_names",
    "ordered_locus_names",
    "orf_names",
    "subcellular_location_comments",
    "function_comments",
    "has_signal_peptide",
    "has_transmembrane_feature",
    "has_topological_domain_feature",
    "has_chain_feature",
    "secondary_accessions",
    "accession_issue",
    "cache_key",
    "cache_status",
    "http_status",
    "error_message",
]

FAILURE_COLUMNS = [
    "input_accession",
    "http_status",
    "error_type",
    "error_message",
    "cache_status",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Create UniProt accession request tables and optionally fetch/cache "
            "UniProt accession mappings. This does not classify proteins."
        )
    )
    parser.add_argument(
        "--identifiers",
        type=Path,
        default=DEFAULT_IDENTIFIERS,
        help=f"Local identifier table. Default: {DEFAULT_IDENTIFIERS}",
    )
    parser.add_argument(
        "--tokens",
        type=Path,
        default=DEFAULT_TOKENS,
        help=f"Long identifier token table. Default: {DEFAULT_TOKENS}",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        default=DEFAULT_OUTDIR,
        help=f"Directory for generated interim outputs. Default: {DEFAULT_OUTDIR}",
    )
    parser.add_argument(
        "--external-dir",
        type=Path,
        default=DEFAULT_EXTERNAL_DIR,
        help=f"Directory for local UniProt cache. Default: {DEFAULT_EXTERNAL_DIR}",
    )
    parser.add_argument(
        "--qc-outdir",
        type=Path,
        default=DEFAULT_QC_OUTDIR,
        help=f"Directory for QC outputs. Default: {DEFAULT_QC_OUTDIR}",
    )
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Fetch UniProt JSON records for requested accessions and update cache.",
    )
    parser.add_argument(
        "--limit",
        type=int,
        default=None,
        help="Optional maximum number of requested accessions to fetch.",
    )
    parser.add_argument(
        "--sleep-seconds",
        type=float,
        default=0.2,
        help="Seconds to sleep between live UniProt requests. Default: 0.2",
    )
    parser.add_argument(
        "--retries",
        type=int,
        default=3,
        help="Retry attempts for transient live UniProt request failures. Default: 3",
    )
    parser.add_argument(
        "--timeout-seconds",
        type=float,
        default=30.0,
        help="HTTP timeout for live UniProt requests. Default: 30",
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


def join_values(values: list[Any]) -> str:
    return ";".join(clean_text(value) for value in values if clean_text(value) != "")


def join_unique(values: list[Any]) -> str:
    seen: dict[str, None] = {}
    for value in values:
        text = clean_text(value)
        if text:
            seen.setdefault(text, None)
    return ";".join(seen.keys())


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def require_inputs(identifiers_path: Path, tokens_path: Path) -> None:
    missing = [path for path in [identifiers_path, tokens_path] if not path.exists()]
    if missing:
        missing_text = ", ".join(str(path) for path in missing)
        raise FileNotFoundError(
            "Missing required local identifier input(s): "
            f"{missing_text}. Run scripts/01_row_qc.py first, then "
            "scripts/03_build_local_identifier_table.py."
        )


def require_columns(df: pd.DataFrame, required_columns: list[str], label: str) -> None:
    missing = [column for column in required_columns if column not in df.columns]
    if missing:
        raise ValueError(f"{label} is missing required column(s): {', '.join(missing)}")


def load_inputs(identifiers_path: Path, tokens_path: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    require_inputs(identifiers_path, tokens_path)
    identifiers = pd.read_csv(identifiers_path, sep="\t", dtype=str, keep_default_na=False)
    tokens = pd.read_csv(tokens_path, sep="\t", dtype=str, keep_default_na=False)
    require_columns(identifiers, REQUIRED_IDENTIFIER_COLUMNS, "Identifier table")
    require_columns(tokens, REQUIRED_TOKEN_COLUMNS, "Token table")
    return identifiers, tokens


def build_accession_request_records(tokens: pd.DataFrame) -> list[dict[str, object]]:
    accession_rows = tokens.loc[tokens["token_type"] == ACCESSION_TOKEN_TYPE].copy()
    accession_rows["token_value"] = accession_rows["token_value"].map(clean_text)
    accession_rows = accession_rows.loc[accession_rows["token_value"] != ""]

    records: list[dict[str, object]] = []
    for accession, group in accession_rows.groupby("token_value", sort=True):
        starts_contaminant = accession.startswith(CON_PREFIX)
        row_ids = list(dict.fromkeys(group["row_id"].map(clean_text).tolist()))
        records.append(
            {
                "accession": accession,
                "include_in_uniprot_request": not starts_contaminant,
                "request_status": (
                    "excluded_contaminant_prefix" if starts_contaminant else "request"
                ),
                "n_token_occurrences": len(group),
                "n_rows": len(row_ids),
                "example_row_ids": ";".join(row_ids[:20]),
            }
        )
    return records


def request_accessions(request_records: list[dict[str, object]]) -> list[str]:
    return [
        str(record["accession"])
        for record in request_records
        if bool(record["include_in_uniprot_request"])
    ]


def request_summary_records(request_records: list[dict[str, object]]) -> list[dict[str, object]]:
    total_occurrences = sum(int(record["n_token_occurrences"]) for record in request_records)
    requested = [record for record in request_records if record["include_in_uniprot_request"]]
    contaminants = [
        record for record in request_records if record["request_status"] == "excluded_contaminant_prefix"
    ]
    return [
        {"metric": "unique_accession_tokens", "value": len(request_records)},
        {"metric": "total_accession_token_occurrences", "value": total_occurrences},
        {"metric": "unique_accessions_requested", "value": len(requested)},
        {"metric": "unique_contaminant_accessions_excluded", "value": len(contaminants)},
    ]


def cache_path(external_dir: Path) -> Path:
    return external_dir / "uniprot_accession_cache.jsonl"


def load_cache(path: Path) -> dict[str, dict[str, Any]]:
    cache: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return cache

    with path.open("r", encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line:
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError as exc:
                LOG.warning("Skipping malformed cache line %s: %s", line_number, exc)
                continue
            accession = clean_text(record.get("accession"))
            if accession:
                record["_cache_runtime_status"] = "cached"
                cache[accession] = record
    return cache


def append_cache_record(path: Path, record: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as handle:
        handle.write(json.dumps(record, sort_keys=True) + "\n")


def fetch_uniprot_json(
    accession: str,
    timeout_seconds: float,
    retries: int,
) -> dict[str, Any]:
    url = UNIPROT_URL_TEMPLATE.format(accession=quote(accession, safe=""))
    headers = {"Accept": "application/json", "User-Agent": "h2o2-secretome-local-qc/0"}
    last_error = ""
    last_status = 0

    for attempt in range(1, retries + 1):
        request = Request(url, headers=headers)
        try:
            with urlopen(request, timeout=timeout_seconds) as response:
                status = int(response.status)
                payload = json.loads(response.read().decode("utf-8"))
                return {
                    "accession": accession,
                    "status": "ok",
                    "http_status": status,
                    "fetched_at": now_utc(),
                    "payload": payload,
                }
        except HTTPError as exc:
            last_status = int(exc.code)
            try:
                last_error = exc.read().decode("utf-8", errors="replace")
            except Exception:
                last_error = str(exc)
            if last_status not in TRANSIENT_HTTP_STATUS:
                break
        except (URLError, TimeoutError, json.JSONDecodeError) as exc:
            last_error = str(exc)

        if attempt < retries:
            time.sleep(min(2.0 * attempt, 10.0))

    return {
        "accession": accession,
        "status": "failed",
        "http_status": last_status,
        "fetched_at": now_utc(),
        "error": last_error,
    }


def fetch_records(
    accessions: list[str],
    external_dir: Path,
    limit: int | None,
    sleep_seconds: float,
    timeout_seconds: float,
    retries: int,
) -> dict[str, dict[str, Any]]:
    path = cache_path(external_dir)
    cache = load_cache(path)
    selected = accessions[:limit] if limit is not None else accessions

    for index, accession in enumerate(selected, start=1):
        if accession in cache:
            LOG.info("Using cached UniProt record for %s", accession)
            continue

        LOG.info("Fetching UniProt record %s/%s: %s", index, len(selected), accession)
        record = fetch_uniprot_json(accession, timeout_seconds, retries)
        record["_cache_runtime_status"] = "fetched"
        append_cache_record(path, record)
        cache[accession] = record
        if sleep_seconds > 0:
            time.sleep(sleep_seconds)

    return {accession: cache[accession] for accession in selected if accession in cache}


def nested_value(mapping: dict[str, Any], *keys: str) -> str:
    value: Any = mapping
    for key in keys:
        if not isinstance(value, dict):
            return ""
        value = value.get(key)
    return clean_text(value)


def name_values(items: list[dict[str, Any]] | None, key: str = "value") -> list[str]:
    values: list[str] = []
    for item in items or []:
        if isinstance(item, dict):
            values.append(clean_text(item.get(key)))
    return [value for value in values if value]


def protein_full_name(name_block: dict[str, Any] | None) -> str:
    if not isinstance(name_block, dict):
        return ""
    return nested_value(name_block, "fullName", "value")


def reviewed_status(entry_type: str) -> str:
    lowered = entry_type.lower()
    if "reviewed" in lowered and "unreviewed" not in lowered:
        return "reviewed"
    if "unreviewed" in lowered:
        return "unreviewed"
    return clean_text(entry_type)


def gene_fields(payload: dict[str, Any]) -> dict[str, str]:
    genes = payload.get("genes") or []
    primary_names: list[str] = []
    synonyms: list[str] = []
    ordered_locus_names: list[str] = []
    orf_names: list[str] = []

    for gene in genes:
        if not isinstance(gene, dict):
            continue
        primary = nested_value(gene, "geneName", "value")
        if primary:
            primary_names.append(primary)
        synonyms.extend(name_values(gene.get("synonyms")))
        ordered_locus_names.extend(name_values(gene.get("orderedLocusNames")))
        orf_names.extend(name_values(gene.get("orfNames")))

    return {
        "primary_gene_name": join_unique(primary_names),
        "synonym_gene_names": join_unique(synonyms),
        "ordered_locus_names": join_unique(ordered_locus_names),
        "orf_names": join_unique(orf_names),
    }


def comment_values(payload: dict[str, Any], comment_type: str) -> str:
    values: list[str] = []
    for comment in payload.get("comments") or []:
        if not isinstance(comment, dict):
            continue
        if clean_text(comment.get("commentType")) != comment_type:
            continue
        for text in comment.get("texts") or []:
            if isinstance(text, dict):
                values.append(clean_text(text.get("value")))
        for location in comment.get("subcellularLocations") or []:
            if not isinstance(location, dict):
                continue
            values.append(nested_value(location, "location", "value"))
            values.append(nested_value(location, "topology", "value"))
            values.append(nested_value(location, "orientation", "value"))
    return join_unique(values)


def feature_present(payload: dict[str, Any], feature_type: str) -> bool:
    expected = feature_type.lower()
    for feature in payload.get("features") or []:
        if not isinstance(feature, dict):
            continue
        if clean_text(feature.get("type")).lower() == expected:
            return True
    return False


def feature_present_any(payload: dict[str, Any], feature_types: set[str]) -> bool:
    expected = {feature_type.lower() for feature_type in feature_types}
    for feature in payload.get("features") or []:
        if not isinstance(feature, dict):
            continue
        if clean_text(feature.get("type")).lower() in expected:
            return True
    return False


def parse_mapping_record(
    input_accession: str,
    cache_record: dict[str, Any],
    cache_file: Path,
) -> dict[str, object]:
    runtime_status = clean_text(cache_record.get("_cache_runtime_status")) or "cached"
    record_status = "ok" if cache_record.get("status") == "ok" else "failed"
    cache_status = f"{runtime_status}_{record_status}"
    if cache_record.get("status") != "ok":
        return {
            "input_accession": input_accession,
            "resolved_uniprot_primary_accession": "",
            "uniprot_entry_name": "",
            "reviewed_status": "",
            "organism_scientific_name": "",
            "organism_taxon_id": "",
            "recommended_protein_name": "",
            "alternative_protein_names": "",
            "primary_gene_name": "",
            "synonym_gene_names": "",
            "ordered_locus_names": "",
            "orf_names": "",
            "subcellular_location_comments": "",
            "function_comments": "",
            "has_signal_peptide": False,
            "has_transmembrane_feature": False,
            "has_topological_domain_feature": False,
            "has_chain_feature": False,
            "secondary_accessions": "",
            "accession_issue": "api_or_cache_failure",
            "cache_key": f"{cache_file}:{input_accession}",
            "cache_status": cache_status,
            "http_status": cache_record.get("http_status", 0),
            "error_message": clean_text(cache_record.get("error")),
        }

    payload = cache_record.get("payload") or {}
    if not isinstance(payload, dict):
        payload = {}

    protein_description = payload.get("proteinDescription") or {}
    recommended_name = protein_full_name(protein_description.get("recommendedName"))
    alternative_names = [
        protein_full_name(item)
        for item in protein_description.get("alternativeNames") or []
        if isinstance(item, dict)
    ]
    entry_type = clean_text(payload.get("entryType"))
    primary_accession = clean_text(payload.get("primaryAccession"))
    secondary_accessions = name_values(payload.get("secondaryAccessions"), key="")
    if not secondary_accessions:
        secondary_accessions = [clean_text(value) for value in payload.get("secondaryAccessions") or []]
    secondary_accessions = [value for value in secondary_accessions if value]

    accession_issue = ""
    if primary_accession and primary_accession != input_accession:
        accession_issue = "input_differs_from_primary_accession"
        if input_accession in secondary_accessions:
            accession_issue = "input_matches_secondary_accession"

    gene_data = gene_fields(payload)
    return {
        "input_accession": input_accession,
        "resolved_uniprot_primary_accession": primary_accession,
        "uniprot_entry_name": clean_text(payload.get("uniProtkbId")),
        "reviewed_status": reviewed_status(entry_type),
        "organism_scientific_name": nested_value(payload, "organism", "scientificName"),
        "organism_taxon_id": nested_value(payload, "organism", "taxonId"),
        "recommended_protein_name": recommended_name,
        "alternative_protein_names": join_unique(alternative_names),
        "primary_gene_name": gene_data["primary_gene_name"],
        "synonym_gene_names": gene_data["synonym_gene_names"],
        "ordered_locus_names": gene_data["ordered_locus_names"],
        "orf_names": gene_data["orf_names"],
        "subcellular_location_comments": comment_values(payload, "SUBCELLULAR LOCATION"),
        "function_comments": comment_values(payload, "FUNCTION"),
        "has_signal_peptide": feature_present_any(payload, {"Signal", "Signal peptide"}),
        "has_transmembrane_feature": feature_present(payload, "Transmembrane"),
        "has_topological_domain_feature": feature_present(payload, "Topological domain"),
        "has_chain_feature": feature_present(payload, "Chain"),
        "secondary_accessions": join_unique(secondary_accessions),
        "accession_issue": accession_issue,
        "cache_key": f"{cache_file}:{input_accession}",
        "cache_status": cache_status,
        "http_status": cache_record.get("http_status", 0),
        "error_message": "",
    }
def mapping_and_failure_records(
    cache_records: dict[str, dict[str, Any]],
    cache_file: Path,
) -> tuple[list[dict[str, object]], list[dict[str, object]]]:
    mappings: list[dict[str, object]] = []
    failures: list[dict[str, object]] = []
    for accession in sorted(cache_records):
        record = cache_records[accession]
        parsed = parse_mapping_record(accession, record, cache_file)
        mappings.append(parsed)
        if record.get("status") != "ok":
            failures.append(
                {
                    "input_accession": accession,
                    "http_status": record.get("http_status", 0),
                    "error_type": "uniprot_fetch_failure",
                    "error_message": clean_text(record.get("error")),
                    "cache_status": parsed["cache_status"],
                }
            )
    return mappings, failures


def append_row_level_uniprot_columns(
    identifiers: pd.DataFrame,
    mapping_records: list[dict[str, object]],
) -> pd.DataFrame:
    mapping_by_accession = {
        clean_text(record["input_accession"]): record for record in mapping_records
    }
    output = identifiers.copy()

    appended_rows: list[dict[str, object]] = []
    for _, row in output.iterrows():
        accession_tokens = split_semicolon_tokens(row["accession_tokens"])
        mapped_accessions: list[str] = []
        unmapped_accessions: list[str] = []
        primary_accessions: list[str] = []
        entry_names: list[str] = []
        primary_gene_names: list[str] = []
        gene_synonyms: list[str] = []
        recommended_names: list[str] = []
        organism_names: list[str] = []
        taxon_ids: list[str] = []
        reviewed_statuses: list[str] = []
        signal_peptide_values: list[str] = []
        transmembrane_values: list[str] = []
        subcellular_comment_values: list[str] = []
        review_reasons: list[str] = []

        for accession in accession_tokens:
            if accession.startswith(CON_PREFIX):
                unmapped_accessions.append(accession)
                review_reasons.append("contaminant_prefixed_accession")
                continue

            mapping = mapping_by_accession.get(accession)
            if not mapping or not clean_text(mapping.get("resolved_uniprot_primary_accession")):
                unmapped_accessions.append(accession)
                review_reasons.append("unmapped_accession")
                continue

            mapped_accessions.append(accession)
            primary_accessions.append(clean_text(mapping.get("resolved_uniprot_primary_accession")))
            entry_names.append(clean_text(mapping.get("uniprot_entry_name")))
            primary_gene_names.append(clean_text(mapping.get("primary_gene_name")))
            gene_synonyms.append(clean_text(mapping.get("synonym_gene_names")))
            recommended_names.append(clean_text(mapping.get("recommended_protein_name")))
            organism_names.append(clean_text(mapping.get("organism_scientific_name")))
            taxon_ids.append(clean_text(mapping.get("organism_taxon_id")))
            reviewed_statuses.append(clean_text(mapping.get("reviewed_status")))
            signal_peptide_values.append(str(bool(mapping.get("has_signal_peptide"))))
            transmembrane_values.append(str(bool(mapping.get("has_transmembrane_feature"))))
            if clean_text(mapping.get("subcellular_location_comments")):
                subcellular_comment_values.append("True")
            else:
                subcellular_comment_values.append("False")

            if clean_text(mapping.get("accession_issue")):
                review_reasons.append(clean_text(mapping.get("accession_issue")))
            if clean_text(mapping.get("error_message")):
                review_reasons.append("api_or_parsing_issue")
            if clean_text(mapping.get("organism_taxon_id")) != "9606":
                review_reasons.append("non_human_or_missing_taxon")

        unique_gene_names = [value for value in primary_gene_names if value]
        if len(set(unique_gene_names)) > 1:
            review_reasons.append("multiple_primary_gene_names_in_group")
        if unmapped_accessions:
            review_reasons.append("any_unmapped_accession")

        appended_rows.append(
            {
                "uniprot_mapped_accessions": join_values(mapped_accessions),
                "uniprot_unmapped_accessions": join_values(unmapped_accessions),
                "uniprot_primary_accessions": join_values(primary_accessions),
                "uniprot_entry_names": join_values(entry_names),
                "uniprot_gene_primary_names": join_values(primary_gene_names),
                "uniprot_gene_synonyms": join_values(gene_synonyms),
                "uniprot_recommended_protein_names": join_values(recommended_names),
                "uniprot_organism_names": join_values(organism_names),
                "uniprot_taxon_ids": join_values(taxon_ids),
                "uniprot_reviewed_statuses": join_values(reviewed_statuses),
                "uniprot_has_signal_peptide": join_values(signal_peptide_values),
                "uniprot_has_transmembrane": join_values(transmembrane_values),
                "uniprot_has_subcellular_location_comment": join_values(
                    subcellular_comment_values
                ),
                "uniprot_mapping_needs_review": bool(review_reasons),
                "uniprot_mapping_review_reasons": join_unique(review_reasons),
            }
        )

    additions = pd.DataFrame.from_records(appended_rows)
    return pd.concat([output.reset_index(drop=True), additions], axis=1)


def mapping_summary_records(
    request_records: list[dict[str, object]],
    mapping_records: list[dict[str, object]],
    failure_records: list[dict[str, object]],
    joined_rows: pd.DataFrame | None,
    fetch_limit: int | None,
) -> list[dict[str, object]]:
    requested_count = len(request_accessions(request_records))
    mapped_count = sum(
        1 for record in mapping_records if clean_text(record.get("resolved_uniprot_primary_accession"))
    )
    records = [
        {"metric": "unique_accessions_requested", "value": requested_count},
        {"metric": "fetch_limit", "value": fetch_limit if fetch_limit is not None else ""},
        {"metric": "accessions_with_mapping_records", "value": len(mapping_records)},
        {"metric": "accessions_mapped", "value": mapped_count},
        {"metric": "accession_failures", "value": len(failure_records)},
    ]
    if joined_rows is not None:
        records.append({"metric": "rows_preserved", "value": len(joined_rows)})
        records.append(
            {
                "metric": "rows_with_uniprot_mapping_review_flag",
                "value": int(joined_rows["uniprot_mapping_needs_review"].sum()),
            }
        )
    return records


def write_report(
    path: Path,
    identifiers_path: Path,
    tokens_path: Path,
    request_records: list[dict[str, object]],
    fetch: bool,
    mapping_records: list[dict[str, object]] | None = None,
    failure_records: list[dict[str, object]] | None = None,
) -> None:
    requested = request_accessions(request_records)
    contaminants = [
        record for record in request_records if record["request_status"] == "excluded_contaminant_prefix"
    ]
    lines = [
        "# UniProt Accession Mapping Report",
        "",
        f"- Identifier table: `{identifiers_path}`",
        f"- Token table: `{tokens_path}`",
        f"- Unique protein-group accession tokens observed: {len(request_records)}",
        f"- Unique accessions requested for UniProt mapping: {len(requested)}",
        f"- Contaminant-prefixed accessions excluded from fetch: {len(contaminants)}",
        f"- Fetch mode used: {fetch}",
        "",
        "This is UniProt accession mapping only. Protein-group rows remain the quantitative unit, and multi-accession groups are not resolved biologically.",
        "",
        "Generated cache and mapping files are local outputs and are ignored by Git.",
        "",
        "No biological classification, enrichment, secretion prediction, EV annotation, leakage or lysis classification, or cell-cycle classification is performed here.",
        "",
    ]
    if fetch and mapping_records is not None and failure_records is not None:
        mapped_count = sum(
            1 for record in mapping_records if clean_text(record.get("resolved_uniprot_primary_accession"))
        )
        lines.extend(
            [
                "## Fetch Summary",
                "",
                f"- Mapping records written: {len(mapping_records)}",
                f"- Successfully mapped accessions: {mapped_count}",
                f"- Failed accessions: {len(failure_records)}",
                "",
            ]
        )
    else:
        lines.extend(
            [
                "## Planning Mode",
                "",
                "No UniProt API requests were made. Run again with `--fetch` after reviewing the accession request table.",
                "",
            ]
        )
    path.write_text("\n".join(lines), encoding="utf-8")


def run(args: argparse.Namespace) -> None:
    identifiers, tokens = load_inputs(args.identifiers, args.tokens)
    args.outdir.mkdir(parents=True, exist_ok=True)
    args.qc_outdir.mkdir(parents=True, exist_ok=True)

    request_records = build_accession_request_records(tokens)
    request_output = args.outdir / "uniprot_accession_requests.tsv"
    pd.DataFrame.from_records(request_records, columns=REQUEST_COLUMNS).to_csv(
        request_output, sep="\t", index=False
    )
    LOG.info("Wrote %s", request_output)

    request_summary_output = args.qc_outdir / "uniprot_accession_request_summary.tsv"
    pd.DataFrame.from_records(request_summary_records(request_records)).to_csv(
        request_summary_output, sep="\t", index=False
    )
    LOG.info("Wrote %s", request_summary_output)

    mapping_records: list[dict[str, object]] = []
    failure_records: list[dict[str, object]] = []
    joined_rows: pd.DataFrame | None = None

    if args.fetch:
        args.external_dir.mkdir(parents=True, exist_ok=True)
        accessions = request_accessions(request_records)
        cache_records = fetch_records(
            accessions,
            args.external_dir,
            args.limit,
            args.sleep_seconds,
            args.timeout_seconds,
            args.retries,
        )
        mapping_records, failure_records = mapping_and_failure_records(
            cache_records, cache_path(args.external_dir)
        )

        mapping_output = args.outdir / "uniprot_accession_mapping.tsv"
        pd.DataFrame.from_records(mapping_records, columns=MAPPING_COLUMNS).to_csv(
            mapping_output, sep="\t", index=False
        )
        LOG.info("Wrote %s", mapping_output)

        joined_rows = append_row_level_uniprot_columns(identifiers, mapping_records)
        joined_output = args.outdir / "all_regulated_identifiers_with_uniprot.tsv"
        joined_rows.to_csv(joined_output, sep="\t", index=False)
        LOG.info("Wrote %s", joined_output)

        failures_output = args.qc_outdir / "uniprot_accession_mapping_failures.tsv"
        pd.DataFrame.from_records(failure_records, columns=FAILURE_COLUMNS).to_csv(
            failures_output, sep="\t", index=False
        )
        LOG.info("Wrote %s", failures_output)

        mapping_summary_output = args.qc_outdir / "uniprot_accession_mapping_summary.tsv"
        pd.DataFrame.from_records(
            mapping_summary_records(
                request_records, mapping_records, failure_records, joined_rows, args.limit
            )
        ).to_csv(mapping_summary_output, sep="\t", index=False)
        LOG.info("Wrote %s", mapping_summary_output)

    report_output = args.qc_outdir / "uniprot_accession_mapping_report.md"
    write_report(
        report_output,
        args.identifiers,
        args.tokens,
        request_records,
        args.fetch,
        mapping_records if args.fetch else None,
        failure_records if args.fetch else None,
    )
    LOG.info("Wrote %s", report_output)


def main() -> None:
    configure_logging()
    args = parse_args()
    run(args)


if __name__ == "__main__":
    main()
