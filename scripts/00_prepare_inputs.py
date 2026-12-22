#!/usr/bin/env python3
"""Audit Manuscript's delivery and build row-preserving canonical input tables."""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path
from typing import Any

import pandas as pd


DEFAULT_CONFIG = Path("config/datasets.tsv")
DEFAULT_INTERIM = Path("data/interim")
DEFAULT_METADATA = Path("metadata")
DEFAULT_QC = Path("results/qc")

REQUIRED_CONFIG_COLUMNS = {
    "dataset_id",
    "assay",
    "cell_line",
    "cell_model",
    "input_path",
    "input_format",
    "sheet_name",
    "canonical_reason",
}
TRANSCRIPT_REQUIRED = [
    "gene_id",
    "N1_CTL",
    "N2_CTL",
    "N3_CTL",
    "N1_Ab42",
    "N2_Ab42",
    "N3_Ab42",
]
PROTEOMICS_REQUIRED = [
    "Protein.Group",
    "Protein.Names",
    "Genes",
    "First.Protein.Description",
    "N.Sequences",
    "N.Proteotypic.Sequences",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, default=DEFAULT_CONFIG)
    parser.add_argument("--interim-dir", type=Path, default=DEFAULT_INTERIM)
    parser.add_argument("--metadata-dir", type=Path, default=DEFAULT_METADATA)
    parser.add_argument("--qc-dir", type=Path, default=DEFAULT_QC)
    return parser.parse_args()


def clean(value: Any) -> str:
    if value is None or (isinstance(value, float) and pd.isna(value)):
        return ""
    return str(value).strip()


def split_semicolon(value: Any) -> list[str]:
    return [token.strip() for token in clean(value).split(";") if token.strip()]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def require_columns(frame: pd.DataFrame, required: list[str], label: str) -> None:
    missing = [column for column in required if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} missing required column(s): {', '.join(missing)}")


def read_dataset(record: dict[str, str]) -> pd.DataFrame:
    path = Path(record["input_path"])
    if not path.exists():
        raise FileNotFoundError(f"Missing configured input: {path}")
    if record["input_format"] == "csv":
        return pd.read_csv(path, dtype={"gene_id": str})
    if record["input_format"] == "xlsx":
        return pd.read_excel(path, sheet_name=record["sheet_name"])
    raise ValueError(f"Unsupported input_format: {record['input_format']}")


def add_provenance(frame: pd.DataFrame, record: dict[str, str]) -> pd.DataFrame:
    source_rows = range(2, len(frame) + 2)
    prefix = pd.DataFrame(
        {
            "row_id": [
                f"{record['dataset_id']}_{index:06d}"
                for index in range(1, len(frame) + 1)
            ],
            "dataset_id": record["dataset_id"],
            "assay": record["assay"],
            "cell_line": record["cell_line"],
            "cell_model": record["cell_model"],
            "source_file": record["input_path"],
            "source_sheet": record["sheet_name"],
            "source_row_number": list(source_rows),
        }
    )
    return pd.concat([prefix, frame.reset_index(drop=True)], axis=1)


def transcript_sample_metadata(record: dict[str, str], columns: list[str]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    pattern = re.compile(r"^N(?P<replicate>[123])_(?P<condition>CTL|Ab42)$")
    for order, column in enumerate(columns, start=1):
        match = pattern.fullmatch(column)
        if match is None:
            raise ValueError(f"Unexpected transcriptomics sample column: {column}")
        condition = "control" if match.group("condition") == "CTL" else "abeta1_42"
        rows.append(
            {
                "dataset_id": record["dataset_id"],
                "assay": record["assay"],
                "cell_line": record["cell_line"],
                "column_order": order,
                "source_column": column,
                "condition": condition,
                "paired_replicate": match.group("replicate"),
                "metadata_status": "explicit_in_source_column",
                "notes": "",
            }
        )
    return rows


def proteomics_sample_metadata(record: dict[str, str], columns: list[str]) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    for order, column in enumerate(columns, start=1):
        raw_name = Path(str(column).replace("\\", "/")).name
        rows.append(
            {
                "dataset_id": record["dataset_id"],
                "assay": record["assay"],
                "cell_line": record["cell_line"],
                "column_order": order,
                "source_column": column,
                "condition": "",
                "paired_replicate": "",
                "metadata_status": "requires_facility_or_manuscript_confirmation",
                "notes": f"Instrument file {raw_name}; column order is not interpreted as condition.",
            }
        )
    return rows


def transcript_format_audit(csv_path: Path, csv_frame: pd.DataFrame) -> dict[str, Any]:
    xlsx_path = csv_path.with_suffix(".xlsx")
    if not xlsx_path.exists():
        return {
            "csv_path": str(csv_path),
            "xlsx_path": str(xlsx_path),
            "csv_rows": len(csv_frame),
            "xlsx_rows": "",
            "same_columns": False,
            "same_shape": False,
            "same_values": False,
            "status": "missing_xlsx_duplicate",
        }
    xlsx_frame = pd.read_excel(xlsx_path, dtype={"gene_id": str})
    same_columns = list(csv_frame.columns) == list(xlsx_frame.columns)
    same_shape = csv_frame.shape == xlsx_frame.shape
    same_values = same_shape and csv_frame.fillna("<NA>").astype(str).equals(
        xlsx_frame.fillna("<NA>").astype(str)
    )
    return {
        "csv_path": str(csv_path),
        "xlsx_path": str(xlsx_path),
        "csv_rows": len(csv_frame),
        "xlsx_rows": len(xlsx_frame),
        "same_columns": same_columns,
        "same_shape": same_shape,
        "same_values": same_values,
        "status": "equivalent" if same_values else "difference_requires_review",
    }


def proteomics_identifier_records(canonical: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    identifiers: list[dict[str, Any]] = []
    tokens: list[dict[str, Any]] = []
    for row in canonical.to_dict("records"):
        accessions = split_semicolon(row["Protein.Group"])
        genes = split_semicolon(row["Genes"])
        is_contaminant = any(accession.startswith("CON_") for accession in accessions)
        reasons: list[str] = []
        if len(accessions) > 1:
            reasons.append("multi_accession_group")
        if len(genes) > 1:
            reasons.append("multi_gene_group")
        if is_contaminant:
            reasons.append("contaminant_protein_group")
        identifiers.append(
            {
                **row,
                "regulation": row["dataset_id"],
                "original_excel_row_number": row["source_row_number"],
                "accession_tokens": ";".join(accessions),
                "first_accession_in_group": accessions[0] if accessions else "",
                "raw_gene_tokens": ";".join(genes),
                "n_accession_tokens": len(accessions),
                "n_raw_gene_tokens": len(genes),
                "is_multi_accession_group": len(accessions) > 1,
                "is_multi_gene_group": len(genes) > 1,
                "is_contaminant_protein_group": is_contaminant,
                "identifier_needs_review": bool(reasons),
                "identifier_review_reasons": ";".join(reasons),
            }
        )
        for order, accession in enumerate(accessions, start=1):
            tokens.append(
                {
                    "row_id": row["row_id"],
                    "regulation": row["dataset_id"],
                    "source_sheet": row["source_sheet"],
                    "original_excel_row_number": row["source_row_number"],
                    "token_type": "protein_group_accession",
                    "token_order": order,
                    "token_value": accession,
                }
            )
    return pd.DataFrame(identifiers), pd.DataFrame(tokens)


def hmc3_sheet_audit(path: Path) -> dict[str, Any]:
    statistics = pd.read_excel(path, sheet_name="Statistics")
    hoja1 = pd.read_excel(path, sheet_name="Hoja1")
    statistics_keys = set(statistics["Protein.Group"].dropna().astype(str))
    hoja1_keys = set(hoja1["Protein.Group"].dropna().astype(str))
    extra = statistics_keys - hoja1_keys
    missing = hoja1_keys - statistics_keys
    return {
        "workbook": str(path),
        "statistics_rows": len(statistics),
        "hoja1_rows": len(hoja1),
        "shared_protein_groups": len(statistics_keys & hoja1_keys),
        "statistics_only_groups": len(extra),
        "hoja1_only_groups": len(missing),
        "statistics_only_all_contaminants": bool(extra)
        and all(value.startswith("CON_") for value in extra),
        "canonical_sheet": "Hoja1",
        "status": (
            "resolved_statistics_adds_only_contaminants"
            if extra and not missing and all(value.startswith("CON_") for value in extra)
            else "requires_review"
        ),
    }


def run(args: argparse.Namespace) -> None:
    config = pd.read_csv(args.config, sep="\t", dtype=str, keep_default_na=False)
    missing_config = sorted(REQUIRED_CONFIG_COLUMNS - set(config.columns))
    if missing_config:
        raise ValueError("Dataset config missing column(s): " + ", ".join(missing_config))
    if config["dataset_id"].duplicated().any():
        raise ValueError("Dataset config contains duplicate dataset_id values")

    canonical_dir = args.interim_dir / "canonical"
    canonical_dir.mkdir(parents=True, exist_ok=True)
    args.metadata_dir.mkdir(parents=True, exist_ok=True)
    args.qc_dir.mkdir(parents=True, exist_ok=True)

    manifest: list[dict[str, Any]] = []
    sample_metadata: list[dict[str, Any]] = []
    transcript_audits: list[dict[str, Any]] = []
    dataset_qc: list[dict[str, Any]] = []
    proteomics_frames: list[pd.DataFrame] = []

    for record in config.to_dict("records"):
        path = Path(record["input_path"])
        frame = read_dataset(record)
        if record["assay"] == "transcriptomics":
            require_columns(frame, TRANSCRIPT_REQUIRED, record["dataset_id"])
            sample_columns = TRANSCRIPT_REQUIRED[1:]
            non_numeric = frame[sample_columns].apply(pd.to_numeric, errors="coerce").isna().sum().sum()
            if non_numeric:
                raise ValueError(f"{record['dataset_id']} contains non-numeric/missing counts")
            qc = {
                "dataset_id": record["dataset_id"],
                "rows": len(frame),
                "duplicate_primary_ids": int(frame["gene_id"].duplicated().sum()),
                "invalid_primary_ids": int((~frame["gene_id"].str.fullmatch(r"ENSG[0-9]+(?:\.[0-9]+)?", na=False)).sum()),
                "all_six_measurements_missing": 0,
                "all_six_measurements_zero": int((frame[sample_columns].sum(axis=1) == 0).sum()),
                "multi_accession_rows": 0,
                "multi_gene_rows": 0,
                "contaminant_rows": 0,
            }
            transcript_audits.append(transcript_format_audit(path, frame))
            sample_metadata.extend(transcript_sample_metadata(record, sample_columns))
        elif record["assay"] == "secretome":
            require_columns(frame, PROTEOMICS_REQUIRED, record["dataset_id"])
            sample_columns = list(frame.columns[len(PROTEOMICS_REQUIRED) :])
            if len(sample_columns) != 6:
                raise ValueError(f"{record['dataset_id']} expected six intensity columns")
            groups = frame["Protein.Group"].fillna("").astype(str)
            genes = frame["Genes"].fillna("").astype(str)
            qc = {
                "dataset_id": record["dataset_id"],
                "rows": len(frame),
                "duplicate_primary_ids": int(groups.duplicated().sum()),
                "invalid_primary_ids": int((groups.str.strip() == "").sum()),
                "all_six_measurements_missing": int(frame[sample_columns].isna().all(axis=1).sum()),
                "all_six_measurements_zero": int((frame[sample_columns].fillna(0).sum(axis=1) == 0).sum()),
                "multi_accession_rows": int(groups.str.contains(";", regex=False).sum()),
                "multi_gene_rows": int(genes.str.contains(";", regex=False).sum()),
                "contaminant_rows": int(groups.map(lambda value: any(token.startswith("CON_") for token in split_semicolon(value))).sum()),
            }
            sample_metadata.extend(proteomics_sample_metadata(record, sample_columns))
        else:
            raise ValueError(f"Unsupported assay: {record['assay']}")

        canonical = add_provenance(frame, record)
        if canonical["row_id"].duplicated().any() or len(canonical) != len(frame):
            raise AssertionError(f"Row preservation failed for {record['dataset_id']}")
        canonical.to_csv(canonical_dir / f"{record['dataset_id']}.tsv", sep="\t", index=False)
        if record["assay"] == "secretome":
            proteomics_frames.append(canonical)

        manifest.append(
            {
                **record,
                "sha256": sha256(path),
                "bytes": path.stat().st_size,
                "rows": len(frame),
                "columns": len(frame.columns),
                "canonical_tsv": str(canonical_dir / f"{record['dataset_id']}.tsv"),
            }
        )
        dataset_qc.append(qc)

    proteomics = pd.concat(proteomics_frames, ignore_index=True)
    identifiers, tokens = proteomics_identifier_records(proteomics)
    identifiers.to_csv(args.interim_dir / "proteomics_identifiers_local.tsv", sep="\t", index=False)
    tokens.to_csv(args.interim_dir / "proteomics_identifier_tokens_long.tsv", sep="\t", index=False)

    pd.DataFrame(manifest).to_csv(args.metadata_dir / "input_manifest.tsv", sep="\t", index=False)
    pd.DataFrame(sample_metadata).to_csv(
        args.metadata_dir / "sample_columns_review.tsv", sep="\t", index=False
    )
    pd.DataFrame(transcript_audits).to_csv(
        args.qc_dir / "transcriptomics_csv_xlsx_equivalence.tsv", sep="\t", index=False
    )
    pd.DataFrame(dataset_qc).to_csv(args.qc_dir / "canonical_input_qc.tsv", sep="\t", index=False)
    hmc3_path = Path(
        config.loc[config["dataset_id"] == "secretome_HMC3", "input_path"].iloc[0]
    )
    pd.DataFrame([hmc3_sheet_audit(hmc3_path)]).to_csv(
        args.qc_dir / "hmc3_sheet_selection_audit.tsv", sep="\t", index=False
    )

    if any(row["duplicate_primary_ids"] for row in dataset_qc):
        raise AssertionError("Canonical input contains duplicated primary identifiers")
    if any(row["invalid_primary_ids"] for row in dataset_qc):
        raise AssertionError("Canonical input contains missing/invalid primary identifiers")
    if not all(row["status"] == "equivalent" for row in transcript_audits):
        raise AssertionError("Transcriptomics CSV/XLSX equivalence check failed")


if __name__ == "__main__":
    run(parse_args())
