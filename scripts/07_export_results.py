#!/usr/bin/env python3
"""Export non-destructive annotated, filtered, exclusion, and review deliverables."""

from __future__ import annotations

import argparse
import hashlib
import re
from pathlib import Path
from typing import Any

import pandas as pd


STRICT = "strict_cell_cycle_candidate"
NON = "non_cell_cycle_candidate"
BROAD = "broad_cell_cycle_or_proliferation_review"
AMBIGUOUS = "ambiguous_multi_accession_review"
CONTAMINANT = "contaminant_review"
STRESS_PATTERN = re.compile(
    r"dna damage|dna repair|mismatch repair|base[- ]excision|translesion|"
    r"replication fork|senescence|stress",
    flags=re.IGNORECASE,
)
CLEAR_DIVISION_AXES = {
    "cell_division",
    "chromosome_segregation",
    "cytokinesis",
    "mitotic_spindle",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--annotated",
        type=Path,
        default=Path("data/interim/cell_cycle/all_rows_cell_cycle_annotated.tsv"),
    )
    parser.add_argument(
        "--manifest", type=Path, default=Path("metadata/input_manifest.tsv")
    )
    parser.add_argument(
        "--context-review",
        type=Path,
        default=Path(
            "results/qc/cell_cycle/final_cell_cycle_descendant_review_remaining.tsv"
        ),
    )
    parser.add_argument(
        "--sample-metadata",
        type=Path,
        default=Path("metadata/sample_columns_review.tsv"),
    )
    parser.add_argument(
        "--manual-gene-review",
        type=Path,
        default=Path("config/abeta_manual_gene_review.tsv"),
    )
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def exact_single_identifier(value: Any) -> str:
    tokens = [token.strip() for token in str(value or "").split(";") if token.strip()]
    return tokens[0] if len(tokens) == 1 else ""


def append_reconciliation_identity(frame: pd.DataFrame) -> pd.DataFrame:
    result = frame.copy()
    result["reconciliation_ensembl_gene_id"] = ""
    transcript = result["assay"].eq("transcriptomics")
    result.loc[transcript, "reconciliation_ensembl_gene_id"] = result.loc[
        transcript, "ensembl_gene_id"
    ].map(exact_single_identifier)
    secretome = result["assay"].eq("secretome")
    result.loc[secretome, "reconciliation_ensembl_gene_id"] = result.loc[
        secretome, "common_transcriptome_ensembl_gene_ids"
    ].map(exact_single_identifier)
    return result


def axes_include_clear_division(value: Any) -> bool:
    axes = {token.strip() for token in str(value or "").split(";") if token.strip()}
    return bool(axes & CLEAR_DIVISION_AXES)


def apply_abeta_review_and_gene_consensus(
    annotated: pd.DataFrame, manual_review_path: Path
) -> tuple[pd.DataFrame, set[str]]:
    if not manual_review_path.exists():
        raise FileNotFoundError(f"Missing manual gene-review config: {manual_review_path}")
    manual = pd.read_csv(
        manual_review_path, sep="\t", dtype=str, keep_default_na=False
    )
    required = {"ensembl_gene_id", "gene_symbol", "review_reason", "reference"}
    missing = sorted(required - set(manual.columns))
    if missing:
        raise ValueError("Manual gene-review config missing columns: " + ", ".join(missing))
    if manual["ensembl_gene_id"].duplicated().any():
        raise ValueError("Manual gene-review config contains duplicated Ensembl IDs")

    result = append_reconciliation_identity(annotated)
    result["historical_filter_decision"] = result["filter_decision"]
    result["historical_filter_decision_reason"] = result["filter_decision_reason"]
    result["abeta_biological_review"] = False
    result["abeta_biological_review_reason"] = ""
    result["gene_consensus_changed_decision"] = False

    comparable = result["reconciliation_ensembl_gene_id"].ne("")
    working = result.loc[comparable].copy()
    working["has_stress_context"] = working["cell_cycle_matched_term_names"].map(
        lambda value: bool(STRESS_PATTERN.search(str(value)))
    )
    working["has_clear_division_axis"] = working["cell_cycle_strict_axes"].map(
        axes_include_clear_division
    )
    gene_evidence = working.groupby("reconciliation_ensembl_gene_id", sort=True).agg(
        has_historical_exclusion=(
            "historical_filter_decision",
            lambda values: values.eq("exclude_strict_cell_cycle").any(),
        ),
        has_stress_context=("has_stress_context", "any"),
        has_clear_division_axis=("has_clear_division_axis", "any"),
    )
    automatic_review_ids = set(
        gene_evidence.index[
            gene_evidence["has_historical_exclusion"]
            & gene_evidence["has_stress_context"]
            & ~gene_evidence["has_clear_division_axis"]
        ]
    )
    manual_review_ids = set(manual["ensembl_gene_id"])
    review_gene_ids = automatic_review_ids | manual_review_ids

    abeta_review = result["reconciliation_ensembl_gene_id"].isin(review_gene_ids)
    result.loc[abeta_review, "abeta_biological_review"] = True
    result.loc[abeta_review, "abeta_biological_review_reason"] = (
        "stress_or_dna_repair_context_without_independent_clear_division_axis"
    )
    manual_mask = result["reconciliation_ensembl_gene_id"].isin(manual_review_ids)
    result.loc[manual_mask, "abeta_biological_review_reason"] = (
        "manual_review_config_for_documented_stress_repair_or_transport_edge_case"
    )
    result.loc[abeta_review, "automatic_cell_cycle_exclusion"] = False
    result.loc[abeta_review, "filter_decision"] = "retain_for_review"
    result.loc[abeta_review, "filter_decision_reason"] = "abeta_biological_context_review"

    comparable = result["reconciliation_ensembl_gene_id"].ne("")
    gene_decisions: dict[str, str] = {}
    for gene_id, values in result.loc[comparable].groupby(
        "reconciliation_ensembl_gene_id", sort=True
    )["filter_decision"]:
        observed = set(values)
        if "exclude_strict_cell_cycle" in observed:
            gene_decisions[gene_id] = "exclude_strict_cell_cycle"
        elif "retain_for_review" in observed:
            gene_decisions[gene_id] = "retain_for_review"
        else:
            gene_decisions[gene_id] = "retain"
    consensus = result["reconciliation_ensembl_gene_id"].map(gene_decisions)
    changed = comparable & consensus.ne(result["filter_decision"])
    result.loc[changed, "gene_consensus_changed_decision"] = True
    result.loc[comparable, "filter_decision"] = consensus.loc[comparable]
    result.loc[comparable, "automatic_cell_cycle_exclusion"] = consensus.loc[
        comparable
    ].eq("exclude_strict_cell_cycle")
    consensus_excluded = changed & result["filter_decision"].eq("exclude_strict_cell_cycle")
    consensus_review = changed & result["filter_decision"].eq("retain_for_review")
    result.loc[consensus_excluded, "filter_decision_reason"] = (
        "gene_consensus_clear_cell_cycle_evidence_in_another_dataset"
    )
    result.loc[consensus_review, "filter_decision_reason"] = (
        "gene_consensus_review_evidence_in_another_dataset"
    )
    return result, review_gene_ids


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def truthy(series: pd.Series) -> pd.Series:
    return series.fillna("").astype(str).str.lower().isin({"true", "1", "yes", "y"})


def decision_columns(frame: pd.DataFrame) -> list[str]:
    common = [
        "row_id",
        "dataset_id",
        "assay",
        "cell_line",
        "cell_model",
        "source_file",
        "source_sheet",
        "source_row_number",
        "n_measurements_present",
        "measurement_qc_status",
    ]
    transcript_fields = [
        "gene_id",
        "ensembl_gene_id",
        "external_gene_name",
        "gene_biotype",
    ]
    protein_fields = [
        "Protein.Group",
        "Protein.Names",
        "Genes",
        "First.Protein.Description",
        "N.Sequences",
        "N.Proteotypic.Sequences",
        "ensembl_gene_ids",
        "n_ensembl_gene_ids",
        "ensembl_mapping_status",
        "ensembl_mapping_needs_review",
        "ensembl_unmapped_accessions",
        "common_transcriptome_ensembl_gene_ids",
        "n_common_transcriptome_ensembl_gene_ids",
        "common_transcriptome_mapping_status",
        "common_transcriptome_mapping_needs_review",
    ]
    decisions = [
        "automatic_cell_cycle_exclusion",
        "filter_decision",
        "filter_decision_reason",
        "historical_filter_decision",
        "historical_filter_decision_reason",
        "reconciliation_ensembl_gene_id",
        "abeta_biological_review",
        "abeta_biological_review_reason",
        "gene_consensus_changed_decision",
        "review_partition",
        "cell_cycle_category",
        "cell_cycle_has_strict_match",
        "cell_cycle_has_broad_match",
        "cell_cycle_has_review_only_match",
        "cell_cycle_strict_axes",
        "cell_cycle_broad_axes",
        "cell_cycle_review_axes",
        "cell_cycle_seed_term_ids",
        "cell_cycle_matched_term_ids",
        "cell_cycle_matched_term_names",
        "cell_cycle_match_types",
        "cell_cycle_needs_review",
        "cell_cycle_review_reasons",
    ]
    assay_values = [value for value in frame.get("assay", pd.Series(dtype=str)) if value]
    assay = assay_values[0] if assay_values else ""
    if assay == "transcriptomics":
        preferred = common + transcript_fields
        measurement_columns = [
            column
            for column in frame.columns
            if column.startswith("N") and ("_CTL" in column or "_Ab42" in column)
        ]
    elif assay == "secretome":
        preferred = common + protein_fields
        measurement_columns = []
        start = list(frame.columns).index("N.Proteotypic.Sequences") + 1
        for column in frame.columns[start:]:
            if column.startswith("Z:\\") and frame[column].fillna("").astype(str).ne("").any():
                measurement_columns.append(column)
    else:
        raise ValueError(f"Cannot choose workbook columns for assay {assay!r}")
    provenance_and_analysis = set(preferred + decisions)
    ordered = [column for column in preferred if column in frame.columns]
    ordered.extend(
        column
        for column in measurement_columns
        if column in frame.columns and column not in provenance_and_analysis
    )
    ordered.extend(column for column in decisions if column in frame.columns)
    return list(dict.fromkeys(ordered))


def write_workbook(
    path: Path,
    retained: pd.DataFrame,
    excluded: pd.DataFrame,
    borderline: pd.DataFrame,
    broad: pd.DataFrame,
    identifier_mapping: pd.DataFrame,
    contaminant: pd.DataFrame,
    abeta_biological_review: pd.DataFrame,
    consensus_review: pd.DataFrame,
    cross_omics_reconciled: pd.DataFrame,
    summary: pd.DataFrame,
) -> None:
    columns = decision_columns(retained)
    with pd.ExcelWriter(path, engine="openpyxl") as writer:
        summary.to_excel(writer, sheet_name="summary", index=False)
        retained.loc[:, columns].to_excel(writer, sheet_name="cell_cycle_filtered", index=False)
        excluded.loc[:, columns].to_excel(writer, sheet_name="excluded_cell_cycle", index=False)
        borderline.loc[:, columns].to_excel(
            writer, sheet_name="borderline_cell_cycle_review", index=False
        )
        broad.loc[:, columns].to_excel(
            writer, sheet_name="broad_annotations_kept", index=False
        )
        identifier_mapping.loc[:, columns].to_excel(
            writer, sheet_name="identifier_mapping_review", index=False
        )
        contaminant.loc[:, columns].to_excel(
            writer, sheet_name="contaminant_review", index=False
        )
        abeta_biological_review.loc[:, columns].to_excel(
            writer, sheet_name="abeta_context_review", index=False
        )
        consensus_review.loc[:, columns].to_excel(
            writer, sheet_name="consensus_review", index=False
        )
        cross_omics_reconciled.loc[:, columns].to_excel(
            writer, sheet_name="cross_omics_reconciled", index=False
        )


def append_measurement_qc(
    annotated: pd.DataFrame, sample_metadata: pd.DataFrame
) -> pd.DataFrame:
    result = annotated.copy()
    result["n_measurements_present"] = ""
    result["measurement_qc_status"] = ""
    for dataset_id, indices in result.groupby("dataset_id", sort=False).groups.items():
        sample_columns = sample_metadata.loc[
            sample_metadata["dataset_id"].eq(dataset_id), "source_column"
        ].tolist()
        if len(sample_columns) != 6 or any(column not in result.columns for column in sample_columns):
            raise ValueError(f"Expected six configured measurement columns for {dataset_id}")
        present = result.loc[indices, sample_columns].fillna("").astype(str).ne("").sum(axis=1)
        result.loc[indices, "n_measurements_present"] = present.astype(str)
        status = pd.Series("partial_measurements", index=present.index)
        status.loc[present.eq(0)] = "all_measurements_missing"
        status.loc[present.eq(6)] = "complete_measurements"
        result.loc[indices, "measurement_qc_status"] = status
    return result


def run(args: argparse.Namespace) -> None:
    if (
        not args.annotated.exists()
        or not args.manifest.exists()
        or not args.context_review.exists()
        or not args.sample_metadata.exists()
        or not args.manual_gene_review.exists()
    ):
        raise FileNotFoundError(
            "Missing annotated table, input manifest, context-review table, or sample metadata"
        )
    annotated = pd.read_csv(args.annotated, sep="\t", dtype=str, keep_default_na=False)
    manifest = pd.read_csv(args.manifest, sep="\t", dtype=str, keep_default_na=False)
    sample_metadata = pd.read_csv(
        args.sample_metadata, sep="\t", dtype=str, keep_default_na=False
    )
    annotated = append_measurement_qc(annotated, sample_metadata)
    required = {"row_id", "dataset_id", "assay", "cell_cycle_category", "cell_cycle_needs_review"}
    missing = sorted(required - set(annotated.columns))
    if missing:
        raise ValueError("Annotated table missing columns: " + ", ".join(missing))
    if annotated["row_id"].duplicated().any():
        raise AssertionError("Annotated table has duplicated row IDs")

    context_review = pd.read_csv(
        args.context_review, sep="\t", dtype=str, keep_default_na=False
    )
    if "row_id" not in context_review.columns or context_review["row_id"].duplicated().any():
        raise ValueError("Context-review table must contain unique row_id values")
    context_ids = set(context_review["row_id"])
    strict_category = annotated["cell_cycle_category"].eq(STRICT)
    context_only_strict = strict_category & annotated["row_id"].isin(context_ids)
    automatic_exclusion = strict_category & ~context_only_strict
    review_mask = context_only_strict | ((~strict_category) & (
        truthy(annotated["cell_cycle_needs_review"])
        | ~annotated["cell_cycle_category"].eq(NON)
    ))
    annotated["automatic_cell_cycle_exclusion"] = automatic_exclusion
    annotated["filter_decision"] = "retain"
    annotated["filter_decision_reason"] = "no_strict_cell_cycle_evidence"
    annotated.loc[review_mask, "filter_decision"] = "retain_for_review"
    annotated.loc[review_mask, "filter_decision_reason"] = "broad_ambiguous_or_context_only_evidence"
    annotated.loc[context_only_strict, "filter_decision_reason"] = (
        "strict_only_via_replication_fork_meiotic_or_developmental_context"
    )
    annotated.loc[automatic_exclusion, "filter_decision"] = "exclude_strict_cell_cycle"
    annotated.loc[automatic_exclusion, "filter_decision_reason"] = (
        "direct_or_independently_supported_strict_cell_cycle_evidence"
    )
    annotated, review_gene_ids = apply_abeta_review_and_gene_consensus(
        annotated, args.manual_gene_review
    )

    annotated["review_partition"] = ""
    is_review = annotated["filter_decision"].eq("retain_for_review")
    abeta_partition = is_review & truthy(annotated["abeta_biological_review"])
    annotated.loc[abeta_partition, "review_partition"] = "abeta_context_review"
    consensus_partition = (
        is_review
        & annotated["review_partition"].eq("")
        & truthy(annotated["gene_consensus_changed_decision"])
    )
    annotated.loc[consensus_partition, "review_partition"] = "cross_omics_consensus_review"
    borderline_partition = (
        is_review
        & annotated["review_partition"].eq("")
        & annotated["row_id"].isin(context_ids)
    )
    annotated.loc[borderline_partition, "review_partition"] = "borderline_cell_cycle_review"
    broad_partition = (
        is_review
        & annotated["review_partition"].eq("")
        & annotated["cell_cycle_category"].eq(BROAD)
    )
    annotated.loc[broad_partition, "review_partition"] = "broad_annotations_kept"
    contaminant_partition = (
        is_review
        & annotated["review_partition"].eq("")
        & annotated["cell_cycle_category"].eq(CONTAMINANT)
    )
    annotated.loc[contaminant_partition, "review_partition"] = "contaminant_review"
    annotated.loc[
        is_review & annotated["review_partition"].eq(""), "review_partition"
    ] = "identifier_mapping_review"

    directories = {
        "annotated": args.results_dir / "annotated",
        "filtered": args.results_dir / "filtered",
        "excluded": args.results_dir / "excluded_cell_cycle",
        "review": args.results_dir / "review",
        "deliverables": args.results_dir / "deliverables",
        "qc": args.results_dir / "qc",
    }
    for directory in directories.values():
        directory.mkdir(parents=True, exist_ok=True)

    summary_rows: list[dict[str, Any]] = []
    validation_rows: list[dict[str, Any]] = []
    for dataset_id, group in annotated.groupby("dataset_id", sort=True):
        group = group.copy()
        excluded = group.loc[group["filter_decision"] == "exclude_strict_cell_cycle"].copy()
        retained = group.loc[group["filter_decision"] != "exclude_strict_cell_cycle"].copy()
        review = group.loc[group["filter_decision"] == "retain_for_review"].copy()
        borderline = group.loc[
            group["review_partition"].eq("borderline_cell_cycle_review")
        ].copy()
        broad = group.loc[group["review_partition"].eq("broad_annotations_kept")].copy()
        identifier_mapping = group.loc[
            group["review_partition"].eq("identifier_mapping_review")
        ].copy()
        contaminant = group.loc[
            group["review_partition"].eq("contaminant_review")
        ].copy()
        abeta_biological_review = group.loc[
            group["review_partition"].eq("abeta_context_review")
        ].copy()
        consensus_review = group.loc[
            group["review_partition"].eq("cross_omics_consensus_review")
        ].copy()
        cross_omics_reconciled = group.loc[
            truthy(group["gene_consensus_changed_decision"])
        ].copy()

        review_partitions = pd.concat(
            [
                borderline,
                broad,
                identifier_mapping,
                contaminant,
                abeta_biological_review,
                consensus_review,
            ],
            ignore_index=True,
            sort=False,
        )
        if review_partitions["row_id"].duplicated().any():
            raise AssertionError(f"Review partitions overlap for {dataset_id}")
        if set(review_partitions["row_id"]) != set(review["row_id"]):
            raise AssertionError(f"Review partitions are incomplete for {dataset_id}")

        group.to_csv(
            directories["annotated"] / f"{dataset_id}_cell_cycle_annotated.tsv",
            sep="\t",
            index=False,
        )
        retained.to_csv(
            directories["filtered"] / f"{dataset_id}_cell_cycle_filtered.tsv",
            sep="\t",
            index=False,
        )
        excluded.to_csv(
            directories["excluded"] / f"{dataset_id}_strict_cell_cycle_excluded.tsv",
            sep="\t",
            index=False,
        )
        old_review_path = directories["review"] / f"{dataset_id}_retained_for_review.tsv"
        old_review_path.unlink(missing_ok=True)
        review.to_csv(
            directories["review"] / f"{dataset_id}_all_review_flags.tsv",
            sep="\t",
            index=False,
        )
        for label, frame in (
            ("borderline_cell_cycle_review", borderline),
            ("broad_annotations_kept", broad),
            ("identifier_mapping_review", identifier_mapping),
            ("contaminant_review", contaminant),
            ("abeta_context_review", abeta_biological_review),
            ("cross_omics_consensus_review", consensus_review),
            ("cross_omics_reconciled", cross_omics_reconciled),
        ):
            frame.to_csv(
                directories["review"] / f"{dataset_id}_{label}.tsv",
                sep="\t",
                index=False,
            )

        counts = group["cell_cycle_category"].value_counts().to_dict()
        dataset_summary = pd.DataFrame(
            [
                {"metric": "input_rows", "value": len(group)},
                {"metric": "retained_rows", "value": len(retained)},
                {"metric": "strict_excluded_rows", "value": len(excluded)},
                {"metric": "borderline_cell_cycle_review_rows", "value": len(borderline)},
                {"metric": "broad_annotations_kept_rows", "value": len(broad)},
                {
                    "metric": "identifier_mapping_review_rows",
                    "value": len(identifier_mapping),
                },
                {"metric": "contaminant_review_rows", "value": len(contaminant)},
                {
                    "metric": "abeta_context_review_rows",
                    "value": len(abeta_biological_review),
                },
                {
                    "metric": "cross_omics_consensus_review_rows",
                    "value": len(consensus_review),
                },
                {
                    "metric": "cross_omics_reconciled_rows",
                    "value": len(cross_omics_reconciled),
                },
                {"metric": "all_review_flag_rows", "value": len(review)},
                {
                    "metric": "all_measurements_missing_rows",
                    "value": int(group["measurement_qc_status"].eq("all_measurements_missing").sum()),
                },
            ]
            + [
                {"metric": f"category__{category}", "value": count}
                for category, count in sorted(counts.items())
            ]
        )
        write_workbook(
            directories["deliverables"] / f"{dataset_id}_manuscript_cell_cycle_curated.xlsx",
            retained,
            excluded,
            borderline,
            broad,
            identifier_mapping,
            contaminant,
            abeta_biological_review,
            consensus_review,
            cross_omics_reconciled,
            dataset_summary,
        )
        summary_rows.extend(
            {"dataset_id": dataset_id, **row}
            for row in dataset_summary.to_dict("records")
        )

        checks = {
            "row_partition": len(retained) + len(excluded) == len(group),
            "filtered_has_no_automatic_exclusion_rows": not truthy(
                retained["automatic_cell_cycle_exclusion"]
            ).any(),
            "excluded_rows_follow_final_automatic_decision": truthy(
                excluded["automatic_cell_cycle_exclusion"]
            ).all(),
            "review_sheets_partition_all_review_flags": set(
                review_partitions["row_id"]
            )
            == set(review["row_id"]),
            "annotated_row_ids_unique": not group["row_id"].duplicated().any(),
            "all_review_rows_have_one_partition": review["review_partition"].ne("").all(),
        }
        if group["assay"].iloc[0] == "secretome":
            checks["secretome_has_ensembl_mapping_columns"] = {
                "ensembl_gene_ids",
                "ensembl_mapping_status",
                "common_transcriptome_ensembl_gene_ids",
                "common_transcriptome_mapping_status",
            }.issubset(group.columns)
        for check, passed in checks.items():
            validation_rows.append(
                {
                    "scope": dataset_id,
                    "check": check,
                    "status": "PASS" if passed else "FAIL",
                    "details": "",
                }
            )

    for row in manifest.to_dict("records"):
        path = Path(row["input_path"])
        actual = sha256(path) if path.exists() else ""
        passed = bool(actual) and actual == row["sha256"]
        validation_rows.append(
            {
                "scope": row["dataset_id"],
                "check": "raw_input_checksum_unchanged",
                "status": "PASS" if passed else "FAIL",
                "details": actual,
            }
        )

    sample_review = Path("metadata/sample_columns_review.tsv")
    pending = 0
    if sample_review.exists():
        sample_frame = pd.read_csv(sample_review, sep="\t", dtype=str, keep_default_na=False)
        pending = int(
            sample_frame["metadata_status"].eq("requires_facility_or_manuscript_confirmation").sum()
        )
    validation_rows.append(
        {
            "scope": "proteomics_sample_metadata",
            "check": "control_treatment_mapping_confirmed",
            "status": "PASS" if pending == 0 else "PENDING",
            "details": f"{pending} intensity columns require condition/replicate confirmation",
        }
    )

    comparable = annotated.loc[annotated["reconciliation_ensembl_gene_id"].ne("")]
    binary_decisions = comparable.assign(
        binary_decision=comparable["filter_decision"].map(
            lambda value: "excluded" if value == "exclude_strict_cell_cycle" else "not_excluded"
        )
    )
    discordant_genes = (
        binary_decisions.groupby("reconciliation_ensembl_gene_id")["binary_decision"]
        .nunique()
        .gt(1)
        .sum()
    )
    validation_rows.append(
        {
            "scope": "cross_omics_gene_consensus",
            "check": "single_binary_decision_per_mapped_gene",
            "status": "PASS" if discordant_genes == 0 else "FAIL",
            "details": f"{discordant_genes} discordant mapped genes",
        }
    )
    validation_rows.append(
        {
            "scope": "abeta_biological_review",
            "check": "review_gene_set_nonempty",
            "status": "PASS" if review_gene_ids else "FAIL",
            "details": f"{len(review_gene_ids)} Ensembl genes retained for review",
        }
    )

    summary = pd.DataFrame(summary_rows)
    validation = pd.DataFrame(validation_rows)
    summary.to_csv(directories["qc"] / "final_export_summary.tsv", sep="\t", index=False)
    validation.to_csv(directories["qc"] / "final_validation.tsv", sep="\t", index=False)
    if validation["status"].eq("FAIL").any():
        raise AssertionError("Final validation contains failed checks")


if __name__ == "__main__":
    run(parse_args())
