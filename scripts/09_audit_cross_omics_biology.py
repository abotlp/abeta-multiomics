#!/usr/bin/env python3
"""Audit Aβ-specific biological edge cases without changing historical decisions."""

from __future__ import annotations

import argparse
import re
from pathlib import Path

import pandas as pd


DATASETS = (
    "transcriptomics_HA",
    "transcriptomics_HMC3",
    "transcriptomics_SHSY5Y",
    "secretome_HA",
    "secretome_HMC3",
    "secretome_SHSY5Y",
)
FEEDBACK_GENES = {"TP53", "POLB", "ABCB1", "MSH2"}
STRESS_PATTERN = re.compile(
    r"dna damage|dna repair|mismatch repair|base[- ]excision|translesion|"
    r"replication fork|senescence|stress",
    flags=re.IGNORECASE,
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    return parser.parse_args()


def join_unique(values: pd.Series) -> str:
    tokens: set[str] = set()
    for value in values.fillna("").astype(str):
        tokens.update(token.strip() for token in value.split(";") if token.strip())
    return ";".join(sorted(tokens))


def load_annotated(results_dir: Path) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    for dataset_id in DATASETS:
        path = results_dir / "annotated" / f"{dataset_id}_cell_cycle_annotated.tsv"
        if not path.exists():
            raise FileNotFoundError(f"Missing annotated dataset: {path}")
        frames.append(pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False))
    combined = pd.concat(frames, ignore_index=True, sort=False).fillna("")
    if combined["row_id"].duplicated().any():
        raise AssertionError("Annotated row IDs are not unique")
    return combined


def exact_single_identifier(value: str) -> str:
    tokens = [token.strip() for token in str(value).split(";") if token.strip()]
    return tokens[0] if len(tokens) == 1 else ""


def add_common_gene_identity(frame: pd.DataFrame) -> pd.DataFrame:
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
    result["review_gene_symbol"] = result["external_gene_name"].where(
        result["external_gene_name"].ne(""), result["Genes"]
    )
    return result


def targeted_review_rows(frame: pd.DataFrame) -> pd.DataFrame:
    dna_replication_only = frame["cell_cycle_strict_axes"].eq("dna_replication")
    stress_context = frame["cell_cycle_matched_term_names"].map(
        lambda value: bool(STRESS_PATTERN.search(value))
    )
    feedback_example = frame["review_gene_symbol"].isin(FEEDBACK_GENES)
    selected = frame.loc[
        frame["abeta_biological_review"].fillna("").astype(str).str.lower().isin(
            {"true", "1", "yes", "y"}
        )
    ].copy()
    selected["review_reason_dna_replication_only"] = dna_replication_only.loc[
        selected.index
    ].to_numpy()
    selected["review_reason_explicit_stress_or_repair_term"] = stress_context.loc[
        selected.index
    ].to_numpy()
    selected["review_reason_feedback_example"] = feedback_example.loc[
        selected.index
    ].to_numpy()
    selected["audit_disposition"] = "retained_for_abeta_biological_review"
    return selected


def gene_review_table(rows: pd.DataFrame) -> pd.DataFrame:
    group_columns = ["reconciliation_ensembl_gene_id", "review_gene_symbol"]
    grouped = rows.groupby(group_columns, sort=True, dropna=False)
    result = grouped.agg(
        excluded_row_occurrences=("row_id", "size"),
        dataset_ids=("dataset_id", join_unique),
        assays=("assay", join_unique),
        cell_lines=("cell_line", join_unique),
        strict_axes=("cell_cycle_strict_axes", join_unique),
        matched_term_ids=("cell_cycle_matched_term_ids", join_unique),
        matched_term_names=("cell_cycle_matched_term_names", join_unique),
        dna_replication_only_occurrences=(
            "review_reason_dna_replication_only",
            "sum",
        ),
        explicit_stress_or_repair_occurrences=(
            "review_reason_explicit_stress_or_repair_term",
            "sum",
        ),
        feedback_example_occurrences=("review_reason_feedback_example", "sum"),
        historical_decisions=("historical_filter_decision", join_unique),
        final_decisions=("filter_decision", join_unique),
    ).reset_index()
    result["recommended_next_step"] = "retain_in_primary_table_with_review_flag"
    result["manual_final_decision"] = ""
    result["manual_notes"] = ""
    return result


def cross_omics_audit(frame: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    comparable = frame.loc[frame["reconciliation_ensembl_gene_id"].ne("")].copy()
    comparable["binary_filter_decision"] = comparable["filter_decision"].map(
        lambda value: "excluded" if value == "exclude_strict_cell_cycle" else "not_excluded"
    )
    keys = ["cell_line", "reconciliation_ensembl_gene_id"]
    decisions = (
        comparable.groupby(keys + ["assay"], sort=True)["binary_filter_decision"]
        .agg(lambda values: ";".join(sorted(set(values))))
        .unstack("assay")
    )
    row_counts = comparable.groupby(keys + ["assay"], sort=True).size().unstack("assay")
    symbols = comparable.groupby(keys, sort=True)["review_gene_symbol"].agg(join_unique)
    common_index = decisions.dropna(subset=["transcriptomics", "secretome"]).index
    audit = pd.DataFrame(index=common_index).reset_index()
    audit = audit.rename(columns={"reconciliation_ensembl_gene_id": "ensembl_gene_id"})
    audit["gene_symbols"] = symbols.loc[common_index].to_numpy()
    audit["transcriptomics_decisions"] = decisions.loc[
        common_index, "transcriptomics"
    ].to_numpy()
    audit["secretome_decisions"] = decisions.loc[common_index, "secretome"].to_numpy()
    audit["decision_discordant"] = audit["transcriptomics_decisions"].ne(
        audit["secretome_decisions"]
    )
    audit["transcriptomics_rows"] = row_counts.loc[
        common_index, "transcriptomics"
    ].astype(int).to_numpy()
    audit["secretome_rows"] = row_counts.loc[common_index, "secretome"].astype(int).to_numpy()
    discordant = audit.loc[audit["decision_discordant"]].copy()
    summary = (
        audit.groupby("cell_line", sort=True)
        .agg(
            comparable_gene_cell_pairs=("ensembl_gene_id", "size"),
            discordant_gene_cell_pairs=("decision_discordant", "sum"),
        )
        .reset_index()
    )
    summary["discordance_percent"] = (
        100 * summary["discordant_gene_cell_pairs"] / summary["comparable_gene_cell_pairs"]
    ).round(3)
    return discordant, summary


def run(args: argparse.Namespace) -> None:
    annotated = add_common_gene_identity(load_annotated(args.results_dir))
    row_review = targeted_review_rows(annotated)
    gene_review = gene_review_table(row_review)
    discordant, discordance_summary = cross_omics_audit(annotated)

    review_dir = args.results_dir / "review"
    review_dir.mkdir(parents=True, exist_ok=True)
    row_review.to_csv(
        review_dir / "targeted_excluded_stress_context_review.tsv", sep="\t", index=False
    )
    gene_review.to_csv(
        review_dir / "targeted_excluded_gene_review.tsv", sep="\t", index=False
    )
    discordant.to_csv(
        review_dir / "cross_omics_decision_discordance.tsv", sep="\t", index=False
    )

    feedback = gene_review.loc[gene_review["review_gene_symbol"].isin(FEEDBACK_GENES)].copy()
    overview = pd.DataFrame(
        [
            {
                "metric": "historical_classifier_preserved",
                "value": "yes; original decisions remain in historical_filter_decision",
            },
            {"metric": "abeta_review_rows_retained", "value": len(row_review)},
            {"metric": "abeta_review_unique_genes", "value": len(gene_review)},
            {"metric": "feedback_examples_present", "value": len(feedback)},
            {
                "metric": "discordance_definition",
                "value": "binary historical decision: excluded versus not excluded",
            },
            {
                "metric": "interpretation",
                "value": (
                    "These rows were retained for review by the Aβ-specific conservative "
                    "layer. The original historical decision remains visible for audit."
                ),
            },
        ]
    )
    workbook = review_dir / "ABeta_2025_5uM_24h_targeted_biological_audit.xlsx"
    with pd.ExcelWriter(workbook, engine="openpyxl") as writer:
        overview.to_excel(writer, sheet_name="summary", index=False)
        discordance_summary.to_excel(writer, sheet_name="discordance_summary", index=False)
        gene_review.to_excel(writer, sheet_name="gene_review", index=False)
        row_review.to_excel(writer, sheet_name="row_review", index=False)
        discordant.to_excel(writer, sheet_name="cross_omics_discordance", index=False)
        feedback.to_excel(writer, sheet_name="feedback_examples", index=False)
    print(workbook)


if __name__ == "__main__":
    run(parse_args())
