#!/usr/bin/env python3
"""Build the reviewed Manuscript delivery bundle without modifying source matrices."""

from __future__ import annotations

import argparse
import hashlib
import shutil
import zipfile
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook
from openpyxl.formatting.rule import FormulaRule
from openpyxl.styles import Font, PatternFill
from openpyxl.worksheet.datavalidation import DataValidation


DATASETS = (
    "transcriptomics_HA",
    "transcriptomics_HMC3",
    "transcriptomics_SHSY5Y",
    "secretome_HA",
    "secretome_HMC3",
    "secretome_SHSY5Y",
)

CONTEXT_RATIONALES = {
    "replication_fork_stress_or_fidelity": (
        "Retain for manual review: replication-fork processing/arrest/reversal can "
        "represent Aβ-associated DNA damage or stress rather than cell proliferation."
    ),
    "meiotic_context": (
        "Retain for manual review: a meiotic annotation is not direct evidence of "
        "active mitotic proliferation in these somatic brain-cell models."
    ),
    "developmental_or_cell_type_specific_division": (
        "Retain for manual review: neuronal/glial development, polarity and stem-cell "
        "signalling can be relevant to cell identity or Aβ response without active division."
    ),
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results-dir", type=Path, default=Path("results"))
    parser.add_argument(
        "--context-review",
        type=Path,
        default=Path(
            "results/qc/cell_cycle/final_cell_cycle_descendant_review_remaining.tsv"
        ),
    )
    parser.add_argument(
        "--delivery-dir",
        type=Path,
        default=Path("results/deliverables/manuscript_2025_5uM_24h"),
    )
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def join_unique(values: pd.Series) -> str:
    result: set[str] = set()
    for value in values.fillna("").astype(str):
        result.update(item.strip() for item in value.split(";") if item.strip())
    return ";".join(sorted(result))


def rationale_for_contexts(contexts: str) -> str:
    return " ".join(
        CONTEXT_RATIONALES[context]
        for context in contexts.split(";")
        if context in CONTEXT_RATIONALES
    )


def annotated_review_rows(results_dir: Path, context: pd.DataFrame) -> pd.DataFrame:
    frames: list[pd.DataFrame] = []
    wanted = set(context["row_id"])
    for dataset_id in DATASETS:
        path = results_dir / "annotated" / f"{dataset_id}_cell_cycle_annotated.tsv"
        header = pd.read_csv(path, sep="\t", nrows=0).columns
        useful = [
            "row_id",
            "dataset_id",
            "assay",
            "cell_line",
            "gene_id",
            "ensembl_gene_id",
            "external_gene_name",
            "Protein.Group",
            "Genes",
            "common_transcriptome_ensembl_gene_ids",
            "filter_decision",
            "filter_decision_reason",
            "cell_cycle_category",
            "cell_cycle_strict_axes",
            "cell_cycle_review_reasons",
        ]
        usecols = [column for column in useful if column in header]
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False, usecols=usecols)
        frames.append(frame.loc[frame["row_id"].isin(wanted)].copy())
    annotated = pd.concat(frames, ignore_index=True, sort=False).fillna("")
    if len(annotated) != len(context) or set(annotated["row_id"]) != wanted:
        raise AssertionError("Borderline row IDs do not match the six annotated tables")

    context_fields = context[
        [
            "row_id",
            "strict_seed_term_ids",
            "observed_term_ids",
            "observed_term_names",
            "context_root_term_ids",
            "context_labels",
            "review_reason",
        ]
    ]
    merged = annotated.merge(context_fields, on="row_id", how="left", validate="one_to_one")
    merged["recommended_decision"] = "retain_for_manual_review"
    merged["scientific_rationale"] = merged["context_labels"].map(rationale_for_contexts)
    merged["manual_final_decision"] = ""
    merged["manual_notes"] = ""
    preferred = [
        "row_id",
        "dataset_id",
        "assay",
        "cell_line",
        "external_gene_name",
        "Genes",
        "gene_id",
        "ensembl_gene_id",
        "Protein.Group",
        "common_transcriptome_ensembl_gene_ids",
        "context_labels",
        "observed_term_ids",
        "observed_term_names",
        "strict_seed_term_ids",
        "cell_cycle_strict_axes",
        "recommended_decision",
        "scientific_rationale",
        "manual_final_decision",
        "manual_notes",
        "filter_decision",
        "filter_decision_reason",
        "cell_cycle_review_reasons",
        "review_reason",
    ]
    return merged[[column for column in preferred if column in merged.columns]]


def unique_gene_review(row_level: pd.DataFrame) -> pd.DataFrame:
    rows = row_level.copy()
    rows["gene_label"] = rows["external_gene_name"].where(
        rows["external_gene_name"].ne(""), rows["Genes"]
    )
    grouped = rows.groupby("gene_label", sort=True, dropna=False)
    unique = grouped.agg(
        occurrence_rows=("row_id", "size"),
        dataset_ids=("dataset_id", join_unique),
        assays=("assay", join_unique),
        cell_lines=("cell_line", join_unique),
        ensembl_gene_ids=("ensembl_gene_id", join_unique),
        proteomics_common_ensembl_ids=("common_transcriptome_ensembl_gene_ids", join_unique),
        protein_groups=("Protein.Group", join_unique),
        context_labels=("context_labels", join_unique),
        observed_term_ids=("observed_term_ids", join_unique),
        observed_term_names=("observed_term_names", join_unique),
    ).reset_index()
    unique["recommended_decision"] = "retain_for_manual_review"
    unique["scientific_rationale"] = unique["context_labels"].map(rationale_for_contexts)
    unique["manual_final_decision"] = ""
    unique["manual_notes"] = ""
    return unique


def summary_tables(row_level: pd.DataFrame, unique: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    overview = pd.DataFrame(
        [
            {"metric": "borderline_rows", "value": len(row_level)},
            {"metric": "unique_borderline_genes", "value": len(unique)},
            {"metric": "recommended_default", "value": "retain_for_manual_review"},
            {
                "metric": "reason",
                "value": (
                    "These annotations are contextual and may capture Aβ-related DNA stress, "
                    "repair, senescence, development or signalling rather than active proliferation."
                ),
            },
        ]
    )
    exploded = row_level.assign(
        context_label=row_level["context_labels"].str.split(";")
    ).explode("context_label")
    context_summary = (
        exploded.groupby("context_label", sort=True)
        .agg(
            row_occurrences=("row_id", "size"),
            unique_genes=("external_gene_name", lambda values: len({v for v in values if v})),
        )
        .reset_index()
    )
    context_summary["recommended_decision"] = "retain_for_manual_review"
    context_summary["scientific_rationale"] = context_summary["context_label"].map(
        CONTEXT_RATIONALES
    )
    return overview, context_summary


def style_workbook(path: Path) -> None:
    workbook = load_workbook(path)
    header_fill = PatternFill("solid", fgColor="1F4E78")
    header_font = Font(color="FFFFFF", bold=True)
    decision_fill = PatternFill("solid", fgColor="FFF2CC")
    for worksheet in workbook.worksheets:
        worksheet.freeze_panes = "A2"
        worksheet.auto_filter.ref = worksheet.dimensions
        for cell in worksheet[1]:
            cell.fill = header_fill
            cell.font = header_font
        for column_cells in worksheet.columns:
            values = [str(cell.value or "") for cell in list(column_cells)[:200]]
            width = min(max(max(map(len, values), default=0) + 2, 12), 55)
            worksheet.column_dimensions[column_cells[0].column_letter].width = width

    review = workbook["unique_gene_review"]
    headers = {cell.value: cell.column for cell in review[1]}
    decision_column = headers["manual_final_decision"]
    decision_letter = review.cell(1, decision_column).column_letter
    validation = DataValidation(
        type="list",
        formula1='"retain,exclude_cell_cycle,needs_discussion"',
        allow_blank=True,
    )
    review.add_data_validation(validation)
    validation.add(f"{decision_letter}2:{decision_letter}{review.max_row}")
    review.conditional_formatting.add(
        f"{decision_letter}2:{decision_letter}{review.max_row}",
        FormulaRule(formula=[f'LEN({decision_letter}2)=0'], fill=decision_fill),
    )
    workbook.save(path)


def readme_text(results_dir: Path) -> str:
    summary = pd.read_csv(results_dir / "qc/final_export_summary.tsv", sep="\t")
    totals = summary.groupby("metric")["value"].sum()
    input_rows = int(totals["input_rows"])
    retained_rows = int(totals["retained_rows"])
    excluded_rows = int(totals["strict_excluded_rows"])
    abeta_review_rows = int(totals["abeta_context_review_rows"])
    reconciled_rows = int(totals["cross_omics_reconciled_rows"])
    all_review_rows = int(totals["all_review_flag_rows"])
    return f"""Aβ1-42 5 µM, 24 h (2025): cell-cycle curation delivery

Contents
--------
- Six assay/cell-line workbooks: transcriptomics and secretome for HA, HMC3,
  and SHSY5Y.
- One consolidated borderline-review workbook covering 349 row occurrences
  representing 90 unique genes.
- One targeted Aβ biological-audit workbook documenting stress/repair review
  genes and the RNA/protein reconciliation.

Workbook sheets
---------------
- summary: row counts for that dataset.
- cell_cycle_filtered: primary table after excluding clear direct cell-cycle/
  mitotic machinery.
- excluded_cell_cycle: clear direct cell-cycle rows removed from the primary
  table.
- borderline_cell_cycle_review: strict-looking rows retained because their
  evidence is limited to replication-fork, meiotic, or developmental context.
- broad_annotations_kept: broad cell-cycle/proliferation associations retained
  because they are not direct evidence of active division.
- identifier_mapping_review: retained rows with incomplete or ambiguous
  identifier/annotation mapping.
- contaminant_review: retained proteomics rows carrying a contaminant flag.
- abeta_context_review: retained stress/repair or documented edge cases that
  should not be removed automatically in an Aβ-response experiment.
- cross_omics_reconciled: rows whose final decision changed so the same mapped
  Ensembl gene has one binary keep/exclude decision across RNA and protein.

Review sheets are labelled subsets of cell_cycle_filtered. They do not represent
additional input rows and must not be added again to the retained-row total.

Biological decision
-------------------
Across the six datasets, the primary filtered tables retain {retained_rows:,} of
{input_rows:,} input rows and exclude {excluded_rows:,} rows after applying the
historical classifier, the conservative Aβ review rule, and Ensembl gene-level
RNA/protein reconciliation. Among retained rows, {all_review_rows:,} carry one
clearly separated review flag; {abeta_review_rows:,} are in the Aβ-specific
stress/repair review partition. The audit records {reconciled_rows:,} rows whose
final decision changed during gene-level reconciliation.

The original historical decision is retained in every workbook for traceability.
TP53, POLB, ABCB1 and MSH2 are retained for review consistently across mapped
RNA and protein rows. Clear mitosis, cytokinesis and chromosome-segregation
machinery remains excluded.

Identifier policy
-----------------
Transcriptomics already contains Ensembl gene IDs. Secretome protein groups
retain the original UniProt group and include all structured UniProt-to-Ensembl
gene mappings. One-to-many groups are not forced to a single gene.

Not included
------------
- The 1 µM Aβ experiment from 2023 was not supplied and is not part of this
  delivery.
- Differential proteomics was not performed because the six instrument raw-file
  columns do not identify control/treatment and paired replicate.
- Secretome-versus-lysis classification was not requested in the October email
  and is not part of this delivery.
"""


def build_delivery(args: argparse.Namespace) -> Path:
    context = pd.read_csv(
        args.context_review, sep="\t", dtype=str, keep_default_na=False
    )
    if len(context) != 349 or context["Genes"].nunique() != 90:
        raise AssertionError("Expected 349 contextual rows representing 90 unique genes")

    args.delivery_dir.mkdir(parents=True, exist_ok=True)
    for dataset_id in DATASETS:
        source = (
            args.results_dir
            / "deliverables"
            / f"{dataset_id}_manuscript_cell_cycle_curated.xlsx"
        )
        target = args.delivery_dir / (
            f"ABeta_2025_5uM_24h_{dataset_id}_cell_cycle_curated.xlsx"
        )
        shutil.copy2(source, target)

    row_level = annotated_review_rows(args.results_dir, context)
    unique = unique_gene_review(row_level)
    overview, context_summary = summary_tables(row_level, unique)
    review_path = args.delivery_dir / "ABeta_2025_5uM_24h_borderline_manual_review.xlsx"
    with pd.ExcelWriter(review_path, engine="openpyxl") as writer:
        overview.to_excel(writer, sheet_name="summary", index=False)
        context_summary.to_excel(writer, sheet_name="context_summary", index=False)
        unique.to_excel(writer, sheet_name="unique_gene_review", index=False)
        row_level.to_excel(writer, sheet_name="row_level_349", index=False)
    style_workbook(review_path)

    audit_source = (
        args.results_dir
        / "review/ABeta_2025_5uM_24h_targeted_biological_audit.xlsx"
    )
    if not audit_source.exists():
        raise FileNotFoundError(f"Missing targeted biological audit: {audit_source}")
    shutil.copy2(
        audit_source,
        args.delivery_dir / audit_source.name,
    )

    readme = args.delivery_dir / "README_FOR_MANUSCRIPT.txt"
    readme.write_text(readme_text(args.results_dir), encoding="utf-8")

    payloads = sorted(
        path for path in args.delivery_dir.iterdir() if path.is_file() and path.name != "MANIFEST.tsv"
    )
    manifest = pd.DataFrame(
        [
            {
                "filename": path.name,
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in payloads
        ]
    )
    manifest.to_csv(args.delivery_dir / "MANIFEST.tsv", sep="\t", index=False)

    archive = args.delivery_dir.parent / "ABeta_2025_5uM_24h_Manuscript_delivery.zip"
    with zipfile.ZipFile(archive, "w", compression=zipfile.ZIP_DEFLATED) as handle:
        for path in sorted(args.delivery_dir.iterdir()):
            if path.is_file():
                handle.write(path, arcname=f"ABeta_2025_5uM_24h_Manuscript_delivery/{path.name}")
    return archive


if __name__ == "__main__":
    print(build_delivery(parse_args()))
