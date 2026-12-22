#!/usr/bin/env python3
"""Annotate cell-cycle evidence with pinned GO is_a/part_of descendants."""

from __future__ import annotations

import argparse
from collections import Counter
import logging
from pathlib import Path
from typing import Any

import pandas as pd

from cell_cycle_descendant_safeguard import (
    DescendantContextReviewTerm,
    DescendantReviewRule,
    configured_strict_match,
    context_rules_for_observed_term,
    effective_strict_match,
    load_descendant_context_review_terms,
    load_descendant_review_rules,
    review_rule_for_match,
)
from go_ontology import (
    GoOntology,
    ancestor_ids,
    load_reference,
    parse_go_basic,
    verify_ontology_file,
)


LOG = logging.getLogger(__name__)
DEFAULT_ROW_XREFS = Path("data/interim/unified/all_rows_xref_summary.tsv")
DEFAULT_XREFS_LONG = Path("data/interim/unified/all_identifier_xrefs.tsv")
DEFAULT_SEED_TERMS = Path("config/cell_cycle_seed_terms.tsv")
DEFAULT_GO_ONTOLOGY = Path("data/reference/go/go-basic.obo")
DEFAULT_GO_REFERENCE = Path("config/go_ontology_reference.tsv")
DEFAULT_DESCENDANT_REVIEW = Path("config/cell_cycle_nonproliferative_descendant_review.tsv")
DEFAULT_CONTEXT_REVIEW = Path("config/cell_cycle_descendant_context_review_terms.tsv")
DEFAULT_OUTDIR = Path("data/interim/cell_cycle")
DEFAULT_QC_OUTDIR = Path("results/qc/cell_cycle")

REQUIRED_ROW_COLUMNS = [
    "row_id",
    "regulation",
    "accession_tokens",
    "uniprot_mapping_needs_review",
    "uniprot_mapping_review_reasons",
    "xref_extraction_needs_review",
    "xref_extraction_review_reasons",
]
REQUIRED_XREF_COLUMNS = [
    "input_accession",
    "uniprot_primary_accession",
    "primary_gene_name",
    "xref_source",
    "xref_id",
    "xref_description",
    "xref_evidence",
]
REQUIRED_SEED_COLUMNS = [
    "source",
    "term_id",
    "term_name",
    "axis",
    "strictness",
    "include_descendants",
    "classification_use",
    "notes",
]

STRICT_CATEGORY = "strict_cell_cycle_candidate"
BROAD_CATEGORY = "broad_cell_cycle_or_proliferation_review"
NON_CATEGORY = "non_cell_cycle_candidate"
AMBIGUOUS_CATEGORY = "ambiguous_multi_accession_review"
CONTAMINANT_CATEGORY = "contaminant_review"

APPENDED_COLUMNS = [
    "cell_cycle_pre_safeguard_category",
    "cell_cycle_has_nonproliferative_descendant_review",
    "cell_cycle_nonproliferative_review_subtree_ids",
    "cell_cycle_nonproliferative_review_observed_term_ids",
    "cell_cycle_nonproliferative_review_reasons",
    "cell_cycle_has_seed_match",
    "cell_cycle_has_strict_match",
    "cell_cycle_has_broad_match",
    "cell_cycle_has_review_only_match",
    "cell_cycle_strict_axes",
    "cell_cycle_broad_axes",
    "cell_cycle_review_axes",
    "cell_cycle_seed_term_ids",
    "cell_cycle_seed_term_names",
    "cell_cycle_seed_sources",
    "cell_cycle_seed_classification_uses",
    "cell_cycle_seed_strictnesses",
    "cell_cycle_matched_term_ids",
    "cell_cycle_matched_term_names",
    "cell_cycle_match_types",
    "cell_cycle_evidence_accessions",
    "cell_cycle_evidence_genes",
    "cell_cycle_exact_term_category",
    "cell_cycle_category",
    "cell_cycle_needs_review",
    "cell_cycle_review_reasons",
]

EVIDENCE_COLUMNS = [
    "row_id",
    "regulation",
    "input_accession",
    "uniprot_primary_accession",
    "primary_gene_name",
    "xref_source",
    "xref_id",
    "xref_description",
    "xref_evidence",
    "seed_source",
    "seed_term_id",
    "seed_term_name",
    "seed_axis",
    "seed_strictness",
    "seed_classification_use",
    "seed_include_descendants",
    "seed_notes",
    "cell_cycle_match_type",
    "matched_go_canonical_id",
    "matched_go_name",
    "strict_descendant_safeguard_review",
    "strict_descendant_safeguard_reason",
    "strict_descendant_safeguard_subtree_root_id",
    "strict_descendant_safeguard_label",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Annotate cell-cycle/mitosis/proliferation evidence using exact "
            "Reactome seeds and pinned GO Biological Process descendants."
        )
    )
    parser.add_argument("--row-xrefs", type=Path, default=DEFAULT_ROW_XREFS)
    parser.add_argument("--xrefs-long", type=Path, default=DEFAULT_XREFS_LONG)
    parser.add_argument("--seed-terms", type=Path, default=DEFAULT_SEED_TERMS)
    parser.add_argument("--go-ontology", type=Path, default=DEFAULT_GO_ONTOLOGY)
    parser.add_argument("--go-reference", type=Path, default=DEFAULT_GO_REFERENCE)
    parser.add_argument("--descendant-review", type=Path, default=DEFAULT_DESCENDANT_REVIEW)
    parser.add_argument("--context-review", type=Path, default=DEFAULT_CONTEXT_REVIEW)
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUTDIR)
    parser.add_argument("--qc-outdir", type=Path, default=DEFAULT_QC_OUTDIR)
    return parser.parse_args()


def clean_text(value: Any) -> str:
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def truthy(value: Any) -> bool:
    return clean_text(value).lower() in {"true", "1", "yes", "y"}


def split_tokens(value: Any) -> list[str]:
    return [part.strip() for part in clean_text(value).split(";") if part.strip()]


def join_unique(values: list[Any]) -> str:
    return ";".join(
        dict.fromkeys(clean_text(value) for value in values if clean_text(value))
    )


def require_columns(frame: pd.DataFrame, columns: list[str], label: str) -> None:
    missing = [column for column in columns if column not in frame.columns]
    if missing:
        raise ValueError(f"{label} missing required column(s): {', '.join(missing)}")


def read_inputs(args: argparse.Namespace) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    for path, label in [
        (args.row_xrefs, "row-level xref summary"),
        (args.xrefs_long, "long-form xref table"),
        (args.seed_terms, "cell-cycle seed config"),
    ]:
        if not path.exists():
            raise FileNotFoundError(f"Missing {label}: {path}")
    row_xrefs = pd.read_csv(args.row_xrefs, sep="\t", dtype=str, keep_default_na=False)
    xrefs_long = pd.read_csv(args.xrefs_long, sep="\t", dtype=str, keep_default_na=False)
    seeds = pd.read_csv(args.seed_terms, sep="\t", dtype=str, keep_default_na=False)
    require_columns(row_xrefs, REQUIRED_ROW_COLUMNS, "Row-level xref summary")
    require_columns(xrefs_long, REQUIRED_XREF_COLUMNS, "Long-form xref table")
    require_columns(seeds, REQUIRED_SEED_COLUMNS, "Seed config")
    duplicates = seeds.loc[seeds["term_id"].duplicated(), "term_id"].tolist()
    if duplicates:
        raise ValueError("Duplicated seed term_id(s): " + ", ".join(sorted(set(duplicates))))
    return row_xrefs, xrefs_long, seeds


def seed_fields(seed: dict[str, str]) -> dict[str, str]:
    return {
        "seed_source": clean_text(seed["source"]),
        "seed_term_id": clean_text(seed["term_id"]),
        "seed_term_name": clean_text(seed["term_name"]),
        "seed_axis": clean_text(seed["axis"]),
        "seed_strictness": clean_text(seed["strictness"]),
        "seed_include_descendants": clean_text(seed["include_descendants"]),
        "seed_classification_use": clean_text(seed["classification_use"]),
        "seed_notes": clean_text(seed["notes"]),
    }


def build_matched_xrefs(
    xrefs: pd.DataFrame,
    seeds: pd.DataFrame,
    ontology: GoOntology,
    review_rules: list[DescendantReviewRule],
) -> pd.DataFrame:
    """Match GO BP descendants and exact curated non-GO identifiers."""

    ancestors = ancestor_ids(ontology)
    go_seeds = [seed_fields(row) for row in seeds.to_dict("records") if clean_text(row["source"]) == "GO_BP"]
    exact_seeds: dict[tuple[str, str], list[dict[str, str]]] = {}
    for row in seeds.to_dict("records"):
        source = clean_text(row["source"])
        if source == "GO_BP":
            continue
        exact_seeds.setdefault((source, clean_text(row["term_id"])), []).append(seed_fields(row))

    matches: list[dict[str, str]] = []
    for xref in xrefs.to_dict("records"):
        source = clean_text(xref["xref_source"])
        xref_id = clean_text(xref["xref_id"])
        base = {column: clean_text(xref.get(column)) for column in REQUIRED_XREF_COLUMNS}
        if source == "GO" and xref_id.startswith("GO:"):
            canonical = ontology.canonical_id(xref_id)
            term = ontology.term(canonical)
            if term is None or term.is_obsolete or term.namespace != "biological_process":
                continue
            term_ancestors = ancestors.get(canonical, frozenset())
            for seed in go_seeds:
                seed_id = ontology.canonical_id(seed["seed_term_id"])
                exact = canonical == seed_id
                descendant = (
                    seed["seed_include_descendants"].lower() == "yes"
                    and seed_id in term_ancestors
                )
                if not exact and not descendant:
                    continue
                review_rule = review_rule_for_match(
                    seed_term_id=seed["seed_term_id"],
                    observed_term_id=canonical,
                    observed_ancestors=term_ancestors,
                    rules=review_rules,
                    canonicalize=ontology.canonical_id,
                )
                matches.append(
                    {
                        **base,
                        **seed,
                        "cell_cycle_match_type": "go_exact" if exact else "go_descendant",
                        "matched_go_canonical_id": canonical,
                        "matched_go_name": term.name,
                        "strict_descendant_safeguard_review": bool(review_rule),
                        "strict_descendant_safeguard_reason": review_rule.review_reason if review_rule else "",
                        "strict_descendant_safeguard_subtree_root_id": review_rule.review_subtree_root_id if review_rule else "",
                        "strict_descendant_safeguard_label": review_rule.review_label if review_rule else "",
                    }
                )
            continue

        for seed in exact_seeds.get((source, xref_id), []):
            matches.append(
                {
                    **base,
                    **seed,
                    "cell_cycle_match_type": f"{source.lower()}_exact",
                    "matched_go_canonical_id": "",
                    "matched_go_name": "",
                    "strict_descendant_safeguard_review": False,
                    "strict_descendant_safeguard_reason": "",
                    "strict_descendant_safeguard_subtree_root_id": "",
                    "strict_descendant_safeguard_label": "",
                }
            )
    return pd.DataFrame.from_records(matches)


def seed_is_strict(match: dict[str, str]) -> bool:
    return effective_strict_match(match)


def seed_is_configured_strict(match: dict[str, str]) -> bool:
    return configured_strict_match(match)


def seed_is_broad(match: dict[str, str]) -> bool:
    return not seed_is_configured_strict(match) or truthy(
        match.get("strict_descendant_safeguard_review")
    )


def group_matches(frame: pd.DataFrame) -> dict[str, list[dict[str, str]]]:
    grouped: dict[str, list[dict[str, str]]] = {}
    for record in frame.to_dict("records"):
        accession = clean_text(record.get("input_accession"))
        if accession:
            grouped.setdefault(accession, []).append(
                {key: clean_text(value) for key, value in record.items()}
            )
    return grouped


def reason_tokens(row: pd.Series, column: str) -> list[str]:
    return split_tokens(row.get(column, "")) if column in row.index else []


def contaminant_context(row: pd.Series, accessions: list[str]) -> bool:
    reasons = (
        reason_tokens(row, "uniprot_mapping_review_reasons")
        + reason_tokens(row, "xref_extraction_review_reasons")
        + reason_tokens(row, "identifier_review_reasons")
    )
    return (
        any(accession.startswith("CON_") for accession in accessions)
        or truthy(row.get("is_contaminant_protein_group", ""))
        or any("contaminant" in reason for reason in reasons)
    )


def multiple_primary_gene_review(row: pd.Series) -> bool:
    reasons = reason_tokens(row, "uniprot_mapping_review_reasons") + reason_tokens(
        row, "xref_extraction_review_reasons"
    )
    return "multiple_primary_gene_names_in_group" in reasons


def multi_accession_or_gene(row: pd.Series) -> bool:
    if truthy(row.get("is_multi_accession_group", "")) or truthy(row.get("is_multi_gene_group", "")):
        return True
    for column in ["n_accession_tokens", "n_accessions_in_protein_group", "n_raw_gene_tokens"]:
        try:
            if int(clean_text(row.get(column, "0")) or "0") > 1:
                return True
        except ValueError:
            pass
    return any(
        reason in {"multi_accession_group", "multi_gene_group"}
        for reason in reason_tokens(row, "identifier_review_reasons")
    )


def category_for(
    *, contaminant: bool, multiple_genes: bool, strict: bool, broad: bool
) -> str:
    if contaminant:
        return CONTAMINANT_CATEGORY
    if multiple_genes:
        return AMBIGUOUS_CATEGORY
    if strict:
        return STRICT_CATEGORY
    if broad:
        return BROAD_CATEGORY
    return NON_CATEGORY


def evidence_record(row: pd.Series, match: dict[str, str]) -> dict[str, str]:
    return {
        column: (
            clean_text(row.get(column))
            if column in {"row_id", "regulation"}
            else clean_text(match.get(column))
        )
        for column in EVIDENCE_COLUMNS
    }


def annotate_rows(
    rows: pd.DataFrame,
    matches_by_accession: dict[str, list[dict[str, str]]],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    additions: list[dict[str, object]] = []
    evidence: list[dict[str, str]] = []
    for _, row in rows.iterrows():
        accessions = split_tokens(row["accession_tokens"])
        matches = [match for accession in accessions for match in matches_by_accession.get(accession, [])]
        for match in matches:
            evidence.append(evidence_record(row, match))
        configured_strict_matches = [
            match for match in matches if seed_is_configured_strict(match)
        ]
        strict_matches = [match for match in matches if seed_is_strict(match)]
        safeguard_matches = [
            match
            for match in configured_strict_matches
            if truthy(match.get("strict_descendant_safeguard_review"))
        ]
        configured_broad_matches = [
            match for match in matches if not seed_is_configured_strict(match)
        ]
        broad_matches = [match for match in matches if seed_is_broad(match)]
        review_matches = [
            match for match in matches
            if match.get("seed_classification_use") == "review_only" or match in safeguard_matches
        ]
        exact_matches = [
            match for match in matches if match.get("cell_cycle_match_type", "").endswith("_exact")
        ]
        exact_strict = any(seed_is_configured_strict(match) for match in exact_matches)
        exact_broad = any(not seed_is_configured_strict(match) for match in exact_matches)
        is_contaminant = contaminant_context(row, accessions)
        has_multiple_genes = multiple_primary_gene_review(row)
        exact_category = category_for(
            contaminant=is_contaminant,
            multiple_genes=has_multiple_genes,
            strict=exact_strict,
            broad=exact_broad,
        )
        pre_safeguard_category = category_for(
            contaminant=is_contaminant,
            multiple_genes=has_multiple_genes,
            strict=bool(configured_strict_matches),
            broad=bool(configured_broad_matches),
        )
        category = category_for(
            contaminant=is_contaminant,
            multiple_genes=has_multiple_genes,
            strict=bool(strict_matches),
            broad=bool(broad_matches),
        )
        review_reasons: list[str] = []
        if category == CONTAMINANT_CATEGORY:
            review_reasons.append("contaminant_review")
        if category == AMBIGUOUS_CATEGORY:
            review_reasons.append("multiple_primary_gene_names_in_group")
        if category == BROAD_CATEGORY:
            review_reasons.append("broad_or_review_only_seed_match")
        if truthy(row["xref_extraction_needs_review"]):
            review_reasons.append("previous_xref_extraction_review")
        if truthy(row["uniprot_mapping_needs_review"]):
            review_reasons.append("previous_uniprot_mapping_review")
        if multi_accession_or_gene(row):
            review_reasons.append("multi_accession_or_gene_ambiguity")
        if strict_matches and any(match.get("seed_axis") == "dna_repair" for match in matches):
            review_reasons.append("strict_match_with_dna_repair_review_evidence")
        review_reasons.extend(
            match.get("strict_descendant_safeguard_reason") for match in safeguard_matches
        )
        if safeguard_matches and strict_matches:
            review_reasons.append("independent_strict_support_preserves_strict_category")

        additions.append(
            {
                "cell_cycle_pre_safeguard_category": pre_safeguard_category,
                "cell_cycle_has_nonproliferative_descendant_review": bool(safeguard_matches),
                "cell_cycle_nonproliferative_review_subtree_ids": join_unique(
                    [m.get("strict_descendant_safeguard_subtree_root_id") for m in safeguard_matches]
                ),
                "cell_cycle_nonproliferative_review_observed_term_ids": join_unique(
                    [m.get("matched_go_canonical_id") for m in safeguard_matches]
                ),
                "cell_cycle_nonproliferative_review_reasons": join_unique(
                    [m.get("strict_descendant_safeguard_reason") for m in safeguard_matches]
                ),
                "cell_cycle_has_seed_match": bool(matches),
                "cell_cycle_has_strict_match": bool(strict_matches),
                "cell_cycle_has_broad_match": bool(broad_matches),
                "cell_cycle_has_review_only_match": bool(review_matches),
                "cell_cycle_strict_axes": join_unique([m.get("seed_axis") for m in strict_matches]),
                "cell_cycle_broad_axes": join_unique([m.get("seed_axis") for m in broad_matches]),
                "cell_cycle_review_axes": join_unique([m.get("seed_axis") for m in review_matches]),
                "cell_cycle_seed_term_ids": join_unique([m.get("seed_term_id") for m in matches]),
                "cell_cycle_seed_term_names": join_unique([m.get("seed_term_name") for m in matches]),
                "cell_cycle_seed_sources": join_unique([m.get("seed_source") for m in matches]),
                "cell_cycle_seed_classification_uses": join_unique([m.get("seed_classification_use") for m in matches]),
                "cell_cycle_seed_strictnesses": join_unique([m.get("seed_strictness") for m in matches]),
                "cell_cycle_matched_term_ids": join_unique([m.get("xref_id") for m in matches]),
                "cell_cycle_matched_term_names": join_unique([m.get("matched_go_name") or m.get("xref_description") for m in matches]),
                "cell_cycle_match_types": join_unique([m.get("cell_cycle_match_type") for m in matches]),
                "cell_cycle_evidence_accessions": join_unique([m.get("input_accession") for m in matches]),
                "cell_cycle_evidence_genes": join_unique([m.get("primary_gene_name") for m in matches]),
                "cell_cycle_exact_term_category": exact_category,
                "cell_cycle_category": category,
                "cell_cycle_needs_review": bool(review_reasons),
                "cell_cycle_review_reasons": join_unique(review_reasons),
            }
        )
    annotated = pd.concat(
        [rows.reset_index(drop=True), pd.DataFrame(additions, columns=APPENDED_COLUMNS)],
        axis=1,
    )
    return annotated, pd.DataFrame(evidence, columns=EVIDENCE_COLUMNS)


def build_summary(
    annotated: pd.DataFrame,
    evidence: pd.DataFrame,
    seeds: pd.DataFrame,
    ontology: GoOntology,
) -> pd.DataFrame:
    records: list[dict[str, object]] = [
        {"section": "run", "metric": "rows", "regulation": "", "category": "", "value": len(annotated), "notes": "row preservation passed"},
        {"section": "ontology", "metric": "go_data_version", "regulation": "", "category": "", "value": ontology.data_version, "notes": "pinned go-basic.obo"},
        {"section": "ontology", "metric": "go_terms_parsed", "regulation": "", "category": "", "value": len(ontology.terms), "notes": "is_a and part_of traversal only"},
        {"section": "seeds", "metric": "seed_terms", "regulation": "", "category": "", "value": len(seeds), "notes": ""},
        {"section": "evidence", "metric": "evidence_rows", "regulation": "", "category": "", "value": len(evidence), "notes": "row/accession/matched-term/seed combinations"},
        {"section": "evidence", "metric": "go_descendant_evidence_rows", "regulation": "", "category": "", "value": int((evidence["cell_cycle_match_type"] == "go_descendant").sum()), "notes": "actual GO DAG expansion"},
        {"section": "evidence", "metric": "reactome_matching", "regulation": "", "category": "", "value": "exact_only", "notes": "no reproducible Reactome hierarchy is stored"},
    ]
    for column, label in [
        ("cell_cycle_exact_term_category", "exact_term_reference"),
        ("cell_cycle_category", "descendant_aware"),
    ]:
        grouped = annotated.groupby(["regulation", column], sort=True).size()
        for (regulation, category), count in grouped.items():
            records.append(
                {"section": label, "metric": "category_count", "regulation": regulation, "category": category, "value": int(count), "notes": ""}
            )
    for category, count in Counter(annotated["cell_cycle_category"]).most_common():
        records.append(
            {"section": "category_counts_overall", "metric": "category_count", "regulation": "", "category": category, "value": count, "notes": ""}
        )
    return pd.DataFrame(records)


def build_old_new_counts(annotated: pd.DataFrame) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    for regulation, group in annotated.groupby("regulation", sort=True):
        old_strict = int((group["cell_cycle_exact_term_category"] == STRICT_CATEGORY).sum())
        new_strict = int((group["cell_cycle_category"] == STRICT_CATEGORY).sum())
        records.extend(
            [
                {"regulation": regulation, "metric": "strict_cell_cycle_rows", "old_exact_term": old_strict, "new_descendant_aware": new_strict, "change": new_strict - old_strict},
                {"regulation": regulation, "metric": "non_strict_rows", "old_exact_term": len(group) - old_strict, "new_descendant_aware": len(group) - new_strict, "change": old_strict - new_strict},
            ]
        )
    return pd.DataFrame(records)


def validate_go_review_configs(
    ontology: GoOntology,
    review_rules: list[DescendantReviewRule],
    context_terms: list[DescendantContextReviewTerm],
) -> None:
    ancestors = ancestor_ids(ontology)
    for rule in review_rules:
        seed_id = ontology.canonical_id(rule.seed_term_id)
        root_id = ontology.canonical_id(rule.review_subtree_root_id)
        seed = ontology.term(seed_id)
        root = ontology.term(root_id)
        if seed is None or root is None or seed.namespace != "biological_process" or root.namespace != "biological_process":
            raise ValueError(f"Safeguard rule references invalid GO BP terms: {rule}")
        if seed_id != root_id and seed_id not in ancestors.get(root_id, frozenset()):
            raise ValueError(
                f"Safeguard root {root_id} is not a descendant of configured seed {seed_id}"
            )
    for context in context_terms:
        term = ontology.term(ontology.canonical_id(context.term_id))
        if term is None or term.is_obsolete or term.namespace != "biological_process":
            raise ValueError(f"Context-review term is not a current GO BP term: {context.term_id}")


def build_corrected_summary(annotated: pd.DataFrame) -> pd.DataFrame:
    records: list[dict[str, object]] = []
    for regulation, group in annotated.groupby("regulation", sort=True):
        current_strict = group["cell_cycle_pre_safeguard_category"] == STRICT_CATEGORY
        corrected_strict = group["cell_cycle_category"] == STRICT_CATEGORY
        records.append(
            {
                "regulation": regulation,
                "total_rows": len(group),
                "current_audited_strict": int(current_strict.sum()),
                "corrected_strict": int(corrected_strict.sum()),
                "corrected_non_strict": int((~corrected_strict).sum()),
                "restored_strict_to_non_strict": int((current_strict & ~corrected_strict).sum()),
            }
        )
    return pd.DataFrame(records)


def build_corrected_transitions(annotated: pd.DataFrame) -> pd.DataFrame:
    changed = annotated.loc[
        annotated["cell_cycle_pre_safeguard_category"] != annotated["cell_cycle_category"]
    ].copy()
    columns = [
        "row_id",
        "regulation",
        "Genes",
        "uniprot_primary_accessions",
        "cell_cycle_pre_safeguard_category",
        "cell_cycle_category",
        "cell_cycle_nonproliferative_review_subtree_ids",
        "cell_cycle_nonproliferative_review_observed_term_ids",
        "cell_cycle_nonproliferative_review_reasons",
        "cell_cycle_seed_term_ids",
        "cell_cycle_matched_term_ids",
        "cell_cycle_matched_term_names",
        "cell_cycle_review_reasons",
    ]
    return changed.loc[:, columns]


def build_remaining_context_review(
    annotated: pd.DataFrame,
    evidence: pd.DataFrame,
    ontology: GoOntology,
    context_terms: list[DescendantContextReviewTerm],
) -> pd.DataFrame:
    ancestors = ancestor_ids(ontology)
    annotated_by_id = annotated.set_index("row_id", drop=False)
    records: list[dict[str, object]] = []
    for row_id, group in evidence.groupby("row_id", sort=False):
        annotated_row = annotated_by_id.loc[row_id]
        if clean_text(annotated_row["cell_cycle_category"]) != STRICT_CATEGORY:
            continue
        strict_matches = [
            {key: clean_text(value) for key, value in record.items()}
            for record in group.to_dict("records")
            if effective_strict_match(record)
        ]
        if not strict_matches or any(
            match.get("cell_cycle_match_type") != "go_descendant"
            for match in strict_matches
        ):
            continue
        matched_contexts: list[tuple[dict[str, str], DescendantContextReviewTerm]] = []
        for match in strict_matches:
            observed = ontology.canonical_id(match["matched_go_canonical_id"])
            rules = context_rules_for_observed_term(
                observed_term_id=observed,
                observed_ancestors=ancestors.get(observed, frozenset()),
                seed_term_id=match["seed_term_id"],
                rules=context_terms,
                canonicalize=ontology.canonical_id,
            )
            if not rules:
                matched_contexts = []
                break
            matched_contexts.extend((match, rule) for rule in rules)
        if not matched_contexts:
            continue
        records.append(
            {
                "row_id": row_id,
                "regulation": clean_text(annotated_row["regulation"]),
                "Genes": clean_text(annotated_row.get("Genes", "")),
                "uniprot_primary_accessions": clean_text(
                    annotated_row.get("uniprot_primary_accessions", "")
                ),
                "cell_cycle_category": STRICT_CATEGORY,
                "review_disposition": "descendant_context_review_not_reclassified",
                "strict_seed_term_ids": join_unique(
                    [match.get("seed_term_id") for match in strict_matches]
                ),
                "observed_term_ids": join_unique(
                    [match.get("matched_go_canonical_id") for match in strict_matches]
                ),
                "observed_term_names": join_unique(
                    [match.get("matched_go_name") for match in strict_matches]
                ),
                "context_root_term_ids": join_unique(
                    [rule.term_id for _, rule in matched_contexts]
                ),
                "context_labels": join_unique(
                    [rule.context_label for _, rule in matched_contexts]
                ),
                "review_reason": "broader_questionable_descendant_context_review_only",
            }
        )
    return pd.DataFrame.from_records(
        records,
        columns=[
            "row_id", "regulation", "Genes", "uniprot_primary_accessions",
            "cell_cycle_category", "review_disposition", "strict_seed_term_ids",
            "observed_term_ids", "observed_term_names", "context_root_term_ids",
            "context_labels", "review_reason",
        ],
    )


def write_report(path: Path, annotated: pd.DataFrame, ontology: GoOntology) -> None:
    lines = [
        "# Cell-Cycle Evidence Annotation Report",
        "",
        f"- Rows preserved: {len(annotated)}",
        f"- GO release: `{ontology.data_version}`",
        "- GO descendant edges traversed: `is_a`, `part_of`",
        "- Reactome matching: exact curated pathway IDs only",
        "",
        "Regulates edges are deliberately excluded so regulatory processes do not become strict cell-cycle machinery. DNA repair and treatment/stress seeds remain review-only.",
        "",
        "GO:0006301 DNA-damage-tolerance/translesion and GO:0006264 mitochondrial-DNA-replication descendants inherited only through GO:0006260 are review-only. Independent strict evidence still preserves strict classification.",
        "",
        "See `results/qc/final_cell_cycle_corrected_summary.tsv` and `results/qc/final_cell_cycle_corrected_transitions.tsv` for the safeguard correction, plus `results/qc/final_cell_cycle_descendant_review_remaining.tsv` for broader contexts retained for review without automatic reclassification.",
        "",
    ]
    path.write_text("\n".join(lines), encoding="utf-8")


def run(args: argparse.Namespace) -> None:
    rows, xrefs, seeds = read_inputs(args)
    review_rules = load_descendant_review_rules(args.descendant_review)
    context_terms = load_descendant_context_review_terms(args.context_review)
    reference = load_reference(args.go_reference)
    ontology_metadata = verify_ontology_file(args.go_ontology, reference)
    ontology = parse_go_basic(args.go_ontology, reference.traversed_relations)
    if ontology.data_version != reference.release:
        raise ValueError(
            f"GO header data-version {ontology.data_version!r} does not match configured release {reference.release!r}"
        )
    validate_go_review_configs(ontology, review_rules, context_terms)
    matched = build_matched_xrefs(xrefs, seeds, ontology, review_rules)
    annotated, evidence = annotate_rows(rows, group_matches(matched))
    if len(annotated) != len(rows) or annotated["row_id"].duplicated().any():
        raise AssertionError("Cell-cycle annotation failed row preservation/uniqueness")

    args.outdir.mkdir(parents=True, exist_ok=True)
    args.qc_outdir.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(args.outdir / "all_rows_cell_cycle_annotated.tsv", sep="\t", index=False)
    evidence.to_csv(args.qc_outdir / "cell_cycle_evidence_long.tsv", sep="\t", index=False)
    build_summary(annotated, evidence, seeds, ontology).to_csv(
        args.qc_outdir / "cell_cycle_annotation_summary.tsv", sep="\t", index=False
    )
    build_old_new_counts(annotated).to_csv(
        args.qc_outdir / "cell_cycle_old_vs_new_counts.tsv", sep="\t", index=False
    )
    annotated.loc[
        annotated["cell_cycle_exact_term_category"] != annotated["cell_cycle_category"],
        [
            "row_id",
            "regulation",
            "Genes",
            "uniprot_primary_accessions",
            "cell_cycle_exact_term_category",
            "cell_cycle_category",
            "cell_cycle_seed_term_ids",
            "cell_cycle_matched_term_ids",
            "cell_cycle_matched_term_names",
            "cell_cycle_match_types",
        ],
    ].to_csv(args.qc_outdir / "cell_cycle_old_vs_new_row_transitions.tsv", sep="\t", index=False)
    build_corrected_summary(annotated).to_csv(
        args.qc_outdir / "final_cell_cycle_corrected_summary.tsv", sep="\t", index=False
    )
    build_corrected_transitions(annotated).to_csv(
        args.qc_outdir / "final_cell_cycle_corrected_transitions.tsv", sep="\t", index=False
    )
    build_remaining_context_review(annotated, evidence, ontology, context_terms).to_csv(
        args.qc_outdir / "final_cell_cycle_descendant_review_remaining.tsv",
        sep="\t", index=False,
    )
    pd.DataFrame([ontology_metadata | {"header_data_version": ontology.data_version}]).to_csv(
        args.qc_outdir / "go_ontology_metadata.tsv", sep="\t", index=False
    )
    write_report(args.qc_outdir / "cell_cycle_annotation_report.md", annotated, ontology)
    LOG.info("Annotated %d rows with GO descendant-aware cell-cycle evidence", len(annotated))
    LOG.info("Wrote %s", args.qc_outdir / "cell_cycle_old_vs_new_counts.tsv")


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    run(parse_args())


if __name__ == "__main__":
    main()
