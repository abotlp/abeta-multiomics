#!/usr/bin/env python3
"""Evidence-specific safeguards for non-proliferative GO descendant contexts."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping

import pandas as pd


SAFEGUARD_COLUMNS = {
    "seed_term_id",
    "review_subtree_root_id",
    "review_label",
    "review_reason",
    "notes",
}
CONTEXT_COLUMNS = {
    "term_id",
    "context_label",
    "review_seed_term_ids",
    "include_descendants",
    "notes",
}


@dataclass(frozen=True)
class DescendantReviewRule:
    seed_term_id: str
    review_subtree_root_id: str
    review_label: str
    review_reason: str
    notes: str


@dataclass(frozen=True)
class DescendantContextReviewTerm:
    term_id: str
    context_label: str
    review_seed_term_ids: tuple[str, ...]
    include_descendants: bool
    notes: str


def clean_text(value: Any) -> str:
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


def truthy(value: Any) -> bool:
    return clean_text(value).lower() in {"true", "1", "yes", "y"}


def load_descendant_review_rules(path: Path) -> list[DescendantReviewRule]:
    if not path.exists():
        raise FileNotFoundError(f"Missing descendant safeguard config: {path}")
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).fillna("")
    missing = sorted(SAFEGUARD_COLUMNS - set(frame.columns))
    if missing:
        raise ValueError(
            "Descendant safeguard config missing column(s): " + ", ".join(missing)
        )
    duplicated = frame.duplicated(["seed_term_id", "review_subtree_root_id"])
    if duplicated.any():
        raise ValueError("Descendant safeguard config contains duplicated seed/subtree pairs")
    rules: list[DescendantReviewRule] = []
    for row in frame.to_dict("records"):
        rule = DescendantReviewRule(
            seed_term_id=clean_text(row["seed_term_id"]),
            review_subtree_root_id=clean_text(row["review_subtree_root_id"]),
            review_label=clean_text(row["review_label"]),
            review_reason=clean_text(row["review_reason"]),
            notes=clean_text(row["notes"]),
        )
        if not all(
            [rule.seed_term_id, rule.review_subtree_root_id, rule.review_label, rule.review_reason]
        ):
            raise ValueError("Descendant safeguard config contains an incomplete rule")
        rules.append(rule)
    return rules


def load_descendant_context_review_terms(
    path: Path,
) -> list[DescendantContextReviewTerm]:
    if not path.exists():
        raise FileNotFoundError(f"Missing descendant context-review config: {path}")
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).fillna("")
    missing = sorted(CONTEXT_COLUMNS - set(frame.columns))
    if missing:
        raise ValueError(
            "Descendant context-review config missing column(s): " + ", ".join(missing)
        )
    if frame["term_id"].duplicated().any():
        raise ValueError("Descendant context-review config contains duplicated term IDs")
    terms: list[DescendantContextReviewTerm] = []
    for row in frame.to_dict("records"):
        include = clean_text(row["include_descendants"]).lower()
        if include not in {"yes", "no"}:
            raise ValueError("include_descendants must be yes or no in context-review config")
        term = DescendantContextReviewTerm(
            term_id=clean_text(row["term_id"]),
            context_label=clean_text(row["context_label"]),
            review_seed_term_ids=tuple(
                token.strip()
                for token in clean_text(row["review_seed_term_ids"]).split(";")
                if token.strip()
            ),
            include_descendants=include == "yes",
            notes=clean_text(row["notes"]),
        )
        if not term.term_id or not term.context_label or not term.review_seed_term_ids:
            raise ValueError("Descendant context-review config contains an incomplete term")
        terms.append(term)
    return terms


def review_rule_for_match(
    *,
    seed_term_id: str,
    observed_term_id: str,
    observed_ancestors: Iterable[str],
    rules: Iterable[DescendantReviewRule],
    canonicalize: Callable[[str], str] = lambda value: value,
) -> DescendantReviewRule | None:
    canonical_seed = canonicalize(seed_term_id)
    canonical_observed = canonicalize(observed_term_id)
    canonical_ancestors = {canonicalize(value) for value in observed_ancestors}
    for rule in rules:
        if canonicalize(rule.seed_term_id) != canonical_seed:
            continue
        root = canonicalize(rule.review_subtree_root_id)
        if canonical_observed == root or root in canonical_ancestors:
            return rule
    return None


def context_rules_for_observed_term(
    *,
    observed_term_id: str,
    observed_ancestors: Iterable[str],
    seed_term_id: str,
    rules: Iterable[DescendantContextReviewTerm],
    canonicalize: Callable[[str], str] = lambda value: value,
) -> list[DescendantContextReviewTerm]:
    canonical_observed = canonicalize(observed_term_id)
    canonical_ancestors = {canonicalize(value) for value in observed_ancestors}
    canonical_seed = canonicalize(seed_term_id)
    matched: list[DescendantContextReviewTerm] = []
    for rule in rules:
        allowed_seeds = {canonicalize(value) for value in rule.review_seed_term_ids}
        if canonical_seed not in allowed_seeds:
            continue
        root = canonicalize(rule.term_id)
        if canonical_observed == root or (
            rule.include_descendants and root in canonical_ancestors
        ):
            matched.append(rule)
    return matched


def configured_strict_match(match: Mapping[str, Any]) -> bool:
    return (
        clean_text(match.get("seed_strictness")) == "strict"
        and clean_text(match.get("seed_classification_use")) == "main_flag"
    )


def effective_strict_match(match: Mapping[str, Any]) -> bool:
    return configured_strict_match(match) and not truthy(
        match.get("strict_descendant_safeguard_review")
    )


def partition_strict_matches(
    matches: Iterable[Mapping[str, Any]],
) -> tuple[list[Mapping[str, Any]], list[Mapping[str, Any]]]:
    effective: list[Mapping[str, Any]] = []
    review_only: list[Mapping[str, Any]] = []
    for match in matches:
        if effective_strict_match(match):
            effective.append(match)
        elif configured_strict_match(match) and truthy(
            match.get("strict_descendant_safeguard_review")
        ):
            review_only.append(match)
    return effective, review_only
