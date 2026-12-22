#!/usr/bin/env python3
"""Minimal, dependency-free GO basic OBO parsing and provenance validation."""

from __future__ import annotations

from dataclasses import dataclass
import hashlib
from pathlib import Path
from typing import Any, Iterable

import pandas as pd


REFERENCE_COLUMNS = {
    "ontology_name",
    "release",
    "source_url",
    "local_path",
    "sha256",
    "bytes",
    "retrieved_at_utc",
    "traversed_relations",
}
DEFAULT_RELATIONS = ("is_a", "part_of")


def clean_text(value: Any) -> str:
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    return str(value).strip()


@dataclass(frozen=True)
class OntologyReference:
    ontology_name: str
    release: str
    source_url: str
    local_path: str
    sha256: str
    bytes: int
    retrieved_at_utc: str
    traversed_relations: tuple[str, ...]
    notes: str


@dataclass(frozen=True)
class GoTerm:
    term_id: str
    name: str
    namespace: str
    parents: tuple[str, ...]
    alt_ids: tuple[str, ...]
    is_obsolete: bool


@dataclass(frozen=True)
class GoOntology:
    data_version: str
    terms: dict[str, GoTerm]
    canonical_ids: dict[str, str]

    def canonical_id(self, term_id: str) -> str:
        return self.canonical_ids.get(term_id, term_id)

    def term(self, term_id: str) -> GoTerm | None:
        return self.terms.get(self.canonical_id(term_id))


def load_reference(path: Path) -> OntologyReference:
    if not path.exists():
        raise FileNotFoundError(f"Missing GO ontology reference metadata: {path}")
    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False).fillna("")
    missing = sorted(REFERENCE_COLUMNS - set(frame.columns))
    if missing:
        raise ValueError(
            f"GO ontology reference metadata is missing column(s): {', '.join(missing)}"
        )
    if len(frame) != 1:
        raise ValueError(f"GO ontology reference metadata must contain exactly one row: {path}")
    row = frame.iloc[0]
    relations = tuple(
        token.strip()
        for token in clean_text(row["traversed_relations"]).split(";")
        if token.strip()
    )
    if not relations:
        raise ValueError("GO ontology traversed_relations must not be empty")
    unsupported = sorted(set(relations) - set(DEFAULT_RELATIONS))
    if unsupported:
        raise ValueError(
            "Unsupported GO traversal relation(s): " + ", ".join(unsupported)
        )
    return OntologyReference(
        ontology_name=clean_text(row["ontology_name"]),
        release=clean_text(row["release"]),
        source_url=clean_text(row["source_url"]),
        local_path=clean_text(row["local_path"]),
        sha256=clean_text(row["sha256"]).lower(),
        bytes=int(clean_text(row["bytes"])),
        retrieved_at_utc=clean_text(row["retrieved_at_utc"]),
        traversed_relations=relations,
        notes=clean_text(row.get("notes", "")),
    )


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_ontology_file(path: Path, reference: OntologyReference) -> dict[str, str]:
    if not path.exists():
        raise FileNotFoundError(
            f"Missing required GO ontology: {path}. Run "
            "scripts/25_fetch_go_basic_ontology.py; descendant expansion cannot "
            "fall back to keyword matching."
        )
    actual_bytes = path.stat().st_size
    actual_sha256 = file_sha256(path)
    if actual_bytes != reference.bytes or actual_sha256 != reference.sha256:
        raise ValueError(
            f"GO ontology verification failed for {path}: expected "
            f"{reference.bytes} bytes and SHA256 {reference.sha256}, found "
            f"{actual_bytes} bytes and SHA256 {actual_sha256}."
        )
    return {
        "ontology_name": reference.ontology_name,
        "configured_release": reference.release,
        "source_url": reference.source_url,
        "local_path": str(path),
        "expected_sha256": reference.sha256,
        "actual_sha256": actual_sha256,
        "expected_bytes": str(reference.bytes),
        "actual_bytes": str(actual_bytes),
        "retrieved_at_utc": reference.retrieved_at_utc,
        "traversed_relations": ";".join(reference.traversed_relations),
        "verification_status": "passed",
        "notes": reference.notes,
    }


def _finish_term(raw: dict[str, Any], terms: dict[str, GoTerm]) -> None:
    term_id = clean_text(raw.get("id"))
    if not term_id:
        return
    terms[term_id] = GoTerm(
        term_id=term_id,
        name=clean_text(raw.get("name")),
        namespace=clean_text(raw.get("namespace")),
        parents=tuple(dict.fromkeys(raw.get("parents", []))),
        alt_ids=tuple(dict.fromkeys(raw.get("alt_ids", []))),
        is_obsolete=clean_text(raw.get("is_obsolete")).lower() == "true",
    )


def parse_go_basic(path: Path, relations: Iterable[str] = DEFAULT_RELATIONS) -> GoOntology:
    allowed_relations = set(relations)
    terms: dict[str, GoTerm] = {}
    data_version = ""
    current: dict[str, Any] | None = None

    with path.open("r", encoding="utf-8", errors="strict") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not data_version and line.startswith("data-version:"):
                data_version = line.split(":", 1)[1].strip()
            if line == "[Term]":
                if current is not None:
                    _finish_term(current, terms)
                current = {"parents": [], "alt_ids": []}
                continue
            if line.startswith("["):
                if current is not None:
                    _finish_term(current, terms)
                current = None
                continue
            if current is None or not line or line.startswith("!"):
                continue
            if line.startswith("id:"):
                current["id"] = line.split(":", 1)[1].strip()
            elif line.startswith("name:"):
                current["name"] = line.split(":", 1)[1].strip()
            elif line.startswith("namespace:"):
                current["namespace"] = line.split(":", 1)[1].strip()
            elif line.startswith("alt_id:"):
                current["alt_ids"].append(line.split(":", 1)[1].strip())
            elif line.startswith("is_obsolete:"):
                current["is_obsolete"] = line.split(":", 1)[1].strip()
            elif "is_a" in allowed_relations and line.startswith("is_a:"):
                parent = line.split(":", 1)[1].split("!", 1)[0].strip().split()[0]
                current["parents"].append(parent)
            elif line.startswith("relationship:"):
                fields = line.split("!", 1)[0].split()
                if len(fields) >= 3 and fields[1] in allowed_relations:
                    current["parents"].append(fields[2])
        if current is not None:
            _finish_term(current, terms)

    if not data_version or not terms:
        raise ValueError(f"Could not parse GO data-version/terms from {path}")
    canonical_ids = {term_id: term_id for term_id in terms}
    for term in terms.values():
        for alt_id in term.alt_ids:
            canonical_ids[alt_id] = term.term_id
    return GoOntology(
        data_version=data_version,
        terms=terms,
        canonical_ids=canonical_ids,
    )


def ancestor_ids(ontology: GoOntology) -> dict[str, frozenset[str]]:
    """Return transitive is_a/part_of ancestors for each non-obsolete GO term."""

    cache: dict[str, frozenset[str]] = {}
    visiting: set[str] = set()

    def visit(term_id: str) -> frozenset[str]:
        canonical = ontology.canonical_id(term_id)
        if canonical in cache:
            return cache[canonical]
        if canonical in visiting:
            raise ValueError(f"Cycle detected in pinned go-basic ontology at {canonical}")
        visiting.add(canonical)
        term = ontology.terms.get(canonical)
        ancestors: set[str] = set()
        if term is not None:
            for parent_id in term.parents:
                parent = ontology.canonical_id(parent_id)
                ancestors.add(parent)
                ancestors.update(visit(parent))
        visiting.remove(canonical)
        cache[canonical] = frozenset(ancestors)
        return cache[canonical]

    for term_id, term in ontology.terms.items():
        if not term.is_obsolete:
            visit(term_id)
    return cache
