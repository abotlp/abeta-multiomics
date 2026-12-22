#!/usr/bin/env python3
"""Fetch current human Ensembl gene identity and GO annotations via BioMart."""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from io import StringIO
from pathlib import Path
from typing import Iterable
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd


ENSEMBL_RELEASE = "115"
BIOMART_URL = "https://sep2025.archive.ensembl.org/biomart/martservice"
ENSEMBL_SOFTWARE_URL = "https://sep2025.rest.ensembl.org/info/software?content-type=application/json"
DATASET = "hsapiens_gene_ensembl"
TRANSIENT_STATUS = {408, 429, 500, 502, 503, 504}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--canonical-dir", type=Path, default=Path("data/interim/canonical")
    )
    parser.add_argument(
        "--external-dir", type=Path, default=Path("data/external/ensembl")
    )
    parser.add_argument("--qc-dir", type=Path, default=Path("results/qc/ensembl"))
    parser.add_argument("--batch-size", type=int, default=200)
    parser.add_argument("--sleep-seconds", type=float, default=0.25)
    parser.add_argument("--retries", type=int, default=7)
    parser.add_argument("--timeout-seconds", type=float, default=90.0)
    parser.add_argument(
        "--fetch",
        action="store_true",
        help="Fetch annotations. Without this flag, only the request plan is written.",
    )
    return parser.parse_args()


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def chunks(values: list[str], size: int) -> Iterable[list[str]]:
    for start in range(0, len(values), size):
        yield values[start : start + size]


def collect_gene_ids(canonical_dir: Path) -> tuple[list[str], pd.DataFrame]:
    occurrences: list[dict[str, str]] = []
    paths = sorted(canonical_dir.glob("transcriptomics_*.tsv"))
    if not paths:
        raise FileNotFoundError(f"No canonical transcriptomics tables in {canonical_dir}")
    for path in paths:
        frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
        required = {"dataset_id", "cell_line", "gene_id", "row_id"}
        missing = sorted(required - set(frame.columns))
        if missing:
            raise ValueError(f"{path} missing columns: {', '.join(missing)}")
        for row in frame.loc[:, ["dataset_id", "cell_line", "row_id", "gene_id"]].to_dict("records"):
            gene_id = row["gene_id"].split(".", 1)[0]
            occurrences.append({**row, "gene_id": gene_id})
    occurrence_frame = pd.DataFrame(occurrences)
    gene_ids = sorted(set(occurrence_frame["gene_id"]))
    return gene_ids, occurrence_frame


def biomart_xml(gene_ids: list[str], attributes: list[str]) -> str:
    attribute_xml = "".join(f'<Attribute name="{name}" />' for name in attributes)
    values = ",".join(gene_ids)
    return (
        '<?xml version="1.0" encoding="UTF-8"?>'
        '<!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="0" '
        'uniqueRows="1" count="" datasetConfigVersion="0.6" completionStamp="1">'
        f'<Dataset name="{DATASET}" interface="default">'
        f'<Filter name="ensembl_gene_id" value="{values}"/>'
        f"{attribute_xml}"
        "</Dataset></Query>"
    )


def request_bytes(
    request: Request, *, retries: int, timeout_seconds: float, label: str
) -> bytes:
    for attempt in range(retries + 1):
        try:
            with urlopen(request, timeout=timeout_seconds) as response:
                return response.read()
        except HTTPError as exc:
            if exc.code not in TRANSIENT_STATUS or attempt >= retries:
                raise RuntimeError(f"{label} failed with HTTP {exc.code}") from exc
            time.sleep(min(60.0, 2.0 ** attempt))
        except URLError as exc:
            if attempt >= retries:
                raise RuntimeError(f"{label} failed: {exc}") from exc
            time.sleep(min(60.0, 2.0 ** attempt))
    raise AssertionError("unreachable retry state")


def query_biomart(
    gene_ids: list[str],
    attributes: list[str],
    *,
    retries: int,
    timeout_seconds: float,
) -> pd.DataFrame:
    query = biomart_xml(gene_ids, attributes)
    request = Request(
        f"{BIOMART_URL}?{urlencode({'query': query})}",
        headers={
            "User-Agent": "abeta-multiomics/1.0 contact:local-research-pipeline",
        },
        method="GET",
    )
    raw = request_bytes(
        request,
        retries=retries,
        timeout_seconds=timeout_seconds,
        label=f"BioMart {attributes}",
    ).decode("utf-8")
    lines = raw.splitlines()
    if not lines or lines[-1].strip() != "[success]":
        preview = raw[:500].replace("\n", " ")
        raise RuntimeError(f"BioMart response lacked completion stamp: {preview}")
    data_lines = lines[:-1]
    if not data_lines:
        return pd.DataFrame(columns=attributes)
    return pd.read_csv(
        StringIO("\n".join(data_lines)),
        sep="\t",
        names=attributes,
        dtype=str,
        keep_default_na=False,
    )


def ensembl_release(*, retries: int, timeout_seconds: float) -> str:
    request = Request(
        ENSEMBL_SOFTWARE_URL,
        headers={"Accept": "application/json", "User-Agent": "abeta-multiomics/1.0"},
    )
    payload = json.loads(
        request_bytes(
            request,
            retries=retries,
            timeout_seconds=timeout_seconds,
            label="Ensembl release metadata",
        )
    )
    return str(payload.get("release", ""))


def run(args: argparse.Namespace) -> None:
    if args.batch_size < 1:
        raise ValueError("--batch-size must be positive")
    gene_ids, occurrences = collect_gene_ids(args.canonical_dir)
    args.external_dir.mkdir(parents=True, exist_ok=True)
    args.qc_dir.mkdir(parents=True, exist_ok=True)

    request_plan = pd.DataFrame(
        [
            {"metric": "unique_ensembl_gene_ids", "value": len(gene_ids)},
            {"metric": "row_occurrences", "value": len(occurrences)},
            {"metric": "batch_size", "value": args.batch_size},
            {
                "metric": "planned_batches_per_query_type",
                "value": (len(gene_ids) + args.batch_size - 1) // args.batch_size,
            },
            {"metric": "fetch_enabled", "value": args.fetch},
        ]
    )
    request_plan.to_csv(args.qc_dir / "ensembl_request_plan.tsv", sep="\t", index=False)
    occurrences.to_csv(
        args.external_dir / "transcript_gene_occurrences.tsv", sep="\t", index=False
    )
    if not args.fetch:
        return

    identity_frames: list[pd.DataFrame] = []
    go_frames: list[pd.DataFrame] = []
    batch_dir = args.external_dir / "biomart_batches"
    batch_dir.mkdir(parents=True, exist_ok=True)
    total_batches = (len(gene_ids) + args.batch_size - 1) // args.batch_size
    for batch_number, batch in enumerate(chunks(gene_ids, args.batch_size), start=1):
        identity_path = batch_dir / f"identity_{batch_number:04d}.tsv"
        go_path = batch_dir / f"go_{batch_number:04d}.tsv"
        if identity_path.exists():
            identity_batch = pd.read_csv(
                identity_path, sep="\t", dtype=str, keep_default_na=False
            )
        else:
            identity_batch = query_biomart(
                batch,
                ["ensembl_gene_id", "external_gene_name", "gene_biotype"],
                retries=args.retries,
                timeout_seconds=args.timeout_seconds,
            )
            identity_batch.to_csv(identity_path, sep="\t", index=False)
        identity_frames.append(identity_batch)
        time.sleep(args.sleep_seconds)
        if go_path.exists():
            go_batch = pd.read_csv(go_path, sep="\t", dtype=str, keep_default_na=False)
        else:
            go_batch = query_biomart(
                batch,
                ["ensembl_gene_id", "go_id"],
                retries=args.retries,
                timeout_seconds=args.timeout_seconds,
            )
            go_batch.to_csv(go_path, sep="\t", index=False)
        go_frames.append(go_batch)
        time.sleep(args.sleep_seconds)
        print(
            f"Completed Ensembl batch {batch_number}/{total_batches}: "
            f"identity_rows={len(identity_batch)} go_rows={len(go_batch)}",
            flush=True,
        )

    identity = pd.concat(identity_frames, ignore_index=True).drop_duplicates()
    go = pd.concat(go_frames, ignore_index=True).drop_duplicates()
    go = go.loc[go["go_id"].str.fullmatch(r"GO:[0-9]{7}", na=False)].copy()
    identity.to_csv(args.external_dir / "ensembl_gene_identity.tsv", sep="\t", index=False)
    go.to_csv(args.external_dir / "ensembl_gene_go.tsv", sep="\t", index=False)

    mapped = set(identity["ensembl_gene_id"])
    unmapped = sorted(set(gene_ids) - mapped)
    pd.DataFrame({"ensembl_gene_id": unmapped}).to_csv(
        args.qc_dir / "ensembl_unmapped_gene_ids.tsv", sep="\t", index=False
    )
    release = ensembl_release(retries=args.retries, timeout_seconds=args.timeout_seconds)
    metadata = pd.DataFrame(
        [
            {
                "source": "Ensembl BioMart",
                "dataset": DATASET,
                "release": release,
                "configured_release": ENSEMBL_RELEASE,
                "biomart_url": BIOMART_URL,
                "software_metadata_url": ENSEMBL_SOFTWARE_URL,
                "retrieved_at_utc": now_utc(),
                "identity_rows": len(identity),
                "go_rows": len(go),
                "requested_gene_ids": len(gene_ids),
                "mapped_gene_ids": len(mapped),
                "unmapped_gene_ids": len(unmapped),
            }
        ]
    )
    if release != ENSEMBL_RELEASE:
        raise AssertionError(
            f"Ensembl endpoint reported release {release}, expected {ENSEMBL_RELEASE}"
        )
    metadata.to_csv(args.external_dir / "ensembl_reference_metadata.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run(parse_args())
