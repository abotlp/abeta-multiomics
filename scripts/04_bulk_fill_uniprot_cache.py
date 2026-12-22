#!/usr/bin/env python3
"""Fill missing UniProt cache entries with resumable official batch searches."""

from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Iterable
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import Request, urlopen

import pandas as pd


SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
TRANSIENT_STATUS = {408, 429, 500, 502, 503, 504}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--requests",
        type=Path,
        default=Path("data/interim/uniprot/uniprot_accession_requests.tsv"),
    )
    parser.add_argument(
        "--cache",
        type=Path,
        default=Path("data/external/uniprot/uniprot_accession_cache.jsonl"),
    )
    parser.add_argument("--qc-dir", type=Path, default=Path("results/qc/uniprot"))
    parser.add_argument("--batch-size", type=int, default=50)
    parser.add_argument("--sleep-seconds", type=float, default=0.2)
    parser.add_argument("--retries", type=int, default=5)
    parser.add_argument("--timeout-seconds", type=float, default=90.0)
    return parser.parse_args()


def now_utc() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def chunks(values: list[str], size: int) -> Iterable[list[str]]:
    for start in range(0, len(values), size):
        yield values[start : start + size]


def load_cache(path: Path) -> dict[str, dict[str, Any]]:
    cache: dict[str, dict[str, Any]] = {}
    if not path.exists():
        return cache
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                record = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ValueError(f"Malformed cache line {line_number}: {exc}") from exc
            accession = str(record.get("accession") or "").strip()
            if accession:
                cache[accession] = record
    return cache


def append_records(path: Path, records: list[dict[str, Any]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as handle:
        for record in records:
            handle.write(json.dumps(record, sort_keys=True) + "\n")
        handle.flush()


def query_batch(batch: list[str], *, retries: int, timeout_seconds: float) -> list[dict[str, Any]]:
    query = "(" + " OR ".join(f"accession:{accession}" for accession in batch) + ")"
    url = SEARCH_URL + "?" + urlencode(
        {"query": query, "format": "json", "size": max(100, len(batch) * 2)}
    )
    request = Request(
        url,
        headers={
            "Accept": "application/json",
            "User-Agent": "abeta-multiomics/1.0 contact:local-research-pipeline",
        },
    )
    for attempt in range(retries + 1):
        try:
            with urlopen(request, timeout=timeout_seconds) as response:
                payload = json.loads(response.read().decode("utf-8"))
                results = payload.get("results")
                if not isinstance(results, list):
                    raise RuntimeError("UniProt search response has no results list")
                return [entry for entry in results if isinstance(entry, dict)]
        except HTTPError as exc:
            if exc.code not in TRANSIENT_STATUS or attempt >= retries:
                raise RuntimeError(f"UniProt batch search failed with HTTP {exc.code}") from exc
        except (URLError, TimeoutError, json.JSONDecodeError) as exc:
            if attempt >= retries:
                raise RuntimeError(f"UniProt batch search failed: {exc}") from exc
        time.sleep(min(60.0, 2.0**attempt))
    raise AssertionError("unreachable retry state")


def match_payloads(batch: list[str], payloads: list[dict[str, Any]]) -> dict[str, dict[str, Any]]:
    requested = set(batch)
    matched: dict[str, dict[str, Any]] = {}
    for payload in payloads:
        aliases = {
            str(payload.get("primaryAccession") or "").strip(),
            *(
                str(value).strip()
                for value in payload.get("secondaryAccessions") or []
                if str(value).strip()
            ),
        }
        for accession in requested & aliases:
            if accession in matched and matched[accession].get("primaryAccession") != payload.get(
                "primaryAccession"
            ):
                raise ValueError(f"Multiple UniProt entries matched requested accession {accession}")
            matched[accession] = payload
    return matched


def run(args: argparse.Namespace) -> None:
    if args.batch_size < 1 or args.batch_size > 100:
        raise ValueError("--batch-size must be between 1 and 100")
    request_frame = pd.read_csv(args.requests, sep="\t", dtype=str, keep_default_na=False)
    required = {"accession", "include_in_uniprot_request"}
    missing_columns = sorted(required - set(request_frame.columns))
    if missing_columns:
        raise ValueError("Request table missing columns: " + ", ".join(missing_columns))
    requested = sorted(
        request_frame.loc[
            request_frame["include_in_uniprot_request"].str.lower().eq("true"), "accession"
        ].tolist()
    )
    cache = load_cache(args.cache)
    initial_cached = len(set(requested) & set(cache))
    missing = [accession for accession in requested if accession not in cache]
    total_batches = (len(missing) + args.batch_size - 1) // args.batch_size
    unmatched: list[str] = []
    fetched = 0

    for batch_number, batch in enumerate(chunks(missing, args.batch_size), start=1):
        payloads = query_batch(
            batch, retries=args.retries, timeout_seconds=args.timeout_seconds
        )
        matched = match_payloads(batch, payloads)
        records = [
            {
                "accession": accession,
                "status": "ok",
                "http_status": 200,
                "fetched_at": now_utc(),
                "fetch_method": "uniprotkb_search_batch",
                "payload": matched[accession],
            }
            for accession in batch
            if accession in matched
        ]
        append_records(args.cache, records)
        fetched += len(records)
        batch_unmatched = [accession for accession in batch if accession not in matched]
        unmatched.extend(batch_unmatched)
        print(
            f"Completed UniProt batch {batch_number}/{total_batches}: "
            f"requested={len(batch)} matched={len(records)} unmatched={len(batch_unmatched)}",
            flush=True,
        )
        time.sleep(args.sleep_seconds)

    final_cache = load_cache(args.cache)
    final_cached = len(set(requested) & set(final_cache))
    still_missing = [accession for accession in requested if accession not in final_cache]
    args.qc_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"accession": still_missing}).to_csv(
        args.qc_dir / "uniprot_bulk_unmatched_accessions.tsv", sep="\t", index=False
    )
    pd.DataFrame(
        [
            {"metric": "requested_accessions", "value": len(requested)},
            {"metric": "initial_cached_accessions", "value": initial_cached},
            {"metric": "missing_before_bulk_fetch", "value": len(missing)},
            {"metric": "bulk_records_fetched", "value": fetched},
            {"metric": "final_cached_accessions", "value": final_cached},
            {"metric": "still_missing_after_bulk_fetch", "value": len(still_missing)},
        ]
    ).to_csv(args.qc_dir / "uniprot_bulk_fetch_summary.tsv", sep="\t", index=False)


if __name__ == "__main__":
    run(parse_args())
