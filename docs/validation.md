# Release validation

The clean export was validated on 22 December 2026 using the pinned environment
and private copies of the nine exact input files and 309 frozen annotation
files, staged outside the public checkout. All 14 offline stages, script
compilation, 11 original tests and 10 public/synthetic tests passed.

All 100,669 row IDs match the verified November delivery. There are zero
differences in final decisions, classifier review flags or review partitions:
5,067 rows are excluded and 95,602 retained. Every final annotated scientific
column matches; only the normalized input `source_file` paths differ. The
source comparison verifies 14 byte-identical files and five files with only
the documented administrative labels/notes changed. Dataset selection
parameters are unchanged.

The replay recorded zero Python network attempts and preserved every staged
input/snapshot hash. The existing source and upstream projects, including their
Git HEADs and pre-existing working-tree states, were verified unchanged.

The public inventory was scanned for private paths, recipient metadata,
credential patterns, private sharing URLs, experimental files, results and
annotation-cache files. Full private replay logs, comparison tables and
original-project manifests are excluded from publication.

Aggregate checks are recorded in `reproducibility/validation.json`; no row-level
experimental data or results are included. `SOURCE_SHA256SUMS` identifies the
public files distributed in this release.
