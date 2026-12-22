# Software provenance and export scope

Historical Aβ source commit: `a23578c8e169086c9891cd76e2f1ab4bc595545e`.
Upstream: [abotlp/h2o2-secretome](https://github.com/abotlp/h2o2-secretome), branch
`fix/final-bidirectional-secretome-classifier`, commit
`d28037a23ae8224ae3830d5e2dc0b2e80848a2ec`.

The accession mapper, GO/Reactome extractor, GO ontology parser and descendant
safeguard module match that upstream commit byte-for-byte. Seed-term parameters
are unchanged; a recipient reference in an explanatory note is normalized. The Aβ classifier adaptation changes paths/output names and
report wording; descendant configuration changes relative to upstream affect
notes. Aβ-specific input preparation, evidence combination, export/reconciliation
and biological audit are included as implemented in the historical Aβ commit.

This public repository starts fresh Git history. Historical source objects,
private metadata, delivery archives, outputs, annotation caches and
correspondence are excluded. Scientific logic, methodological parameters and
original test assertions are preserved and checksum-indexed. Recipient-related
filenames, metadata labels and explanatory notes are normalized for publication;
14 source files are byte-identical and five contain these administrative edits. Public additions are the
portable offline entry point/runner, exact dependency pins, synthetic tests,
checksum-only input/annotation manifests and corrected documentation. Dataset
paths use generic filenames, so output `source_file` provenance strings differ
from the private delivery paths; row identities, decisions, flags and scientific
measurements are preserved.

The verified runtime is captured in `environment.yml` and `requirements.txt`.
It is the environment used for successful replay, not an independently recorded
November execution lock. The published release/tag identifies this clean export;
the historical source SHA documents scientific provenance without importing
historical Git objects.
