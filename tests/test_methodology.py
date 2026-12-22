from __future__ import annotations

import importlib
import json
from pathlib import Path
import sys
import tempfile
import unittest

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from cell_cycle_descendant_safeguard import (  # noqa: E402
    DescendantReviewRule,
    configured_strict_match,
    effective_strict_match,
    partition_strict_matches,
    review_rule_for_match,
)
from go_ontology import load_reference, parse_go_basic, verify_ontology_file  # noqa: E402

unified = importlib.import_module("03_build_unified_evidence")


DNA_DAMAGE_RULE = DescendantReviewRule(
    seed_term_id="GO:0006260",
    review_subtree_root_id="GO:0006301",
    review_label="dna_damage_tolerance_and_translesion",
    review_reason="dna_replication_descendant_nonproliferative_review",
    notes="test",
)
MITO_RULE = DescendantReviewRule(
    seed_term_id="GO:0006260",
    review_subtree_root_id="GO:0006264",
    review_label="mitochondrial_dna_replication",
    review_reason="dna_replication_descendant_nonproliferative_review",
    notes="test",
)


def strict_match(seed: str, safeguard: bool = False) -> dict[str, str]:
    return {
        "seed_term_id": seed,
        "seed_strictness": "strict",
        "seed_classification_use": "main_flag",
        "strict_descendant_safeguard_review": str(safeguard),
    }


class DnaReplicationSafeguardTests(unittest.TestCase):
    def test_damage_tolerance_descendant_alone_is_review_only(self) -> None:
        rule = review_rule_for_match(
            seed_term_id="GO:0006260",
            observed_term_id="GO:0019985",
            observed_ancestors={"GO:0006301", "GO:0006260"},
            rules=[DNA_DAMAGE_RULE, MITO_RULE],
        )
        self.assertEqual(rule, DNA_DAMAGE_RULE)
        match = strict_match("GO:0006260", safeguard=True)
        self.assertTrue(configured_strict_match(match))
        self.assertFalse(effective_strict_match(match))

    def test_mitochondrial_replication_alone_is_review_only(self) -> None:
        rule = review_rule_for_match(
            seed_term_id="GO:0006260",
            observed_term_id="GO:0006264",
            observed_ancestors={"GO:0006260"},
            rules=[DNA_DAMAGE_RULE, MITO_RULE],
        )
        self.assertEqual(rule, MITO_RULE)
        effective, review = partition_strict_matches(
            [strict_match("GO:0006260", safeguard=True)]
        )
        self.assertEqual(effective, [])
        self.assertEqual(len(review), 1)

    def test_independent_mitotic_evidence_preserves_strict(self) -> None:
        effective, review = partition_strict_matches(
            [
                strict_match("GO:0006260", safeguard=True),
                strict_match("GO:0000278", safeguard=False),
            ]
        )
        self.assertEqual([match["seed_term_id"] for match in effective], ["GO:0000278"])
        self.assertEqual(len(review), 1)


class ReferenceTests(unittest.TestCase):
    def test_pinned_go_reference_verifies_and_parses(self) -> None:
        reference = load_reference(ROOT / "config/go_ontology_reference.tsv")
        path = ROOT / "data/reference/go/go-basic.obo"
        metadata = verify_ontology_file(path, reference)
        ontology = parse_go_basic(path, reference.traversed_relations)
        self.assertEqual(metadata["verification_status"], "passed")
        self.assertEqual(ontology.data_version, reference.release)
        self.assertIsNotNone(ontology.term("GO:0007049"))


class UniProtEnsemblMappingTests(unittest.TestCase):
    def test_structured_gene_id_is_extracted_without_symbol_inference(self) -> None:
        cache_record = {
            "accession": "PTEST1",
            "status": "ok",
            "payload": {
                "primaryAccession": "PTEST1",
                "uniProtKBCrossReferences": [
                    {
                        "database": "Ensembl",
                        "properties": [
                            {"key": "ProteinId", "value": "ENSP000001"},
                            {"key": "GeneId", "value": "ENSG000001.7"},
                            {"key": "TranscriptId", "value": "ENST000001.5"},
                        ],
                    }
                ],
            },
        }
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "cache.jsonl"
            path.write_text(json.dumps(cache_record) + "\n", encoding="utf-8")
            mapping = unified.uniprot_ensembl_mapping(path)
        self.assertEqual(len(mapping), 1)
        self.assertEqual(mapping.iloc[0]["ensembl_gene_id"], "ENSG000001")
        self.assertEqual(
            mapping.iloc[0]["mapping_source"],
            "UniProtKB structured Ensembl cross-reference",
        )

    def test_multi_accession_group_is_not_forced_to_one_gene(self) -> None:
        rows = pd.DataFrame(
            [{"accession_tokens": "P1;P2"}, {"accession_tokens": "P3"}]
        )
        mapping = pd.DataFrame(
            [
                {"input_accession": "P1", "ensembl_gene_id": "ENSG1"},
                {"input_accession": "P2", "ensembl_gene_id": "ENSG2"},
            ]
        )
        result = unified.append_group_ensembl(rows, mapping, common_gene_ids={"ENSG1"})
        self.assertEqual(result.iloc[0]["ensembl_gene_ids"], "ENSG1;ENSG2")
        self.assertEqual(
            result.iloc[0]["ensembl_mapping_status"],
            "complete_multiple_ensembl_genes",
        )
        self.assertEqual(result.iloc[1]["ensembl_mapping_status"], "unmapped")
        self.assertEqual(
            result.iloc[0]["common_transcriptome_ensembl_gene_ids"], "ENSG1"
        )
        self.assertEqual(
            result.iloc[0]["common_transcriptome_mapping_status"],
            "unique_common_transcriptome_gene",
        )


if __name__ == "__main__":
    unittest.main()
