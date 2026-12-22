from __future__ import annotations

from pathlib import Path
import unittest

from openpyxl import load_workbook
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]


class FinalOutputIntegrityTests(unittest.TestCase):
    def test_validation_has_no_failures_and_only_sample_metadata_pending(self) -> None:
        frame = pd.read_csv(
            ROOT / "results/qc/final_validation.tsv",
            sep="\t",
            dtype=str,
            keep_default_na=False,
        )
        self.assertFalse(frame["status"].eq("FAIL").any())
        pending = frame.loc[frame["status"].eq("PENDING")]
        self.assertEqual(len(pending), 1)
        self.assertEqual(pending.iloc[0]["scope"], "proteomics_sample_metadata")
        self.assertIn("18 intensity columns", pending.iloc[0]["details"])

    def test_final_row_partition_totals(self) -> None:
        summary = pd.read_csv(
            ROOT / "results/qc/final_export_summary.tsv", sep="\t"
        )
        metric = summary.pivot(index="dataset_id", columns="metric", values="value")
        self.assertEqual(int(metric["input_rows"].sum()), 100669)
        self.assertEqual(int(metric["strict_excluded_rows"].sum()), 5067)
        self.assertEqual(int(metric["borderline_cell_cycle_review_rows"].sum()), 338)
        self.assertEqual(int(metric["broad_annotations_kept_rows"].sum()), 3613)
        self.assertEqual(int(metric["identifier_mapping_review_rows"].sum()), 1259)
        self.assertEqual(int(metric["contaminant_review_rows"].sum()), 86)
        self.assertEqual(int(metric["abeta_context_review_rows"].sum()), 440)
        self.assertEqual(int(metric["cross_omics_consensus_review_rows"].sum()), 1129)
        self.assertEqual(int(metric["cross_omics_reconciled_rows"].sum()), 1606)
        self.assertEqual(int(metric["all_review_flag_rows"].sum()), 6865)
        self.assertEqual(int(metric["all_measurements_missing_rows"].sum()), 185)
        self.assertTrue(
            (
                metric["input_rows"]
                == metric["retained_rows"] + metric["strict_excluded_rows"]
            ).all()
        )

    def test_reference_and_mapping_coverage(self) -> None:
        ensembl = pd.read_csv(
            ROOT / "data/external/ensembl/ensembl_reference_metadata.tsv", sep="\t"
        ).iloc[0]
        self.assertEqual(str(ensembl["release"]), "115")
        self.assertEqual(int(ensembl["requested_gene_ids"]), 30345)
        self.assertEqual(int(ensembl["mapped_gene_ids"]), 29830)

        uniprot = pd.read_csv(
            ROOT / "results/qc/uniprot/uniprot_accession_mapping_summary.tsv",
            sep="\t",
        ).set_index("metric")["value"]
        self.assertEqual(int(uniprot["unique_accessions_requested"]), 10738)
        self.assertEqual(int(uniprot["accessions_mapped"]), 10738)
        self.assertEqual(int(uniprot["accession_failures"]), 0)

    def test_workbooks_are_readable_and_assay_specific(self) -> None:
        summary = pd.read_csv(
            ROOT / "results/qc/final_export_summary.tsv", sep="\t"
        )
        metric = summary.pivot(index="dataset_id", columns="metric", values="value")
        for dataset_id, counts in metric.iterrows():
            path = ROOT / "results/deliverables" / f"{dataset_id}_manuscript_cell_cycle_curated.xlsx"
            workbook = load_workbook(path, read_only=True, data_only=True)
            self.assertEqual(
                workbook.sheetnames,
                [
                    "summary",
                    "cell_cycle_filtered",
                    "excluded_cell_cycle",
                    "borderline_cell_cycle_review",
                    "broad_annotations_kept",
                    "identifier_mapping_review",
                    "contaminant_review",
                    "abeta_context_review",
                    "consensus_review",
                    "cross_omics_reconciled",
                ],
            )
            self.assertEqual(
                workbook["cell_cycle_filtered"].max_row - 1,
                int(counts["retained_rows"]),
            )
            self.assertEqual(
                workbook["excluded_cell_cycle"].max_row - 1,
                int(counts["strict_excluded_rows"]),
            )
            self.assertEqual(
                workbook["borderline_cell_cycle_review"].max_row - 1,
                int(counts["borderline_cell_cycle_review_rows"]),
            )
            self.assertEqual(
                workbook["broad_annotations_kept"].max_row - 1,
                int(counts["broad_annotations_kept_rows"]),
            )
            self.assertEqual(
                workbook["identifier_mapping_review"].max_row - 1,
                int(counts["identifier_mapping_review_rows"]),
            )
            self.assertEqual(
                workbook["contaminant_review"].max_row - 1,
                int(counts["contaminant_review_rows"]),
            )
            self.assertEqual(
                workbook["abeta_context_review"].max_row - 1,
                int(counts["abeta_context_review_rows"]),
            )
            self.assertEqual(
                workbook["consensus_review"].max_row - 1,
                int(counts["cross_omics_consensus_review_rows"]),
            )
            self.assertEqual(
                workbook["cross_omics_reconciled"].max_row - 1,
                int(counts["cross_omics_reconciled_rows"]),
            )
            review_partition_total = sum(
                workbook[sheet].max_row - 1
                for sheet in (
                    "borderline_cell_cycle_review",
                    "broad_annotations_kept",
                    "identifier_mapping_review",
                    "contaminant_review",
                    "abeta_context_review",
                    "consensus_review",
                )
            )
            self.assertEqual(review_partition_total, int(counts["all_review_flag_rows"]))
            headers = [cell.value for cell in next(workbook["cell_cycle_filtered"].iter_rows())]
            if dataset_id.startswith("transcriptomics_"):
                self.assertIn("gene_id", headers)
                self.assertNotIn("Protein.Group", headers)
                self.assertEqual(
                    len([value for value in headers if value and ("_CTL" in value or "_Ab42" in value)]),
                    6,
                )
            else:
                self.assertIn("Protein.Group", headers)
                self.assertIn("common_transcriptome_ensembl_gene_ids", headers)
                self.assertNotIn("gene_id", headers)
                self.assertEqual(
                    len([value for value in headers if value and str(value).startswith("Z:\\")]),
                    6,
                )
            workbook.close()

    def test_targeted_biological_audit_preserves_historical_decisions(self) -> None:
        path = (
            ROOT
            / "results/review/ABeta_2025_5uM_24h_targeted_biological_audit.xlsx"
        )
        workbook = load_workbook(path, read_only=True, data_only=True)
        self.assertEqual(
            workbook.sheetnames,
            [
                "summary",
                "discordance_summary",
                "gene_review",
                "row_review",
                "cross_omics_discordance",
                "feedback_examples",
            ],
        )
        workbook.close()

        summary = pd.read_excel(path, sheet_name="summary").set_index("metric")["value"]
        self.assertTrue(str(summary["historical_classifier_preserved"]).startswith("yes"))
        self.assertEqual(int(summary["feedback_examples_present"]), 4)
        examples = pd.read_excel(path, sheet_name="feedback_examples")
        self.assertEqual(set(examples["review_gene_symbol"]), {"TP53", "POLB", "ABCB1", "MSH2"})
        self.assertEqual(set(examples["final_decisions"]), {"retain_for_review"})

        discordance = pd.read_excel(path, sheet_name="discordance_summary")
        self.assertEqual(set(discordance["cell_line"]), {"HA", "HMC3", "SHSY5Y"})
        self.assertTrue((discordance["discordance_percent"] == 0).all())


if __name__ == "__main__":
    unittest.main()
