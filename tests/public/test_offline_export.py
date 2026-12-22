from pathlib import Path
import csv
import hashlib
import importlib
import json
import os
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/'tools'))
sys.path.insert(0, str(ROOT/'scripts'))
sys.path.insert(0, str(ROOT/'tests'))
import reproduce_offline as runner
from test_methodology import DnaReplicationSafeguardTests, UniProtEnsemblMappingTests


class OfflineExportTests(unittest.TestCase):
    def test_scientific_files_match_export_manifest(self):
        runner.verify_manifest(ROOT, ROOT/'reproducibility/scientific_source.tsv')

    def test_missing_and_corrupt_snapshot_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            manifest = base/'manifest.tsv'
            manifest.write_text('path\tbytes\tsha256\nsnapshot\t3\t'+hashlib.sha256(b'abc').hexdigest()+'\n')
            with self.assertRaisesRegex(runner.ValidationError, 'Missing'):
                runner.verify_manifest(base, manifest)
            (base/'snapshot').write_bytes(b'bad')
            with self.assertRaisesRegex(runner.ValidationError, 'Checksum'):
                runner.verify_manifest(base, manifest)
            (base/'snapshot').write_bytes(b'abc')
            self.assertEqual(runner.verify_manifest(base, manifest), ['snapshot'])

    def test_workspace_reuse_and_repository_overlap_rejected(self):
        with self.assertRaises(runner.ValidationError):
            runner.check_workspace(ROOT, ROOT)
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            (base/'data').mkdir()
            (base/'results').mkdir()
            with self.assertRaisesRegex(runner.ValidationError, 'Fresh workspace'):
                runner.check_workspace(base, ROOT)

    def test_network_is_blocked_before_resolution(self):
        with tempfile.TemporaryDirectory() as tmp:
            base = Path(tmp)
            probe = base/'probe.py'
            probe.write_text("import socket\nsocket.getaddrinfo('example.invalid', 443)\n")
            log = base/'network.jsonl'
            env = dict(os.environ, ABETA_NETWORK_LOG=str(log))
            result = subprocess.run([sys.executable, str(ROOT/'tools/offline_entry.py'), str(probe)],
                                    env=env, capture_output=True, text=True)
            self.assertNotEqual(result.returncode, 0)
            self.assertIn('Network access disabled', result.stderr)
            self.assertEqual(json.loads(log.read_text())['event'], 'socket.getaddrinfo')

    def test_synthetic_protein_group_preserves_multiple_genes(self):
        import pandas as pd
        unified = importlib.import_module('03_build_unified_evidence')
        mapping = unified.uniprot_ensembl_mapping(ROOT/'tests/fixtures/uniprot_minimal.jsonl')
        result = unified.append_group_ensembl(
            pd.DataFrame([{'accession_tokens': 'PTEST1;PTEST2'}]),
            mapping, common_gene_ids={'ENSG000001'})
        self.assertEqual(result.iloc[0]['ensembl_gene_ids'], 'ENSG000001;ENSG000002')
        self.assertEqual(result.iloc[0]['ensembl_mapping_status'], 'complete_multiple_ensembl_genes')
        self.assertEqual(result.iloc[0]['common_transcriptome_ensembl_gene_ids'], 'ENSG000001')


if __name__ == '__main__':
    unittest.main()
