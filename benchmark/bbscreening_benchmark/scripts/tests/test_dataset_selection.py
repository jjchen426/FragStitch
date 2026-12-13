"""Check native identity and geometry cases that change dataset membership.

Run with the existing chembio Python using unittest discovery in this directory.
Tests read existing native structures and metadata and write no experiment data.
"""

import json
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark_model"))

import select_dataset as selection


class DatasetSelectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        import yaml
        cls.config = yaml.safe_load((selection.HERE.parents[1] / 'shared/dataset_definitions/20261116_linear/dataset_config.yaml').read_text())
        base = selection.ROOT / 'doc/project/AFscreening/reports/data/20260923_pepset_diverse_targets'
        cls.metadata = {e['rcsb_id'].lower(): e for e in
                        json.loads((base / 'source/rcsb_metadata.json').read_text())['data']['entries']}
        cls.annotations = {r['complex_id']: r for r in selection.read_csv(base / 'targets.csv')}
        cls.source = Path(cls.config['dataset']['source_dir'])

    def native(self, cid):
        return selection.read_native_complex(self.source / f'{cid}.pdb', 'L')

    def mapping(self, cid):
        _, receptor, peptide = self.native(cid)
        return selection.entity_mapping(self.metadata[cid], self.annotations[cid],
                                        selection.sequence(receptor), selection.sequence(peptide))

    def test_repeated_entity_offset_keeps_native_positions(self):
        mapped = self.mapping('2v8c')
        self.assertEqual(mapped['entity_status'], 'resolved')
        self.assertTrue(mapped['peptide_entity_offset_ambiguous'])
        self.assertFalse(mapped['peptide_entity_contains_cys'])
        _, _, peptide = self.native('2v8c')
        windows = selection.native_windows('2v8c', peptide, set(range(len(peptide))),
                                           [5], selection.chain_qc(peptide))
        self.assertEqual(len(windows), len(peptide) - 4)
        self.assertEqual(len({w['window_id'] for w in windows}), len(windows))

    def test_unobserved_cys_is_excluded_by_entity_sequence(self):
        for cid in ['5yay', '5m5r', '4hdq', '5fv6']:
            with self.subTest(cid=cid):
                _, _, peptide = self.native(cid)
                self.assertNotIn('C', selection.sequence(peptide))
                self.assertTrue(self.mapping(cid)['peptide_entity_contains_cys'])
        self.assertTrue(self.mapping('5fv6')['peptide_entity_shared_with_receptor'])

    def test_numbering_jump_does_not_imply_missing_backbone(self):
        _, receptor, _ = self.native('1a0n')
        self.assertTrue(any(b.resseq - a.resseq > 1 for a, b in zip(receptor, receptor[1:])))
        self.assertTrue(selection.chain_qc(receptor)['continuous'])

    def test_real_gap_and_short_bond_are_distinguished(self):
        for cid in ['1j2x', '5tgi']:
            with self.subTest(cid=cid):
                _, receptor, _ = self.native(cid)
                qc = selection.chain_qc(receptor)
                self.assertFalse(qc['continuous'])
                self.assertGreater(qc['n_breaks'], 0)

    def test_af3_any_model_pass_includes_nonrepresentative_support(self):
        results = selection.summarize_af3(
            selection.read_csv(self.config['dataset']['af3_results']), self.config['selection'])
        self.assertFalse(results['4r5i']['af3_top1_pass'])
        self.assertGreater(results['4r5i']['af3_passing_models'], 0)
        self.assertTrue(results['4r5i']['af3_any_pass'])
        self.assertTrue(results['2v8c']['af3_top1_pass'])

    def test_af3_criteria_must_hold_in_one_model(self):
        rows = [
            {'complex': 'example', 'seed': '42', 'id': '0', 'pep_plddt': '.6', 'iptm': '.9', 'scRMSD': '1'},
            {'complex': 'example', 'seed': '43', 'id': '0', 'pep_plddt': '.9', 'iptm': '.6', 'scRMSD': '1'},
            {'complex': 'example', 'seed': '44', 'id': '0', 'pep_plddt': '.9', 'iptm': '.9', 'scRMSD': '3'},
        ]
        self.assertFalse(selection.summarize_af3(rows, self.config['selection'])['example']['af3_any_pass'])
        rows.append({'complex': 'example', 'seed': '44', 'id': '4', 'pep_plddt': '.8', 'iptm': '.8', 'scRMSD': '2'})
        passed = selection.summarize_af3(rows, self.config['selection'])['example']
        self.assertTrue(passed['af3_any_pass'])
        self.assertEqual(passed['af3_passing_model_ids'], 'seed44_sample4')

    def test_af3_confidence_inclusive_and_rmsd_strict(self):
        for field, value in [('pep_plddt', '.7'), ('iptm', '.7')]:
            with self.subTest(field=field):
                row = {'complex': 'boundary', 'seed': '42', 'id': '0', 'pep_plddt': '.9', 'iptm': '.9', 'scRMSD': '1'}
                row[field] = value
                self.assertTrue(selection.summarize_af3([row], self.config['selection'])['boundary']['af3_any_pass'])
        row = {'complex': 'boundary', 'seed': '42', 'id': '0', 'pep_plddt': '.9', 'iptm': '.9', 'scRMSD': '2.5'}
        self.assertFalse(selection.summarize_af3([row], self.config['selection'])['boundary']['af3_any_pass'])


if __name__ == '__main__':
    unittest.main()
