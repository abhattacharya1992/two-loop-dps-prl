#!/usr/bin/env python3
"""Regression and negative-control tests for the two T7 momentum-fraction points."""
import copy
import gzip
import tempfile
import unittest
from pathlib import Path

import t7_evidence as E
import census


class EqualMassEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = E.files()

    def test_points_and_census(self):
        E.check_points(self.data)

    def test_hard_paths_and_numerators(self):
        E.check_item1(self.data)

    def test_soft_powers_both_points(self):
        E.check_item2(self.data)

    def test_feynman_suppression_both_points(self):
        for key in ('old_power', 'equal_power'):
            self.assertEqual(E.check_feynman_suppression(self.data[key]['results']),
                             (32, 128))
            self.assertEqual(census.RP.verify(self.data[key]['results']), [])

    def test_verifier_rejects_leading_graph(self):
        results = copy.deepcopy(self.data['equal_power']['results'])
        result = next(r for r in results
                      if r['gauge'] == 'feynman' and r['scaling'] == 'soft')
        jet = next(j for j in result['jet ends']
                   if not j['far-end upstream lines at the DPS scaling'])
        name = next(iter(jet['graphs']))
        key = next(iter(jet['graphs'][name]))
        jet['graphs'][name][key] = '0'
        failures = census.RP.verify(results)
        self.assertTrue(any('leading although a far-end line is off its DPS shell' in f
                            for f in failures), failures)
        with self.assertRaisesRegex(AssertionError, 'Feynman graph is leading'):
            E.check_feynman_suppression(results)

    def test_verifier_rejects_leading_eikonal_remainder(self):
        results = copy.deepcopy(self.data['equal_power']['results'])
        result = next(r for r in results
                      if r['gauge'] == 'feynman' and r['scaling'] == 'soft')
        jet = next(j for j in result['jet ends']
                   if not j['far-end upstream lines at the DPS scaling'])
        key = next(iter(jet['sum - eik']))
        jet['sum - eik'][key] = '0'
        failures = census.RP.verify(results)
        self.assertTrue(any('sum - eik not suppressed in Feynman gauge' in f
                            for f in failures), failures)
        with self.assertRaisesRegex(AssertionError, 'Feynman sum minus eikonal is leading'):
            E.check_feynman_suppression(results)

    def test_fractional_powers_are_not_suppressed(self):
        self.assertTrue(E.p_ge_one({'0': '1', '2': '3/2'}))
        self.assertTrue(census.RP.ge1({'0': '1', '2': '3/2'}))
        self.assertTrue(E.p_ge_one({'0': None, '2': '2'}))
        for value in ('1/2', '3/4', '-1/2', '0'):
            with self.subTest(power=value):
                self.assertFalse(E.p_ge_one({'0': value, '2': None}))
                self.assertFalse(census.RP.ge1({'0': value, '2': None}))

    def test_corrupted_checksum_rejected(self):
        file = Path(E.HERE / 'item1/results/equal_mass/surfaces.json.gz')
        original = gzip.decompress(file.read_bytes()).decode('utf-8')
        data = original.replace('"x": "3/5"', '"x": "1/2"', 1)
        self.assertNotEqual(data, original)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / 'bad.json'
            path.write_text(data, encoding='utf-8')
            with self.assertRaises(ValueError):
                E.read(path)


if __name__ == '__main__':
    unittest.main(verbosity=2)
