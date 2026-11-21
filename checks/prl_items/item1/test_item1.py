#!/usr/bin/env python3
"""Tests of item 1: coverage of the stored results (nothing skipped), their content, the negative
controls, and the detection of skipped regions and graphs.

    python3 -m unittest -v test_item1          (needs results/surfaces.json and results/regions.json)
"""
import json
import os
import random
import unittest

import common as C
import bridge as B
import controls as K
import regions as R

P = C.P
G = C.G
HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')
NAMES = [g.name for g in G.all_graphs()]


def scan_labellings():
    with open(os.path.join(C.SCAN, 'labellings.json')) as f:
        return json.load(f)


class Coverage(unittest.TestCase):
    """fails if a graph, a labelling or a region is missing from the stored results"""

    @classmethod
    def setUpClass(cls):
        cls.surf = C.read_json(os.path.join(RES, 'surfaces.json'))
        cls.reg = C.read_json(os.path.join(RES, 'regions.json'))
        cls.lab = scan_labellings()

    def test_54_graphs(self):
        self.assertEqual(len(NAMES), 54)
        self.assertEqual(len(set(NAMES)), 54)
        self.assertEqual(self.surf['graphs'], NAMES)
        self.assertEqual(self.reg['graphs'], NAMES)
        self.assertEqual([p['graph'] for p in self.surf['per graph']], NAMES)

    def test_every_pinch_surface(self):
        # the same labellings and surfaces as the stored census (labellings.json)
        self.assertEqual(self.surf['labellings tested'], self.lab['tested by the programmes'])
        self.assertEqual(self.surf['pinch labellings'], self.lab['pinch labellings'])
        self.assertEqual(self.surf['distinct surfaces'], self.lab['distinct pinch surfaces'])
        self.assertEqual({s['canonical'] for s in self.surf['surfaces']}, {s['canonical'] for s in self.lab['surfaces']})
        per = {p['graph']: p for p in self.lab['per graph']}
        for p in self.surf['per graph']:
            self.assertEqual(p['labellings tested'], per[p['graph']]['tested'], p['graph'])
        self.assertEqual(self.surf['saturated labellings'],
                         self.surf['saturated labellings with bridge'] + self.surf['saturated labellings without bridge'])

    def test_every_region(self):
        xnames = sorted({e['graph'] for e in self.lab['graphs with other loop momenta']})
        self.assertEqual(self.reg['graphs with other loop momenta'], xnames)
        keys = C.region_keys(NAMES) + C.region_keys(xnames, ['dps'], list(P.SOFT_TYPE))
        self.assertEqual(len(keys), len(set(keys)))
        self.assertEqual(self.reg['region keys sha256'], C.sha256_of(sorted(keys)))
        self.assertEqual(self.reg['counts']['regions'], len(keys))
        expected = {}
        for k in keys:
            g = k.split('/')[0]
            expected[g] = expected.get(g, 0) + 1
        self.assertEqual(self.reg['regions per graph'], expected)

    def test_numerators_for_every_path(self):
        paths = {(g, p) for g, p, n in self.reg['hard paths (graph, path of p3 from H2 to H1, regions)']}
        checked = {(n['graph'], n['path']) for n in self.reg['numerators']}
        self.assertEqual(paths, checked)
        procs = {(n['graph'], n['path'], n['process'], n['gauge']) for n in self.reg['numerators']}
        zz = {g.name for g in R.Z.all_graphs()}
        for g, p in paths:
            for gauge in C.GAUGES:
                self.assertIn((g, p, 'HH', gauge), procs)
                self.assertIn((g, p, 'AA', gauge), procs)
                if g in zz:
                    self.assertIn((g, p, 'ZZ', gauge), procs)


class Content(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.surf = C.read_json(os.path.join(RES, 'surfaces.json'))
        cls.reg = C.read_json(os.path.join(RES, 'regions.json'))

    def test_no_failures(self):
        self.assertEqual(self.surf['failures'], [])
        self.assertEqual(self.reg['failures'], [])

    def test_bridge_iff_sps(self):
        for s in self.surf['surfaces']:
            self.assertEqual(s['bridge'], s['raw kinds'] == ['SPS'], s['canonical'])
            if s['bridge']:
                self.assertTrue(s['example route of p3 (hard lines, sign of stored direction)'])
            else:
                self.assertTrue(s['example cut (non-hard lines)'])

    def test_region_counts(self):
        c = self.reg['counts']
        self.assertEqual(c['regions'], c['with bridge'] + c['without bridge'])
        self.assertEqual(c['with bridge'], c.get('bridge: control rejected', 0) + c.get('bridge: control no non-hard line', 0))
        self.assertGreater(c.get('bridge: control rejected', 0), 0)
        dps = {k: v for k, v in c.items() if k.startswith('DPS-type pinch, K = dps, L hard')}
        self.assertEqual(dps.get('DPS-type pinch, K = dps, L hard'),
                         dps.get('DPS-type pinch, K = dps, L hard, q in a non-hard denominator at leading power'))

    def test_axial_denominators_on_the_path(self):
        # n.p of a line that carries p3 vanishes at t = 0 only to order t^2 = lambda, below the
        # variation O(lambda^2) of the fractions with q at fixed s (kinematics.py)
        orders = [k.split('order t^')[1] for k in self.reg['counts'] if k.startswith('bridge: n.p of a line of the path of order')]
        self.assertTrue(all(int(o) < 4 for o in orders), orders)

    def test_numerators_polynomial(self):
        for n in self.reg['numerators']:
            self.assertLessEqual(n['degree in q'], n['m'])
        self.assertGreaterEqual(self.reg['numerator degree in q: maximum'], 1)


class Controls(unittest.TestCase):
    """each control must fail in the way described in controls.py"""

    def test_dps_region(self):
        out = K.dps_region()
        self.assertTrue(out['route through hard lines'].startswith('fails'))
        self.assertTrue(out['routing test on the stored routing'].startswith('fails'))

    def test_collinear_routing(self):
        self.assertTrue(K.collinear_routing()['stored routing (p3 through r)'].startswith('fails'))

    def test_fake_bridge(self):
        self.assertTrue(K.fake_bridge()['momentum test'].startswith('fails'))

    def test_not_polynomial(self):
        self.assertEqual(K.not_polynomial()['finite difference of order 7 of 1/p^2'], 'nonzero')

    def test_verify_rejects_dps_directly(self):
        g = G.from_name('k|r')
        cp, cm, ct = K.first_dps_row()
        co = P.coefficients(random.Random(1000))
        lab, _ = P.surface(g, 'dps', 'hard', cp, cm, co, cperp=ct)
        with self.assertRaises(B.NoHardPath):
            B.route_through_hard_lines(g, lab)


class SkipDetection(unittest.TestCase):
    """the summary of regions.py raises if a region is missing, duplicated or foreign"""

    @classmethod
    def setUpClass(cls):
        cls.part = R.work(('H1|H2', ['dps'], ['hard', 'c1+']))
        cls.keys = C.region_keys(['H1|H2'], ['dps'], ['hard', 'c1+'])

    def test_complete_passes(self):
        R.summarise([self.part], self.keys)

    def test_missing_region(self):
        part = dict(self.part, rows=self.part['rows'][1:])
        with self.assertRaises(ArithmeticError):
            R.summarise([part], self.keys)

    def test_duplicated_region(self):
        part = dict(self.part, rows=self.part['rows'] + self.part['rows'][:1])
        with self.assertRaises(ArithmeticError):
            R.summarise([part], self.keys)

    def test_missing_graph(self):
        with self.assertRaises(ArithmeticError):
            R.summarise([self.part], self.keys + C.region_keys(['k|rb'], ['dps'], ['hard']))


if __name__ == '__main__':
    unittest.main(verbosity=2)
