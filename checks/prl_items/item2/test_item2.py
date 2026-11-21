#!/usr/bin/env python3
"""Tests of item 2: completeness of the stored results (no configuration, jet end or routing
skipped), the claims, the Feynman rules and Ward identities, colour, the scaleless class, the
negative controls, and the detection of skipped configurations.

    python3 -m unittest -v test_item2      (needs results/power.json, coverage.json, ward.json, zz_ward.json)
"""
import copy
import os
import random
import unittest
from fractions import Fraction

import common2
import controls as K
import diagrams as DG
import graphs as GR
import lagrangian as LG
import power as P
import rules as RU
import run_power as RP
import ward as W
import zz_ward as ZW
import power_zz as PZ

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, 'results')


def expected_jobs():
    return sorted([d, g.name, m, s] for s in RP.SCALING_LIST for d in (0, 1) for g in RU.GAUGES for m in ('H', 'A'))


def check_complete(power):
    """raises AssertionError if a configuration, a jet end or a routing is missing"""
    jobs = sorted([r['draw'], r['gauge'], r['model'], r['scaling']] for r in power['results'])
    if jobs != expected_jobs():
        raise AssertionError('configurations missing or duplicated')
    for r in power['results']:
        have = sorted((j['far end'], j['E'], j['routing']) for j in r['jet ends'])
        want = sorted((f'S{S}', E, rn) for S in (1, 2) for E in RP.E_LIST[S] for rn, _, _ in RP.routings(E, S))
        if have != want:
            raise AssertionError(f"jet ends missing in {r['gauge']} {r['model']} {r['scaling']} draw {r['draw']}")
        for j in r['jet ends']:
            sites = DG.SUB1 if j['far end'] == 'S1' else DG.SUB2
            if sorted(j['graphs']) != sorted(f"{j['E']}->{F}" for F in sites):
                raise AssertionError('graphs missing')
        if r['scaling'] == 'soft' and r['gauge'] == 'feynman' and len(r['sectors']) != 2 * 2 * 16:
            raise AssertionError('sectors missing')
    return True


class Stored(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.power = common2.read_json(os.path.join(RES, 'power.json'))
        cls.cov = common2.read_json(os.path.join(RES, 'coverage.json'))
        cls.ward = common2.read_json(os.path.join(RES, 'ward.json'))
        cls.ctrl = common2.read_json(os.path.join(RES, 'controls.json'))

    def test_complete(self):
        self.assertTrue(check_complete(self.power))

    def test_no_failures(self):
        self.assertEqual(self.power['failures'], [])
        self.assertEqual(self.cov['failures'], [])
        self.assertEqual(self.ward['failures'], [])
        self.assertEqual(RP.verify(self.power['results']), [])

    def test_exact_identities(self):
        n = 0
        for r in self.power['results']:
            for j in r['jet ends']:
                for k in ('K+G = full (every graph)', 'K part of eik = 0', 'sum K = R-term'):
                    if k in j:
                        self.assertIs(j[k], True)
                        n += 1
        self.assertGreater(n, 0)

    def test_single_graphs_leading_only_in_covariant_gauges_at_soft_scaling(self):
        lead = self.power['leading single graphs with a soft line at an effective vertex']
        self.assertTrue(any(k.startswith('feynman | soft') for k in lead))
        for k in lead:
            gauge, scaling = k.split(' | ')
            self.assertIn(gauge, ('feynman', 'covariant xi=3'))
            self.assertEqual(scaling, 'soft')

    def test_coverage(self):
        self.assertEqual(self.cov['graphs'], [g.name for g in GR.all_graphs()])
        self.assertEqual(len(self.cov['graphs']), 54)
        cross = set()
        for S in (1, 2):
            for E in RP.E_LIST[S]:
                for F in (DG.SUB1 if S == 1 else DG.SUB2):
                    cross.add(f'{E}->{F}')
        for row in self.cov['rows']:
            self.assertTrue(row['diagram (src->dst)'])
            ok = False
            for m in row['diagram (src->dst)']:
                a, b = m.split('->')
                if m in cross or f'{b}->{a}' in cross:
                    ok = True
                elif DG.sub_of(a) and DG.sub_of(a) == DG.sub_of(b):
                    ok = True                                         # scaleless class, tested below
            self.assertTrue(ok, row)

    def test_controls_stored(self):
        self.assertEqual(set(self.ctrl['controls']), set(K.CONTROLS))


class Scaleless(unittest.TestCase):
    """an exchange inside one subsystem: the soft momentum flows only through lines of that subsystem"""

    def test_confined(self):
        block = {1: {'soft', 'kdn', 'rdn', 'tip1'}, 2: {'soft', 'kbdn', 'rbdn', 'tip2'}}
        n = 0
        for src in DG.SUB1 + DG.SUB2:
            for dst in DG.SUB1 + DG.SUB2:
                if src == dst or DG.sub_of(src) != DG.sub_of(dst) or not ({src, dst} & {'H1', 'T1', 'H2', 'T2'}):
                    continue
                d = DG.Diagram(src, dst)
                with_l = {lab for lab, c in d.lines.items() if c.get('L')}
                self.assertTrue(with_l <= block[DG.sub_of(src)], (src, dst, with_l))
                n += 1
        self.assertEqual(n, 20)


class Rules(unittest.TestCase):

    def test_lagrangian(self):
        self.assertTrue(all(r[2] for r in LG.check(seed=3, samples=1)))

    def test_ward_one_sample(self):
        rng = random.Random(99)
        res = W.check_vertices(rng, 1) + W.check_far_end(rng, 1, {'su(2)': RU.ALGEBRAS['su(2)']})
        self.assertTrue(all(r[2] for r in res))

    def test_structure_constants(self):
        for f in RU.ALGEBRAS.values():
            self.assertTrue(RU.check_structure_constants(f))


class Colour(unittest.TestCase):
    """the relative colour factors of the far-end attachments are the same in su(2) and so(5)"""

    def test_ratios(self):
        for E in ('kb', 'rb', 'H2', 'T2'):
            ratios = []
            for name, f in RU.ALGEBRAS.items():
                cs = []
                for F in DG.SUB1:
                    g4, c = DG.colour_factors(DG.Diagram(E, F), f)
                    cs.append(sum(c.values()))
                ratios.append([Fraction(x, cs[0]) for x in cs])
            self.assertEqual(ratios[0], ratios[1], E)


class Controls(unittest.TestCase):

    def test_each_control_fails(self):
        for name, fn in K.CONTROLS.items():
            fn()                                   # raises ControlError if the check passes


class SkipDetection(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.power = common2.read_json(os.path.join(RES, 'power.json'))

    def test_missing_configuration(self):
        p = copy.deepcopy(self.power)
        p['results'] = p['results'][1:]
        with self.assertRaises(AssertionError):
            check_complete(p)

    def test_missing_jet_end(self):
        p = copy.deepcopy(self.power)
        p['results'][0]['jet ends'] = p['results'][0]['jet ends'][1:]
        with self.assertRaises(AssertionError):
            check_complete(p)

    def test_missing_graph(self):
        p = copy.deepcopy(self.power)
        j = p['results'][0]['jet ends'][0]
        j['graphs'].pop(next(iter(j['graphs'])))
        with self.assertRaises(AssertionError):
            check_complete(p)


class ZZ(unittest.TestCase):
    """g g -> Z Z: no effective vertex; the tree-level Ward identity at the Z vertex"""

    def test_no_gluon_at_a_hard_vertex(self):
        graphs = PZ.all_graphs()
        self.assertEqual(len(graphs), 19)
        hard = {'H1', 'H2', 'T1', 'T2', 'a1', 'a2'}
        self.assertFalse(hard & set(PZ.ZZ_SITES))
        for g in graphs:
            self.assertFalse(hard & set(g.sites), g.name)

    def test_clifford(self):
        self.assertTrue(ZW.clifford())

    def test_identity(self):
        c = ZW.check(101, samples=1)
        self.assertEqual(c, {'off shell': 4, 'on shell': 4})

    def test_controls_fail(self):
        for v in ZW.CONTROLS:
            self.assertEqual(ZW.control(v), 'fails', v)

    def test_stored(self):
        z = common2.read_json(os.path.join(RES, 'zz_ward.json'))
        self.assertEqual(z['failures'], [])
        self.assertEqual(z['controls'], {v: 'fails' for v in ZW.CONTROLS})
        self.assertEqual(z['checks'], {'off shell': 36, 'on shell': 36})


if __name__ == '__main__':
    unittest.main(verbosity=2)
