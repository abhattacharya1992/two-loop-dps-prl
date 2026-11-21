#!/usr/bin/env python3
"""Tests of the census: it holds now, and it fails when the graph list, the region list, the item-2
configuration list or a stored result changes, or when an unpinned count appears. Also tests of the
suite runner: a missing, skipped or failing test makes a part fail.

    python3 -m unittest -v test_census
"""
import copy
import types
import unittest
from unittest import mock

import census as CS
import run_tests as RT


class Census(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.gen = CS.generated()
        cls.sto = CS.stored()

    def test_holds(self):
        self.assertEqual(CS.check(self.gen, self.sto), sorted(CS.CENSUS))

    def test_both_sources_used(self):
        # the counts that both sources provide: the graphs, the regions and the item-2 configurations
        both = set(self.gen) & set(self.sto)
        for k in ('graphs', 'graph names sha256', 'region keys', 'region keys sha256', 'item 1 gauges',
                  'item 2 configurations', 'item 2 jet-end records', 'item 2 graph powers', 'item 2 gauges (two loops)',
                  'item 1 equal-mass region keys', 'item 1 equal-mass pinch surfaces',
                  'item 2 equal-mass configurations', 'item 2 equal-mass graph powers'):
            self.assertIn(k, both)



class Controls(unittest.TestCase):
    """each change must make the census fail"""

    @classmethod
    def setUpClass(cls):
        cls.gen = CS.generated()
        cls.sto = CS.stored()

    def fails(self, gen=None, sto=None, key=None):
        with self.assertRaises(CS.CensusError) as cm:
            CS.check(self.gen if gen is None else gen, self.sto if sto is None else sto)
        if key is not None:
            self.assertIn(key, str(cm.exception))

    def test_graph_dropped(self):
        full = CS.G.all_graphs
        with mock.patch.object(CS.G, 'all_graphs', lambda: full()[:-1]):
            self.fails(gen=CS.generated(), key='graphs = 53')

    def test_graph_added(self):
        full = CS.G.all_graphs
        extra = types.SimpleNamespace(name='leg1|leg2@extra')      # only the name enters the census
        with mock.patch.object(CS.G, 'all_graphs', lambda: full() + [extra]):
            self.fails(gen=CS.generated(), key='graphs = 55')

    def test_region_added(self):
        orig = CS.P.routings

        def more(kmode, lmode):
            out = list(orig(kmode, lmode))
            if (kmode, lmode) == ('dps', 'hard'):
                out.append((99, 99, 99))
            return out
        with mock.patch.object(CS.P, 'routings', more):
            self.fails(gen=CS.generated(), key='region keys = 136260')

    def test_region_dropped(self):
        orig = CS.P.routings
        with mock.patch.object(CS.P, 'routings', lambda k, l: list(orig(k, l))[1:] if (k, l) == ('dps', 'hard') else orig(k, l)):
            self.fails(gen=CS.generated(), key='region keys = 136044')

    def test_item2_scaling_added(self):
        with mock.patch.object(CS.RP, 'SCALING_LIST', CS.RP.SCALING_LIST + ['h(1,2,3/2)']):
            self.fails(gen=CS.generated(), key='item 2 configurations = 96')

    def test_item2_gauge_dropped(self):
        with mock.patch.object(CS.RU, 'GAUGES', CS.RU.GAUGES[:-1]):
            self.fails(gen=CS.generated(), key='item 2 gauges (two loops)')

    def test_stored_region_count_changed(self):
        sto = dict(self.sto, **{'region keys': self.sto['region keys'] - 1})
        self.fails(sto=sto, key='stored: region keys')

    def test_stored_configuration_missing(self):
        sto = dict(self.sto, **{'item 2 configurations': 79})
        self.fails(sto=sto, key='stored: item 2 configurations')

    def test_stored_surface_count_changed(self):
        sto = dict(self.sto, **{'distinct pinch surfaces': 1253})
        self.fails(sto=sto, key='distinct pinch surfaces')

    def test_unpinned_count(self):
        gen = dict(self.gen, **{'a new count': 1})
        self.fails(gen=gen, key='not pinned')

    def test_pinned_count_without_source(self):
        gen = {k: v for k, v in self.gen.items() if k != 'tip graphs'}
        self.fails(gen=gen, key='in no source')

    def test_nested_count_changed(self):
        sto = copy.deepcopy(self.sto)
        sto['item 1 numerator checks by process and gauge']['ZZ feynman'] -= 1
        self.fails(sto=sto, key='numerator checks by process and gauge')


class Runner(unittest.TestCase):
    """run_tests.run_part on synthetic commands"""

    @staticmethod
    def cmd(text, code=0):
        return [RT.PY, '-c', f'import sys; sys.stderr.write({text!r}); sys.exit({code})']

    def test_clean(self):
        n, problems = RT.run_part('x', '.', [self.cmd('Ran 3 tests in 0.1s\n\nOK\n')], 3)
        self.assertEqual((n, problems), (3, []))

    def test_test_missing(self):
        n, problems = RT.run_part('x', '.', [self.cmd('Ran 3 tests in 0.1s\n\nOK\n')], 4)
        self.assertTrue(problems)

    def test_test_skipped(self):
        n, problems = RT.run_part('x', '.', [self.cmd('Ran 3 tests in 0.1s\n\nOK (skipped=1)\n')], 3)
        self.assertTrue(problems)

    def test_test_failed(self):
        n, problems = RT.run_part('x', '.', [self.cmd('Ran 3 tests in 0.1s\n\nFAILED (failures=1)\n', 1)], 3)
        self.assertTrue(problems)

    def test_no_summary(self):
        n, problems = RT.run_part('x', '.', [self.cmd('nothing\n')], 3)
        self.assertTrue(problems)


if __name__ == '__main__':
    unittest.main(verbosity=2)
