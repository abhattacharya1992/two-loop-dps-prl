#!/usr/bin/env python3
"""Exact checks of point binding, survey accounting and recorded comparisons.

The stored powers and finite-evaluation flags retain the assumptions stated by
the survey. Exact comparisons of those records do not certify their numerical
extraction. Individual polynomial witnesses are tested separately below.
"""
from collections import Counter
from copy import deepcopy
from fractions import Fraction as F
import gzip
import inspect
import json
from pathlib import Path
import random
import tempfile
import types
import unittest

import scan_point as SP
import survey as SV
from graphs import all_graphs, from_name
from exact_survey import exact_region, certify_change
import zz_polynomials as ZP

RESULTS = Path(SV.__file__).resolve().parent / 'results' / 'survey'
CERTIFICATE_SHA256 = '5e0e42aa7bcf44750a4399243a6def9d760e78c43d50dd59436e96b121d8eaa7'
LEADING_COUNTS = {'hh': {'Feynman': 54, 'axial n=3p1+2p2': 32},
                  'aa': {'Feynman': 52, 'axial n=3p1+2p2': 32},
                  'zz': {'Feynman': 32, 'axial n=3p1+2p2': 28}}
LIVE_CERTIFICATES = (
    ('hh', 'axial2', 'k|k', 1, 'dps_hc', 'hc1-', (1, 0, 0)),
    ('aa', 'feynman', 'rb|rb', 1, 'dps_hc', 'hc2+', (0, 1, 0)),
    ('aa', 'axial2', 'T1|H1', 0, 'dps', 'glauber', (-1, -1, 0)),
    ('aa', 'axial2', 'k|leg2', 0, 'soft', 'hc2+', (-1, -1, -1)),
    ('aa', 'axial2', 'k|k', 0, 'soft', 'hard', (0, 0, -1)),
    ('aaloops', 'axial2', 'k|k#quark+', 0, 'soft', 'hard', (0, 0, -1)),
    ('zz', 'feynman', 'kb|kb', 0, 'c1', 'hc1+', (1, -1, -1)),
    ('zz', 'axial2', 'kb|r', 1, 'dps', 'hc1+', (-1, 0, 0)),
)


def _row():
    return {'graph': 'k|r', 'draw': 0, 'K': 'dps', 'L': 'soft', 'c': [0, 0, 0],
            'lower': '-1', 'P': {'0': '0', '2': '1/2'}, 'denominators': {'k': 4},
            'pinch': True, 'kind': 'DPS', 'signature': 'surface',
            'lines': {'k': '1+'}, 'soft': ['ell'], 'hard': [], 'blobs': [],
            'flags': {'pT blind': False}}


def _power_object():
    return {'process': 'hh', 'gauge': 'feynman', 'rows': [_row()], 'skipped': [], 'omitted': []}


def _class_object():
    label = 'Feynman'
    return {'process': 'hh', 'classes': [
        {'type': 'DPS', 'K': 'dps', 'L': 'soft', 'surface': 'surface', 'hard subgraphs': [],
         'leading in': [label], 'kind': {label: 'rapidity'}, 'ends of the overlap': ['c1', 'c2'],
         'power': {label: {'0': '0', '2': '1/2'}}, 'leading rows without scale': {},
         'graphs': ['k|r'], 'pT blind': False, 'verdict': 'S2', 'reason': 'soft region'}],
        'leading classes with a scale': {label: 1, 'axial n=3p1+2p2': 0},
        'classes whose leading rows are all without scale': {}, 'summary': {}, 'all_class_cells': []}


class PointBinding(unittest.TestCase):
    def test_points_and_gauge_vectors(self):
        self.assertEqual(SV.POINTS, {'survey': (F(3, 7), F(2, 5)),
                                    'equal_mass': (F(3, 5), F(2, 5))})
        self.assertEqual(SV.GAUGES, {'feynman': None, 'axial2': (5, 0, 0, 1)})
        p1, p2 = SP.P.sud(1, 0, 0, 0), SP.P.sud(0, 1, 0, 0)
        self.assertEqual(SP.P.AXIAL_N, SP.P.add(p1, p2))
        self.assertEqual(SP.P.AXIAL_M, SP.P.add(SP.P.scale(3, p1), SP.P.scale(2, p2)))
        transfer = SP.P.sud(F(3, 5), F(2, 5) - 1, 0, 0)
        self.assertEqual(SP.P.dot(SP.P.AXIAL_N, transfer), 0)
        self.assertEqual(SP.P.dot(SP.P.AXIAL_M, transfer), F(-6, 5))

    def test_all_inherited_defaults_and_constants(self):
        modules = (SP.P, SP.PL, SP.Z, SP.L, SP.R, SV.S)
        original = SP.P.X0, SP.P.Y0
        before = {}
        for module in modules:
            for name, function in inspect.getmembers(module, inspect.isfunction):
                if function.__module__ == module.__name__:
                    for parameter in inspect.signature(function).parameters.values():
                        if parameter.name in ('x', 'y') and parameter.default is not inspect.Parameter.empty:
                            expected = original[parameter.name == 'y']
                            if parameter.default == expected:
                                before[module.__name__, name, parameter.name] = parameter.default
        self.assertGreater(len(before), 10)
        with SP.point_context(F(3, 5), F(2, 5)):
            for module in modules:
                for constant, want in (('X0', F(3, 5)), ('Y0', F(2, 5))):
                    if hasattr(module, constant):
                        self.assertEqual(getattr(module, constant), want)
                for (modname, name, parameter), old in before.items():
                    if modname == module.__name__:
                        default = inspect.signature(getattr(module, name)).parameters[parameter].default
                        self.assertEqual(default, F(3, 5) if parameter == 'x' else F(2, 5))
        self.assertEqual((SP.P.X0, SP.P.Y0), original)
        for module in modules:
            for (modname, name, parameter), old in before.items():
                if modname == module.__name__:
                    self.assertEqual(inspect.signature(getattr(module, name)).parameters[parameter].default, old)

    def test_nested_binding_changes_actual_momenta(self):
        coefficients = SP.P.coefficients(random.Random(1000))
        initial = SP.P.X0, SP.P.Y0
        with SP.point_context(F(3, 5), F(2, 5)):
            self.assertEqual(SP.P.momenta('dps', 'soft', 0, 0, coefficients, F(0))[0][0], F(3, 5))
            with SP.point_context(F(1, 3), F(5, 8)):
                self.assertEqual(SP.P.momenta('dps', 'soft', 0, 0, coefficients, F(0))[0][0], F(1, 3))
            self.assertEqual(SP.P.momenta('dps', 'soft', 0, 0, coefficients, F(0))[0][0], F(3, 5))
        self.assertEqual((SP.P.X0, SP.P.Y0), initial)

    def test_extra_module_defaults_and_caches(self):
        module = types.ModuleType('point_binding_control')
        module.X0, module.Y0 = SP.P.X0, SP.P.Y0
        module.result_cache = {'stale': 1}
        exec('def positional(x=X0, y=Y0): return x, y\n'
             'def keyword(*, x=X0, y=Y0): return x, y\n', module.__dict__)
        original = module.positional()
        with SP.point_context(F(3, 5), F(2, 5), (module,)):
            self.assertEqual(module.positional(), (F(3, 5), F(2, 5)))
            self.assertEqual(module.keyword(), (F(3, 5), F(2, 5)))
            self.assertEqual(module.result_cache, {})
            module.result_cache['new'] = 1
        self.assertEqual(module.positional(), original)
        self.assertEqual(module.keyword(), original)
        self.assertEqual(module.result_cache, {})

    def test_exception_restores_bindings(self):
        original = SP.P.X0, SP.P.Y0
        with self.assertRaisesRegex(RuntimeError, 'control'):
            with SP.point_context(F(3, 5), F(2, 5)):
                raise RuntimeError('control')
        self.assertEqual((SP.P.X0, SP.P.Y0), original)

    def test_inexact_and_endpoint_inputs_rejected(self):
        for x, y in ((0.6, F(2, 5)), (F(3, 5), 0.4)):
            with self.assertRaises(TypeError):
                with SP.point_context(x, y):
                    self.fail('A floating kinematic fraction was accepted')
        for x, y in ((0, F(2, 5)), (1, F(2, 5)), (F(3, 5), -1)):
            with self.assertRaises(ValueError):
                with SP.point_context(x, y):
                    self.fail('An endpoint or nonphysical fraction was accepted')


class ResultIntegrity(unittest.TestCase):
    def test_plain_and_compressed_checksums(self):
        value = {'x': '3/5', 'y': '2/5', 'P': {'0': '1/2'}, 'sha256': 'stale'}
        with tempfile.TemporaryDirectory() as directory:
            for name in ('value.json', 'value.json.gz'):
                path = Path(directory) / name
                checksum = SV.write_result(path, value)
                result = SV.read_result(path)
                self.assertEqual(result['sha256'], checksum)
                self.assertEqual({k: v for k, v in result.items() if k != 'sha256'},
                                 {k: v for k, v in value.items() if k != 'sha256'})

    def test_corrupt_or_missing_checksum_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'value.json.gz'
            SV.write_result(path, {'x': '3/5'})
            value = SV.read_result(path)
            value['x'] = '3/7'
            path.write_bytes(gzip.compress(json.dumps(value).encode(), mtime=0))
            with self.assertRaises(ValueError):
                SV.read_result(path)
            value.pop('sha256')
            path.write_bytes(gzip.compress(json.dumps(value).encode(), mtime=0))
            with self.assertRaises(ValueError):
                SV.read_result(path)

    def test_compressed_bytes_are_reproducible(self):
        with tempfile.TemporaryDirectory() as directory:
            first, second = Path(directory) / 'a.json.gz', Path(directory) / 'b.json.gz'
            SV.write_result(first, {'point': ['3/5', '2/5']})
            SV.write_result(second, {'point': ['3/5', '2/5']})
            self.assertEqual(first.read_bytes(), second.read_bytes())
            self.assertEqual(first.read_bytes()[3], 0)


class ComparisonControls(unittest.TestCase):
    def test_duplicate_row_identity_rejected(self):
        value = _power_object()
        value['rows'].append(deepcopy(value['rows'][0]))
        with self.assertRaises(AssertionError):
            SV.compare_rows(value, _power_object())

    def test_missing_row_and_category_change_detected(self):
        old, new = _power_object(), _power_object()
        new['rows'] = []
        result = SV.compare_rows(old, new)
        self.assertFalse(result['equal'])
        self.assertEqual(len(result['old_only']), 1)
        new = _power_object()
        new['omitted'] = new.pop('rows')
        new['rows'] = []
        self.assertFalse(SV.compare_rows(old, new)['equal'])

    def test_rational_row_powers_compared_exactly(self):
        old, new = _power_object(), _power_object()
        new['rows'][0]['P']['2'] = '2/4'
        self.assertTrue(SV.compare_rows(old, new)['equal'])
        new['rows'][0]['P']['2'] = str(F(1, 2) + F(1, 10 ** 40))
        self.assertFalse(SV.compare_rows(old, new)['equal'])

    def test_all_row_scientific_fields_are_compared(self):
        changes = {'lower': '2', 'denominators': {'k': 6}, 'pinch': False, 'kind': 'SPS',
                   'signature': 'different', 'lines': {'k': '2+'}, 'soft': [], 'hard': ['k'],
                   'blobs': [{'legs': ['S1'], 'scale': 'hard scale', 'loops': 1}],
                   'flags': {'pT blind': True}}
        for field, value in changes.items():
            old, new = _power_object(), _power_object()
            new['rows'][0][field] = value
            with self.subTest(field=field):
                self.assertFalse(SV.compare_rows(old, new)['equal'])

    def test_duplicate_class_identity_rejected(self):
        value = _class_object()
        value['classes'].append(deepcopy(value['classes'][0]))
        with self.assertRaises(AssertionError):
            SV.compare_classes(value, _class_object())

    def test_class_fields_and_small_power_changes_detected(self):
        changes = {'leading in': [], 'kind': {'Feynman': 'isolated'}, 'graphs': ['k|kb'],
                   'ends of the overlap': [], 'leading rows without scale': {'Feynman': 1},
                   'pT blind': True, 'verdict': 'A', 'reason': 'different',
                   'hard subgraphs': [['S1,S2', 'hard scale', 0]],
                   'power': {'Feynman': {'0': '0', '2': str(F(1, 2) + F(1, 10 ** 40))}}}
        for field, value in changes.items():
            old, new = _class_object(), _class_object()
            new['classes'][0][field] = value
            with self.subTest(field=field):
                self.assertFalse(SV.compare_classes(old, new)['equal'])
        old, new = _class_object(), _class_object()
        new['classes'][0]['power']['Feynman']['2'] = '2/4'
        self.assertTrue(SV.compare_classes(old, new)['equal'])

    def test_nonleading_cells_and_class_summaries_compared(self):
        for field, value in (('summary', {'Feynman': [{'classes': 2}]}),
                             ('classes whose leading rows are all without scale', {'Feynman': 1}),
                             ('leading classes with a scale', {'Feynman': 2}),
                             ('all_class_cells', [{'power': {'0': '7/2'}}])):
            old, new = _class_object(), _class_object()
            new[field] = value
            with self.subTest(field=field):
                result = SV.compare_classes(old, new)
                self.assertFalse(result['equal'])
                self.assertEqual([entry['field'] for entry in result['aggregate_differences']], [field])


class ExactRankAndWitnesses(unittest.TestCase):
    def test_rank_certificate_and_prime_exception(self):
        identity = [[int(i == j) for j in range(6)] for i in range(6)]
        self.assertTrue(SV._full_rank_mod_prime(identity))
        self.assertFalse(SV._full_rank_mod_prime(identity[:-1]))
        exceptional = deepcopy(identity)
        exceptional[0][0] = 65521
        self.assertFalse(SV._full_rank_mod_prime(exceptional))
        self.assertEqual(SV.S._nullspace(exceptional), [])
        for divisor in range(2, 256):
            self.assertNotEqual(65521 % divisor, 0)
        fractional = deepcopy(identity)
        fractional[0][0] = F(1, 2)
        with self.assertRaises((AssertionError, ValueError, TypeError)):
            SV._full_rank_mod_prime(fractional)

    def test_polynomial_witnesses_at_both_points(self):
        for process in ('hh', 'aa'):
            for gauge in ('feynman', 'axial2'):
                for x, y in SV.POINTS.values():
                    result = exact_region(process, 'k|k', 0, 'soft', 'hard', (0, 0, 0), x, y, gauge)
                    with self.subTest(process=process, gauge=gauge, x=x):
                        self.assertEqual(result['P'], {'0': '0', '2': '1'})
                        self.assertEqual(result['denominator_t_powers'],
                                         {'k_1': 4, 'k_2': 0, 'k_3': 4, 'kb': 2, 'r': 0, 'rb': 0, 'ell': 0})
                        for value in result['leading_coefficients'].values():
                            self.assertNotEqual(F(value['coefficient']), 0)

    def test_witness_scope_gauge_and_zz_normalization(self):
        arguments = ('k|k', 0, 'soft', 'hard', (0, 0, 0), F(3, 5), F(2, 5))
        with self.assertRaises(NotImplementedError):
            exact_region('ww', *arguments)
        with self.assertRaises(ValueError):
            exact_region('hh', *arguments, gauge_name='axial')
        with self.assertRaises(ValueError):
            exact_region('hhloops', 'k|k#ghost+', 0, 'soft', 'hard', (0, 0, 0),
                         F(3, 5), F(2, 5), 'axial2')
        self.assertEqual(ZP.selftest(), 24)


class StoredSurvey(unittest.TestCase):
    def test_process_graph_and_coefficient_draw_matrix(self):
        self.assertEqual(set(SV.PARTS), {'hh', 'hhloops', 'hhx', 'aa', 'aaloops', 'aax', 'zz', 'zzx'})
        canonical = [graph.name for graph in all_graphs()]
        self.assertEqual(len(canonical), 54)
        for gauge in SV.GAUGES:
            expected = {'hh': 54, 'aa': 54, 'zz': 19, 'hhx': 16, 'aax': 16, 'zzx': 12,
                        'hhloops': 44 if gauge == 'feynman' else 22,
                        'aaloops': 44 if gauge == 'feynman' else 22}
            for process, count in expected.items():
                names = SV.graph_names(process, gauge)
                self.assertEqual(len(names), count)
                self.assertEqual(len(set(names)), count)
                if process in ('hh', 'aa'):
                    self.assertEqual(names, canonical)
                if process.endswith('loops'):
                    tags = {name.split('#')[1] for name in names}
                    self.assertEqual(tags, {'quark+', 'quark-'} | ({'ghost+', 'ghost-'} if gauge == 'feynman' else set()))
        draws = [SP.P.coefficients(random.Random(1000 + draw)) for draw in (0, 1)]
        self.assertNotEqual(draws[0], draws[1])
        self.assertTrue(all(isinstance(value, F) for draw in draws for value in draw.values()))

    def test_all_power_files_have_complete_exact_accounting(self):
        files_checked = 0
        for point, (x, y) in SV.POINTS.items():
            for process in SV.PARTS:
                for gauge in SV.GAUGES:
                    path = RESULTS / point / f'power_{process}_{gauge}.json.gz'
                    value = SV.read_result(path)
                    self.assertEqual((value['process'], value['gauge'], F(value['x']), F(value['y'])),
                                     (process, gauge, x, y))
                    names = SV.graph_names(process, gauge)
                    self.assertEqual(value['graphs'], names)
                    kmodes = ('dps',) if process.endswith('x') else tuple(SP.P.K_MODES)
                    lmodes = tuple(SP.P.SOFT_TYPE) if process.endswith('x') else tuple(SP.P.L_MODES)
                    expected = {(name, draw, kmode, lmode, tuple(route))
                                for name in names for draw in (0, 1) for kmode in kmodes for lmode in lmodes
                                for route in SP.P.routings(kmode, lmode)}
                    self.assertEqual(len(expected), len(names) * (126 if process.endswith('x') else 2484))
                    keys = [SV.row_key(row) for group in ('rows', 'skipped', 'omitted') for row in value[group]]
                    self.assertEqual(len(keys), len(set(keys)))
                    self.assertEqual(set(keys), expected)
                    self.assertEqual(value['attempted'], len(expected))
                    self.assertEqual(value['assumptions'], SV.ASSUMPTIONS)
                    self.assertIn('floating logarithms', ' '.join(value['assumptions']))
                    self.assertIn('relative thresholds', ' '.join(value['assumptions']))
                    for row in value['rows']:
                        self.assertIsInstance(row['lower'], str)
                        F(row['lower'])
                        self.assertTrue(all(type(power) is int for power in row['denominators'].values()))
                        for power in row['P'].values():
                            if power is not None:
                                self.assertIsInstance(power, str)
                                F(power)
                    for row in value['skipped']:
                        self.assertIsInstance(row['accidental'], str)
                    for row in value['omitted']:
                        self.assertIn(row['category'], ('positive_lower_bound', 'on_shell', 'singular_gauge'))
                        if row['category'] == 'positive_lower_bound':
                            self.assertGreater(F(row['lower']), 0)
                        if gauge == 'feynman':
                            self.assertNotEqual(row['category'], 'singular_gauge')
                    files_checked += 1
        self.assertEqual(files_checked, 32)

    def test_class_tables_and_all_cells_agree(self):
        for point, (x, y) in SV.POINTS.items():
            for process in ('hh', 'aa', 'zz'):
                value = SV.read_result(RESULTS / point / f'classes_{process}.json.gz')
                self.assertEqual((value['process'], F(value['x']), F(value['y'])), (process, x, y))
                self.assertEqual(value['leading classes with a scale'], LEADING_COUNTS[process])
                classes = {SV.class_key(row): row for row in value['classes']}
                cells = {SV.class_key(row): row for row in value['all_class_cells']}
                self.assertEqual(len(classes), len(value['classes']))
                self.assertEqual(len(cells), len(value['all_class_cells']))
                derived_leading, noscale = {}, Counter()
                for key, row in cells.items():
                    labels = []
                    for label, cell in row['cells'].items():
                        powers = [F(power) for power in cell['power'].values()]
                        if powers and min(powers) <= 0:
                            labels.append(label)
                        elif cell['no_scale']:
                            noscale[label] += 1
                    if labels:
                        derived_leading[key] = labels
                self.assertEqual(set(classes), set(derived_leading))
                self.assertEqual(value['classes whose leading rows are all without scale'], dict(noscale))
                for key, row in classes.items():
                    self.assertEqual(set(row['leading in']), set(derived_leading[key]))
                    for label, powers in row['power'].items():
                        self.assertEqual({k: F(v) for k, v in powers.items()},
                                         {k: F(v) for k, v in cells[key]['cells'][label]['power'].items()})
                for label in SV.GAUGE_LABELS.values():
                    counts = Counter((row['verdict'], row['reason'], row['kind'][label])
                                     for row in classes.values() if label in row['leading in'])
                    stored = Counter({(row['verdict'], row['reason'], row['kind']): row['classes']
                                      for row in value['summary'][label]})
                    self.assertEqual(counts, stored)
                    self.assertEqual(sum(counts.values()), value['leading classes with a scale'][label])
                self.assertEqual(value['assumptions'], SV.ASSUMPTIONS)
                self.assertIn('Exact', value['rank_method'])

    def test_stored_comparison_is_recomputed_from_every_record(self):
        value = SV.read_result(RESULTS / 'comparison.json.gz')
        actual = SV.comparison(RESULTS)
        self.assertEqual({key: entry for key, entry in value.items() if key != 'sha256'}, actual)
        self.assertEqual(len(value['row_comparisons']), 16)
        self.assertEqual(len(value['class_comparisons']), 3)
        for entry in value['class_comparisons']:
            self.assertTrue(entry['same_class_keys'])
            self.assertTrue(entry['identical_class_records'])
            self.assertEqual(entry['differences'], [])
            for gauge in entry['gauges'].values():
                self.assertTrue(gauge['same_leading_class_keys'])
                self.assertTrue(gauge['same_class_powers'])
                self.assertEqual(gauge['power_differences'], [])
            if entry['process'] in ('hh', 'zz'):
                self.assertTrue(entry['equal'])
                self.assertEqual(entry['aggregate_differences'], [])
            else:
                self.assertFalse(entry['equal'])
                self.assertEqual([row['field'] for row in entry['aggregate_differences']], ['all_class_cells'])
                difference = entry['aggregate_differences'][0]
                old = {SV.class_key(row): row for row in difference['original']}
                new = {SV.class_key(row): row for row in difference['equal_mass']}
                self.assertEqual(set(old), set(new))
                keys = [key for key in old if old[key] != new[key]]
                self.assertEqual({key[:3] for key in keys}, {('SPS', 'soft', 'hard'), ('SPS', 'soft', 'hc2')})
                self.assertEqual(len(keys), 2)
                for key in keys:
                    a, b = deepcopy(old[key]), deepcopy(new[key])
                    powers_a = a['cells']['axial n=3p1+2p2'].pop('power')
                    powers_b = b['cells']['axial n=3p1+2p2'].pop('power')
                    self.assertEqual(a, b)
                    self.assertEqual(powers_a, {'0': '1', '2': '1'})
                    self.assertEqual(powers_b, {'0': '2', '2': '2'} if key[2] == 'hard'
                                     else {'0': '1', '2': '3/2'})

    def test_exact_certificates_resolve_changed_power_or_status(self):
        evidence = SV.read_result(RESULTS / 'power_difference_certificates.json.gz')
        comparison = SV.read_result(RESULTS / 'comparison.json.gz')
        self.assertEqual(evidence['sha256'], CERTIFICATE_SHA256)
        self.assertTrue(evidence['complete'])
        self.assertEqual(evidence['expected_pairs'], 84)
        self.assertEqual(evidence['zz_equivalence_checks'], 24)
        self.assertEqual(evidence['source_comparison_sha256'], comparison['sha256'])
        changed = {}
        statuses, powers, flag_only = 0, 0, 0
        for part in comparison['row_comparisons']:
            for entry in part['differences']:
                old, new = entry['original'], entry['equal_mass']
                self.assertIsNotNone(old)
                self.assertIsNotNone(new)
                if old['status'] != new['status']:
                    statuses += 1
                elif old['record'].get('P') != new['record'].get('P'):
                    powers += 1
                else:
                    self.assertEqual({key: value for key, value in old['record'].items() if key != 'flags'},
                                     {key: value for key, value in new['record'].items() if key != 'flags'})
                    flag_only += 1
                if old['status'] != new['status'] or old['record'].get('P') != new['record'].get('P'):
                    key = (part['process'], part['gauge'], *entry['key'][:-1], tuple(entry['key'][-1]))
                    self.assertNotIn(key, changed)
                    changed[key] = {'process': part['process'], 'gauge': part['gauge'], **entry}
        self.assertEqual((statuses, powers, flag_only), (42, 42, 1259))
        certified = {}
        for case in evidence['certificates']:
            key = (case['process'], case['gauge'], *case['key'][:-1], tuple(case['key'][-1]))
            self.assertNotIn(key, certified)
            certified[key] = case
        self.assertEqual(set(certified), set(changed))
        self.assertEqual(len(certified), 84)
        self.assertEqual(sum(not case['same_exact_P'] for case in certified.values()), 42)
        for key, case in certified.items():
            name, draw, kmode, lmode, routing = case['key']
            calculated = {}
            for label, point in (('original', 'survey'), ('equal_mass', 'equal_mass')):
                x, y = SV.POINTS[point]
                saved = case[label]
                source = changed[key][label]
                self.assertEqual(saved['sampled_status'], source['status'])
                self.assertEqual(saved['sampled_P'], source['record'].get('P'))
                exact = saved['certificate']
                self.assertEqual((exact['process'], exact['graph'], exact['draw'], exact['K'], exact['L'],
                                  tuple(exact['c']), F(exact['x']), F(exact['y']), exact['gauge']),
                                 (case['process'], name, draw, kmode, lmode, tuple(routing), x, y, case['gauge']))
                base = (F(exact['measure']) - F(sum(exact['denominator_t_powers'].values()), 2)
                        - sum(exact['gauge_denominator_t_powers'].values()))
                for component, numerator_power in exact['numerator_t_powers'].items():
                    if numerator_power is None:
                        self.assertIsNone(exact['P'][component])
                        self.assertNotIn(component, exact['leading_coefficients'])
                    else:
                        self.assertEqual(F(exact['P'][component]), base + F(numerator_power, 2))
                        self.assertEqual(exact['leading_coefficients'][component]['t_power'], numerator_power)
                        self.assertNotEqual(F(exact['leading_coefficients'][component]['coefficient']), 0)
                with SP.point_context(x, y):
                    _, surface = SP.P.surface(from_name(name.split('#')[0]), kmode, lmode,
                                              routing[0], routing[1],
                                              SP.P.coefficients(random.Random(1000 + draw)),
                                              x=x, y=y, cperp=routing[2])
                self.assertEqual(surface['pinch'], saved['pinch'])
                if 'pinch' in source['record']:
                    self.assertEqual(surface['pinch'], source['record']['pinch'])
                leading = surface['pinch'] and any(F(power) <= 0 for power in exact['P'].values()
                                                   if power is not None)
                self.assertEqual(leading, saved['leading_pinch'])
                self.assertFalse(leading)
                sampled = source['record'].get('P')
                agrees = (None if sampled is None else
                          {k: None if v is None else F(v) for k, v in sampled.items()} ==
                          {k: None if v is None else F(v) for k, v in exact['P'].items()})
                self.assertEqual(agrees, saved['sampled_agrees'])
                self.assertIsNot(agrees, False)
                calculated[label] = exact['P']
            self.assertEqual(calculated['original'] == calculated['equal_mass'], case['same_exact_P'])
        self.assertEqual(len(LIVE_CERTIFICATES), 8)
        for key in LIVE_CERTIFICATES:
            self.assertIn(key, certified)
            self.assertEqual(certify_change(changed[key]), certified[key])


if __name__ == '__main__':
    unittest.main(verbosity=2)
