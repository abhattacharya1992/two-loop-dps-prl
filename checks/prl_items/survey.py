#!/usr/bin/env python3
"""Rerun the momentum-space power and class survey at two rational points.

The canonical power programs are unchanged. Their power extraction and pT flags
are inherited numerical assumptions, not exact polynomial certificates. Class
rank decisions and comparisons of the recorded rational powers are exact.
"""
import argparse
from collections import Counter
from fractions import Fraction as F
import gzip
import hashlib
import importlib.util
import io
import json
import multiprocessing as mp
import os
from pathlib import Path
import random
import sys
import time

from scan_point import SCAN, P, PL, Z, point_context
from graphs import all_graphs, from_name
import scalings as S

HERE = Path(__file__).resolve().parent
POINTS = {'survey': (F(3, 7), F(2, 5)), 'equal_mass': (F(3, 5), F(2, 5))}
GAUGES = {'feynman': None, 'axial2': P.AXIAL_M}
GAUGE_LABELS = {'feynman': 'Feynman', 'axial2': 'axial n=3p1+2p2'}
PARTS = ('hh', 'hhloops', 'hhx', 'aa', 'aaloops', 'aax', 'zz', 'zzx')
ASSUMPTIONS = [
    'The unchanged power programs infer integer valuations from two finite evaluations with floating logarithms.',
    'The unchanged pT and separability flags use finite evaluations and relative thresholds.',
    'Two fixed coefficient draws represent generic coefficients; no claim extends beyond the enumerated scalings.',
]


def digest(obj):
    value = dict(obj)
    value.pop('sha256', None)
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def write_result(path, obj):
    path = Path(path)
    value = dict(obj)
    value['sha256'] = digest(value)
    raw = (json.dumps(value, sort_keys=True, indent=1) + '\n').encode()
    if path.suffix == '.gz':
        stream = io.BytesIO()
        with gzip.GzipFile(filename='', mode='wb', fileobj=stream, mtime=0) as output:
            output.write(raw)
        raw = stream.getvalue()
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + '.partial')
    with temporary.open('xb') as output:
        output.write(raw)
    os.replace(temporary, path)
    return value['sha256']


def read_result(path):
    path = Path(path)
    raw = gzip.decompress(path.read_bytes()) if path.suffix == '.gz' else path.read_bytes()
    obj = json.loads(raw)
    if obj.get('sha256') != digest(obj):
        raise ValueError('Result checksum does not match its content')
    return obj


def _load_program(filename, name, process, gauge='feynman'):
    directory = HERE / 'survey_modules'
    path = directory / filename if (directory / filename).is_file() else Path(SCAN) / filename
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    old_argv = sys.argv
    try:
        sys.argv = [filename, process, gauge]
        sys.modules[name] = module
        spec.loader.exec_module(module)
    finally:
        sys.argv = old_argv
    return module


def graph_names(process, gauge):
    if process in ('hh', 'aa'):
        return [graph.name for graph in all_graphs()]
    if process == 'zz':
        return [graph.name for graph in Z.all_graphs()]
    if process.endswith('x'):
        with (Path(SCAN) / 'labellings.json').open() as source:
            names = sorted({entry['graph'] for entry in json.load(source)['graphs with other loop momenta']})
        if process == 'zzx':
            names = [name for name in names if all(site in Z.ZZ_SITES for site in name.split('@')[0].split('|'))]
        return names
    return [graph.name + '#' + tag for graph in PL.loop_graphs()
            for tag, _, _ in PL.variants(GAUGES[gauge])]


def row_key(row):
    return row['graph'], row['draw'], row['K'], row['L'], tuple(row['c'])


def class_key(row):
    return (row['type'], row['K'], row['L'], row['surface'],
            tuple(tuple(value) for value in row['hard subgraphs']))


def expected_keys(process, names):
    kmodes = ['dps'] if process.endswith('x') else list(P.K_MODES)
    lmodes = list(P.SOFT_TYPE) if process.endswith('x') else list(P.L_MODES)
    return {(name, draw, kmode, lmode, tuple(routing)) for name in names for draw in range(2)
            for kmode in kmodes for lmode in lmodes for routing in P.routings(kmode, lmode)}


def _capture(function):
    def wrapped(*args, **kwargs):
        out = function(*args, **kwargs)
        if 'P' not in out and 'accidental' not in out:
            graph, kmode, lmode, cp, cm, co = args[:6]
            draw = _DRAW_LOOKUP[tuple(sorted(co.items()))]
            record = {'graph': _ACTIVE_GRAPH, 'draw': draw, 'K': kmode, 'L': lmode,
                      'c': [cp, cm, kwargs.get('cperp', 0)]}
            if 'exactly on shell' in out:
                record.update(category='on_shell', line=out['exactly on shell'])
            elif 'singular gauge denominator' in out:
                record.update(category='singular_gauge', line=out['singular gauge denominator'])
            else:
                assert 'lower bound' in out and F(out['lower bound']) > 0, out
                record.update(category='positive_lower_bound', lower=str(out['lower bound']),
                              denominators=out['denominators'])
            _OMITTED.append(record)
        return out
    return wrapped


def _init_power(process, gauge, x, y):
    global _RUNNER, _POINT_CONTEXT, _DRAW_LOOKUP
    _RUNNER = _load_program('run_power.py', '_survey_power_program', process, gauge)
    _POINT_CONTEXT = point_context(F(x), F(y), (S,))
    _POINT_CONTEXT.__enter__()
    _DRAW_LOOKUP = {tuple(sorted(P.coefficients(random.Random(1000 + draw)).items())): draw for draw in range(2)}
    P.region = _capture(P.region)
    Z.region = _capture(Z.region)


def _power_worker(name):
    global _ACTIVE_GRAPH, _OMITTED
    _ACTIVE_GRAPH, _OMITTED = name, []
    rows = _RUNNER.work(name)
    return name, rows, _OMITTED


def run_power(point, process, gauge, workers):
    x, y = POINTS[point]
    names = graph_names(process, gauge)
    rows, skipped, omitted = [], [], []
    started = time.monotonic()
    with mp.get_context('fork').Pool(workers, initializer=_init_power,
                                   initargs=(process, gauge, str(x), str(y))) as pool:
        for completed, (name, values, exclusions) in enumerate(pool.imap_unordered(_power_worker, names), 1):
            rows.extend(value for value in values if 'accidental' not in value)
            skipped.extend(value for value in values if 'accidental' in value)
            omitted.extend(exclusions)
            print(f'{point} {process} {gauge}: {completed}/{len(names)} graphs, '
                  f'{int(time.monotonic()-started)} seconds', flush=True)
    for records in (rows, skipped, omitted):
        records.sort(key=row_key)
    keys = [row_key(row) for records in (rows, skipped, omitted) for row in records]
    expected = expected_keys(process, names)
    assert len(keys) == len(set(keys)), 'A region was counted twice'
    assert set(keys) == expected, 'The survey did not account for every region'
    return {'process': process, 'gauge': gauge, 'x': str(x), 'y': str(y), 'graphs': names,
            'attempted': len(expected), 'rows': rows, 'skipped': skipped, 'omitted': omitted,
            'assumptions': ASSUMPTIONS}


def _full_rank_mod_prime(rows, prime=65521):
    """A full column rank over a prime field certifies full rank over the rationals."""
    assert all(F(value).denominator == 1 for row in rows for value in row)
    matrix = [[int(value) % prime for value in row] for row in rows]
    rank = 0
    for column in range(6):
        pivot = next((index for index in range(rank, len(matrix)) if matrix[index][column]), None)
        if pivot is None:
            continue
        matrix[rank], matrix[pivot] = matrix[pivot], matrix[rank]
        inverse = pow(matrix[rank][column], -1, prime)
        matrix[rank] = [(value * inverse) % prime for value in matrix[rank]]
        for index in range(rank + 1, len(matrix)):
            factor = matrix[index][column]
            if factor:
                matrix[index] = [(a - factor * b) % prime for a, b in zip(matrix[index], matrix[rank])]
        rank += 1
        if rank == 6:
            return True
    return False


_EXACT_KIND_CACHE = {}


def exact_kind_of_scaling(graph, base, routing, vector, gauge_lines=()):
    vector = tuple(F(value) for value in vector)
    key = (P.X0, P.Y0, graph.name, base, vector,
           tuple(value if vector[3+index] != vector[index] else 0 for index, value in enumerate(routing)),
           tuple(gauge_lines))
    if key not in _EXACT_KIND_CACHE:
        flat = False
        result = None
        for route, shift, qshift in S.parametrisations(vector, routing):
            rows = S.tie_rows(graph, base, route, vector, shift, qshift, gauge_lines)
            if rows and _full_rank_mod_prime(rows):
                continue
            basis = S._nullspace(rows)
            if not basis:
                continue
            flat = True
            if any(S.regulator(direction) == 'dimensional' for direction in basis):
                result = 'dimensional'
                break
        _EXACT_KIND_CACHE[key] = result or ('rapidity' if flat else 'isolated')
    return _EXACT_KIND_CACHE[key]


def _read_gzip_text(path, *args, **kwargs):
    return io.StringIO(json.dumps(read_result(path), sort_keys=True))


def run_classes(directory, point, process):
    x, y = POINTS[point]
    program = _load_program('classes_power.py', '_survey_class_program', process)
    parts = [process] + ([process + 'loops'] if process in ('hh', 'aa') else []) + [process + 'x']
    program.GAUGES = {label: [str(directory / point / f'power_{part}_{gauge}.json.gz') for part in parts]
                      for gauge, label in GAUGE_LABELS.items()}
    for gauge in GAUGES:
        for part in parts:
            record = read_result(directory / point / f'power_{part}_{gauge}.json.gz')
            assert (record['process'], record['gauge'], F(record['x']), F(record['y'])) == (part, gauge, x, y)
    program.open = _read_gzip_text
    program._lines_cache.clear()
    _EXACT_KIND_CACHE.clear()
    original_kind = S.kind_of_scaling
    S.kind_of_scaling = exact_kind_of_scaling
    try:
        with point_context(x, y, (S,)):
            table = program.load()
            output = []
            all_cells = []
            summary = {label: Counter() for label in GAUGE_LABELS.values()}
            noscale = Counter()
            for key, per_gauge in table.items():
                leading = [label for label in GAUGE_LABELS.values() if program.leading(per_gauge[label])]
                all_cells.append({
                    'type': key[0], 'K': key[1], 'L': key[2], 'surface': key[3],
                    'hard subgraphs': [list(blob) for blob in key[4]],
                    'cells': {label: {'power': {component: str(power) for component, power in per_gauge[label]['P'].items()},
                                      'kinds': sorted(per_gauge[label]['kinds']),
                                      'no_scale': per_gauge[label]['no scale'],
                                      'graphs': sorted(per_gauge[label]['graphs']),
                                      'pT_blind': per_gauge[label]['blind'],
                                      'leading_rows': [[*row[:-1], list(row[-1])] for row in sorted(per_gauge[label]['rows'])]}
                              for label in GAUGE_LABELS.values()},
                })
                for label in GAUGE_LABELS.values():
                    if not program.leading(per_gauge[label]) and per_gauge[label]['no scale']:
                        noscale[label] += 1
                if not leading:
                    continue
                verdict, reason = program.verdict(key)
                kinds = {label: ('isolated' if 'isolated' in per_gauge[label]['kinds'] else
                                 'rapidity' if 'rapidity' in per_gauge[label]['kinds'] else 'not evaluated')
                         for label in leading}
                for label in leading:
                    summary[label][(verdict, reason, kinds[label])] += 1
                output.append({
                    'type': key[0], 'K': key[1], 'L': key[2], 'surface': key[3],
                    'hard subgraphs': [list(blob) for blob in key[4]], 'leading in': leading, 'kind': kinds,
                    'ends of the overlap': program.ends(per_gauge['Feynman']) if kinds.get('Feynman') == 'rapidity' else [],
                    'power': {label: {component: str(power) for component, power in per_gauge[label]['P'].items()}
                              for label in GAUGE_LABELS.values() if per_gauge[label]['P']},
                    'leading rows without scale': {label: per_gauge[label]['no scale']
                                                   for label in GAUGE_LABELS.values() if per_gauge[label]['no scale']},
                    'graphs': sorted(set().union(*(per_gauge[label]['graphs'] for label in leading))),
                    'pT blind': all(per_gauge[label]['blind'] for label in leading),
                    'verdict': verdict, 'reason': reason,
                })
            output.sort(key=class_key)
            all_cells.sort(key=class_key)
            return {'process': process, 'x': str(x), 'y': str(y), 'classes': output,
                    'all_class_cells': all_cells,
                    'leading classes with a scale': {label: sum(label in row['leading in'] for row in output)
                                                    for label in GAUGE_LABELS.values()},
                    'classes whose leading rows are all without scale': dict(noscale),
                    'summary': {label: [{'verdict': code, 'reason': text, 'kind': kind, 'classes': number}
                                        for (code, text, kind), number in sorted(values.items())]
                                for label, values in summary.items()},
                    'rank_method': 'Exact prime-field full-rank certificates, with Fraction nullspaces otherwise.',
                    'assumptions': ASSUMPTIONS}
    finally:
        S.kind_of_scaling = original_kind


def _exact_value(value, key=''):
    if key in ('P', 'power', 'lower'):
        if isinstance(value, dict):
            return {name: _exact_value(part, key) for name, part in value.items()}
        return None if value is None else F(value)
    if isinstance(value, dict):
        return {name: _exact_value(part, name) for name, part in value.items()}
    if isinstance(value, list):
        return [_exact_value(part, key) for part in value]
    return value


def compare_rows(old, new):
    assert old['process'] == new['process'] and old['gauge'] == new['gauge']
    def indexed(result):
        values = {}
        for status in ('rows', 'skipped', 'omitted'):
            for row in result[status]:
                key = row_key(row)
                assert key not in values
                values[key] = {'status': status, 'record': row}
        return values
    left, right = indexed(old), indexed(new)
    differences = []
    for key in sorted(set(left) | set(right)):
        a, b = left.get(key), right.get(key)
        if _exact_value(a) != _exact_value(b):
            differences.append({'key': list(key[:-1]) + [list(key[-1])], 'original': a, 'equal_mass': b})
    return {'process': old['process'], 'gauge': old['gauge'], 'original_regions': len(left),
            'equal_mass_regions': len(right), 'same_keys': set(left) == set(right),
            'equal': not differences,
            'old_only': [row['key'] for row in differences if row['equal_mass'] is None],
            'new_only': [row['key'] for row in differences if row['original'] is None],
            'identical_rows': len(set(left) & set(right)) - sum(row['original'] is not None and row['equal_mass'] is not None
                                                              for row in differences),
            'differences': differences}


def compare_classes(old, new):
    assert old['process'] == new['process']
    left = {class_key(row): row for row in old['classes']}
    right = {class_key(row): row for row in new['classes']}
    assert len(left) == len(old['classes']) and len(right) == len(new['classes'])
    differences = []
    for key in sorted(set(left) | set(right)):
        a, b = left.get(key), right.get(key)
        if _exact_value(a) != _exact_value(b):
            differences.append({'key': list(key[:-1]) + [[[part for part in blob] for blob in key[-1]]],
                                'original': a, 'equal_mass': b})
    per_gauge = {}
    for label in GAUGE_LABELS.values():
        a = {key for key, row in left.items() if label in row['leading in']}
        b = {key for key, row in right.items() if label in row['leading in']}
        power_differences = []
        for key in sorted(a & b):
            if _exact_value(left[key]['power'].get(label, {}), 'power') != _exact_value(right[key]['power'].get(label, {}), 'power'):
                power_differences.append({'class': list(key[:-1]) + [[[part for part in blob] for blob in key[-1]]],
                                          'original': left[key]['power'].get(label, {}),
                                          'equal_mass': right[key]['power'].get(label, {})})
        per_gauge[label] = {'original_classes': len(a), 'equal_mass_classes': len(b),
                            'same_leading_class_keys': a == b,
                            'same_class_powers': a == b and not power_differences,
                            'power_differences': power_differences}
    aggregate_differences = []
    for field in ('leading classes with a scale', 'classes whose leading rows are all without scale', 'summary', 'all_class_cells'):
        if _exact_value(old.get(field)) != _exact_value(new.get(field)):
            aggregate_differences.append({'field': field, 'original': old.get(field), 'equal_mass': new.get(field)})
    return {'process': old['process'], 'same_class_keys': set(left) == set(right),
            'equal': not differences and not aggregate_differences,
            'old_only': [row['key'] for row in differences if row['equal_mass'] is None],
            'new_only': [row['key'] for row in differences if row['original'] is None],
            'identical_class_records': not differences, 'gauges': per_gauge, 'differences': differences,
            'aggregate_differences': aggregate_differences}


def comparison(directory):
    row_results = []
    for process in PARTS:
        for gauge in GAUGES:
            name = f'power_{process}_{gauge}.json.gz'
            row_results.append(compare_rows(read_result(directory / 'survey' / name),
                                            read_result(directory / 'equal_mass' / name)))
    class_results = []
    for process in ('hh', 'aa', 'zz'):
        name = f'classes_{process}.json.gz'
        class_results.append(compare_classes(read_result(directory / 'survey' / name),
                                              read_result(directory / 'equal_mass' / name)))
    return {'points': {name: [str(x), str(y)] for name, (x, y) in POINTS.items()},
            'row_comparisons': row_results, 'class_comparisons': class_results,
            'assumptions': ASSUMPTIONS}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--points', nargs='+', choices=POINTS, default=list(POINTS))
    parser.add_argument('--parts', nargs='+', choices=PARTS, default=list(PARTS))
    parser.add_argument('--gauges', nargs='+', choices=GAUGES, default=list(GAUGES))
    parser.add_argument('--only', choices=('power', 'classes', 'compare', 'all'), default='all')
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        parser.error('workers must be between 1 and 16')
    args.output = args.output.resolve()
    if args.only in ('power', 'all'):
        for point in args.points:
            for process in args.parts:
                for gauge in args.gauges:
                    path = args.output / point / f'power_{process}_{gauge}.json.gz'
                    if path.exists() and args.resume:
                        old = read_result(path)
                        assert (old['process'], old['gauge'], F(old['x']), F(old['y'])) == (process, gauge, *POINTS[point])
                        print(f'Using checked result: {point} {process} {gauge}', flush=True)
                        continue
                    if path.exists():
                        raise FileExistsError('Use a new output directory or --resume')
                    write_result(path, run_power(point, process, gauge, args.workers))
    if args.only in ('classes', 'all'):
        for point in args.points:
            for process in ('hh', 'aa', 'zz'):
                path = args.output / point / f'classes_{process}.json.gz'
                if path.exists() and args.resume:
                    read_result(path)
                    continue
                if path.exists():
                    raise FileExistsError('Use a new output directory or --resume')
                print(f'Classifying: {point} {process}', flush=True)
                result = run_classes(args.output, point, process)
                write_result(path, result)
                print(json.dumps(result['leading classes with a scale'], sort_keys=True), flush=True)
    if args.only in ('compare', 'all'):
        result = comparison(args.output)
        path = args.output / 'comparison.json.gz'
        if path.exists():
            if not args.resume or read_result(path) != dict(result, sha256=digest(result)):
                raise FileExistsError('A different comparison already exists')
        else:
            write_result(path, result)
        brief = []
        for row in result['class_comparisons']:
            aggregates = []
            for change in row['aggregate_differences']:
                old, new = change['original'], change['equal_mass']
                record = {'field': change['field']}
                if change['field'] == 'all_class_cells':
                    left = {class_key(value): value for value in old}
                    right = {class_key(value): value for value in new}
                    record['changed_cells'] = sum(_exact_value(left.get(key)) != _exact_value(right.get(key))
                                                  for key in set(left) | set(right))
                aggregates.append(record)
            brief.append({'process': row['process'], 'gauges': row['gauges'],
                          'identical_class_records': row['identical_class_records'],
                          'aggregate_difference_fields': len(aggregates), 'aggregate_differences': aggregates})
        print('Comparison:', json.dumps(brief, sort_keys=True), flush=True)


if __name__ == '__main__':
    main()
