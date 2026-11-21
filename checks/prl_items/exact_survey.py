#!/usr/bin/env python3
"""Exact polynomial certificates for individual HH, AA and ZZ survey records.

The unchanged graph and numerator programs are evaluated on the existing Poly
type with rational coefficients and a formal t = sqrt(lambda). Powers are
obtained from exact polynomial valuations. The result certifies only the supplied graph, routing, coefficient
draw, kinematic point and gauge; it does not certify the rest of the survey.

    python3 exact_survey.py --results results/survey \
        --output regenerated_certificates.json.gz --workers 4

This command repeats the ZZ normalization checks and every recorded certificate.
"""
import argparse
from fractions import Fraction as F
import multiprocessing as mp
from pathlib import Path
import random

from scan_point import P, PL, Z, point_context
from graphs import from_name
from item1.poly import Poly, T
import zz_polynomials as ZP


def _valuation(value):
    return Poly.lift(value).t_valuation()


def rational_powers(values):
    return None if values is None else {
        key: None if value is None else F(value) for key, value in values.items()}


def exact_region(process, graph_name, draw, kmode, lmode, routing, x, y,
                 gauge_name='feynman'):
    """Return exact numerator, denominator and total lambda powers.

    Closed ghost and quark loops use the same numerator substitutions and gluon
    line sets as the survey. A zero denominator polynomial is rejected rather
    than assigned a finite power.
    """
    if process not in ('hh', 'hhloops', 'hhx', 'aa', 'aaloops', 'aax', 'zz', 'zzx'):
        raise NotImplementedError('This certificate covers the HH, AA and ZZ survey parts')
    if isinstance(x, float) or isinstance(y, float):
        raise TypeError('Kinematic fractions must be exact')
    if gauge_name not in ('feynman', 'axial2'):
        raise ValueError('Select Feynman gauge or n = 3 p1 + 2 p2')
    x, y = F(x), F(y)
    if not (0 < x < 1 and 0 < y < 1):
        raise ValueError('The fractions must lie strictly between zero and one')
    if draw not in (0, 1):
        raise ValueError('The survey uses coefficient draws zero and one')
    cp, cm, ct = routing
    graph_base, _, tag = graph_name.partition('#')
    if bool(tag) != process.endswith('loops'):
        raise ValueError('A closed-loop substitution must use the corresponding process part')
    graph = from_name(graph_base)
    gauge = None if gauge_name == 'feynman' else P.AXIAL_M
    model = 'A' if process.startswith('aa') else 'H'
    coefficients = P.coefficients(random.Random(1000 + draw))
    K, L, q = P.momenta(kmode, lmode, cp, cm, coefficients, T, x, y, ct)
    external = {'K': P.sud(*K), 'L': P.sud(*L),
                'p1': P.sud(F(1), F(0), F(0), F(0)),
                'p2': P.sud(F(0), F(1), F(0), F(0)),
                'Q1': P.sud(x, y, *q)}
    momenta = {name: P.add(*(P.scale(coefficient, external[symbol])
                            for symbol, coefficient in graph.mom[name].items()))
               for name, _, _, _ in graph.edges}
    denominators = {name: _valuation(P.dot(vector, vector))
                    for name, vector in momenta.items()}
    if any(value is None for value in denominators.values()):
        raise ArithmeticError('An exactly on-shell line has no finite denominator valuation')
    if process.startswith('zz'):
        gluons = [name for name, _, _, parent in graph.edges if parent not in Z.LINES]
        tensors = ZP.numerators(graph, momenta, external, 1, q, gauge, x, y)
    elif tag:
        permitted = {value for value, _, _ in PL.variants(gauge)}
        if tag not in permitted:
            raise ValueError('The loop substitution does not belong to this gauge')
        numerator = PL.numerator_function(tag[:-1], 1 if tag[-1] == '+' else -1, model)
        gluons = PL.outer_gluons(graph)
        tensors = numerator(graph, momenta, external, gauge)
    else:
        gluons = list(momenta)
        tensors = P.numerators(graph, momenta, external, gauge, model)
    gauge_denominators = ({name: _valuation(P.dot(momenta[name], gauge)) for name in gluons}
                          if gauge is not None else {})
    if any(value is None for value in gauge_denominators.values()):
        raise ArithmeticError('An identically zero axial denominator has no finite valuation')
    best = {component: None for component in (('v2+a2', 'va') if process.startswith('zz') else ('0', '2'))}
    witnesses = {}
    for structure, tensor in enumerate(tensors):
        combinations = ({'v2+a2': tensor[0], 'va': tensor[1]} if process.startswith('zz') else {
            '0': (tensor[1][1] + tensor[2][2], tensor[1][2] - tensor[2][1]),
            '2': (tensor[1][1] - tensor[2][2], tensor[1][2] + tensor[2][1]),
        })
        for component, values in combinations.items():
            for combination, value in enumerate(values):
                polynomial = Poly.lift(value)
                if any(s_degree for _, s_degree in polynomial.c):
                    raise ArithmeticError('The witness must be a polynomial in t alone')
                power = polynomial.t_valuation()
                if power is not None and (best[component] is None or power < best[component]):
                    best[component] = power
                    witnesses[component] = {'structure': structure, 'combination': combination,
                                            't_power': power,
                                            'coefficient': str(polynomial.c[(power, 0)])}
    measure = P.K_MODES[kmode] + P.L_MODES[lmode]
    base_power = F(measure) - F(sum(denominators.values()), 2) - sum(gauge_denominators.values())
    powers = {component: None if power is None else str(base_power + F(power, 2))
              for component, power in best.items()}
    return {'process': process, 'graph': graph_name, 'draw': draw, 'K': kmode, 'L': lmode,
            'c': list(routing), 'x': str(x), 'y': str(y), 'gauge': gauge_name,
            'measure': str(measure), 'denominator_t_powers': denominators,
            'gauge_denominator_t_powers': gauge_denominators,
            'numerator_t_powers': best, 'leading_coefficients': witnesses, 'P': powers,
            'method': 'Exact polynomial arithmetic in t with rational coefficients.'}


def certify_change(case):
    """Certify one recorded power or status change at both survey points."""
    from survey import POINTS
    name, draw, kmode, lmode, routing = case['key']
    paired = {}
    for label, point in (('original', 'survey'), ('equal_mass', 'equal_mass')):
        x, y = POINTS[point]
        with point_context(x, y):
            certificate = exact_region(case['process'], name, draw, kmode, lmode, routing,
                                       x, y, case['gauge'])
            _, surface = P.surface(from_name(name.split('#')[0]), kmode, lmode,
                                    routing[0], routing[1], P.coefficients(random.Random(1000 + draw)),
                                    x=x, y=y, cperp=routing[2])
        sampled = case[label]['record'].get('P')
        agrees = (None if sampled is None else
                  {key: None if value is None else F(value) for key, value in sampled.items()} ==
                  {key: None if value is None else F(value) for key, value in certificate['P'].items()})
        leading = surface['pinch'] and any(F(power) <= 0 for power in certificate['P'].values()
                                           if power is not None)
        paired[label] = {'certificate': certificate, 'pinch': surface['pinch'],
                         'leading_pinch': leading, 'sampled_status': case[label]['status'],
                         'sampled_P': sampled, 'sampled_agrees': agrees}
    return {'process': case['process'], 'gauge': case['gauge'], 'key': case['key'], **paired,
            'same_exact_P': rational_powers(paired['original']['certificate']['P'])
            == rational_powers(paired['equal_mass']['certificate']['P'])}


def certificate_identity(case):
    return case['process'], case['gauge'], *case['key'][:-1], tuple(case['key'][-1])


def changed_cases(comparison):
    """All changed power or status records, retaining the supplied observations."""
    cases = []
    for part in comparison['row_comparisons']:
        for change in part['differences']:
            original, equal_mass = change['original'], change['equal_mass']
            if original is None or equal_mass is None:
                raise AssertionError('The two surveys must account for the same region keys')
            if (original['status'] != equal_mass['status']
                    or rational_powers(original['record'].get('P'))
                    != rational_powers(equal_mass['record'].get('P'))):
                cases.append({'process': part['process'], 'gauge': part['gauge'], **change})
    keys = [certificate_identity(case) for case in cases]
    if len(keys) != len(set(keys)):
        raise AssertionError('A changed region was listed twice')
    return sorted(cases, key=certificate_identity)


def certificate_document(comparison, certificates):
    expected = {certificate_identity(case) for case in changed_cases(comparison)}
    actual = [certificate_identity(case) for case in certificates]
    if len(actual) != len(set(actual)) or set(actual) != expected:
        raise AssertionError('The certificates do not cover exactly the changed regions')
    return {
        'scope': 'Exact polynomial checks of all HH, AA and ZZ power or status changes between the two stored surveys. The remaining survey records retain the numerical power-extraction assumptions.',
        'complete': True, 'expected_pairs': len(expected), 'zz_equivalence_checks': 24,
        'source_comparison_sha256': comparison['sha256'],
        'certificates': sorted(certificates, key=certificate_identity),
    }


def main():
    from survey import read_result, write_result
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results', type=Path, default=Path(__file__).resolve().parent / 'results' / 'survey')
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=4)
    args = parser.parse_args()
    if not 1 <= args.workers <= 16:
        parser.error('workers must lie between one and sixteen')
    if args.output.exists():
        raise FileExistsError('Choose a new output file')
    comparison = read_result(args.results / 'comparison.json.gz')
    cases = changed_cases(comparison)
    if ZP.selftest() != 24:
        raise AssertionError('The ZZ equivalence check count changed')
    print('24 exact ZZ equivalence checks passed', flush=True)
    certificates = []
    with mp.get_context('fork').Pool(args.workers) as pool:
        for result in pool.imap_unordered(certify_change, cases, chunksize=1):
            certificates.append(result)
            print(f'{len(certificates)}/{len(cases)} paired certificates: '
                  f'{result["process"]} {result["gauge"]} {result["key"]}', flush=True)
    checksum = write_result(args.output, certificate_document(comparison, certificates))
    print(f'Completed {len(certificates)} paired certificates; sha256 {checksum}', flush=True)


if __name__ == '__main__':
    main()
