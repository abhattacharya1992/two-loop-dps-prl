#!/usr/bin/env python3
"""Evaluate the existing ZZ numerator contraction on rational polynomials.

The original routine's integer clearing and logarithmic normalization are for
evaluation at numerical momenta. With physical polynomial momenta no integer
clearing is needed. The contraction is reused unchanged; only the final four
normalization statements are omitted after their syntax has been checked.
"""
import ast
import inspect
import random
from fractions import Fraction as F

from scan_point import P, Z
from item1.poly import Poly, T
from graphs import from_name


def polarisations(ints, D, q, x, y):
    """The same analytic polarization vectors, without integer clearing."""
    result = []
    for fx, fy, sign, coefficients in (
            (x, y, 1, (F(3, 5), F(-4, 7), F(5, 9))),
            (1 - x, 1 - y, -1, (F(-2, 3), F(7, 11), F(3, 8)))):
        longitudinal = P.sud(fx, -fy, F(0), F(0))
        first = P.sud(sign * q[0] / (2 * fy), F(0), F(1), F(0))
        second = P.sud(sign * q[1] / (2 * fy), F(0), F(0), F(1))
        vector = tuple(coefficients[0] * a + coefficients[1] * b + coefficients[2] * c
                       for a, b, c in zip(first, second, longitudinal))
        result.append((tuple(Poly.lift(value) for value in vector), 1))
    return result


def _contraction():
    tree = ast.parse(inspect.getsource(Z.numerators))
    if len(tree.body) != 1 or not isinstance(tree.body[0], ast.FunctionDef):
        raise AssertionError('The numerator source must contain one function')
    function = tree.body[0]
    tail = function.body[-4:]
    if not (isinstance(tail[0], ast.Assign) and len(tail[0].targets) == 1
            and isinstance(tail[0].targets[0], ast.Name) and tail[0].targets[0].id == 'nquark'
            and isinstance(tail[1], ast.Assign) and len(tail[1].targets) == 1
            and isinstance(tail[1].targets[0], ast.Name) and tail[1].targets[0].id == 'lognorm'
            and isinstance(tail[2], ast.If) and isinstance(tail[2].test, ast.Name)
            and tail[2].test.id == 'gauge' and isinstance(tail[3], ast.Return)
            and isinstance(tail[3].value, ast.Tuple)
            and len(tail[3].value.elts) == 2
            and [value.id for value in tail[3].value.elts if isinstance(value, ast.Name)]
            == ['results', 'lognorm']):
        raise AssertionError('The trailing normalization statements changed')
    for node in ast.walk(tail[2]):
        if isinstance(node, (ast.Assign, ast.AugAssign)):
            targets = node.targets if isinstance(node, ast.Assign) else [node.target]
            if any(not isinstance(target, ast.Name) or target.id != 'lognorm' for target in targets):
                raise AssertionError('The normalization block changes a scientific result')
        if isinstance(node, ast.Name) and node.id == 'results':
            raise AssertionError('The normalization block uses the contracted numerator')
    function.body = function.body[:-4] + [ast.Return(value=ast.Name(id='results', ctx=ast.Load()))]
    function.name = '_polynomial_contraction'
    function.decorator_list = []
    ast.fix_missing_locations(tree)
    namespace = dict(Z.numerators.__globals__)
    namespace['z_polarisations'] = polarisations
    exec(compile(tree, '<polynomial ZZ contraction>', 'exec'), namespace)
    return namespace[function.name]


numerators = _contraction()


def selftest():
    """Match the unchanged routine at two rational t values in 24 cases."""
    coefficients = P.coefficients(random.Random(1000))
    checked = 0
    for name in ('k|r', 'k|leg1', 'leg1|leg2'):
        graph = from_name(name)
        for x, y in ((F(3, 7), F(2, 5)), (F(3, 5), F(2, 5))):
            for gauge in (None, P.AXIAL_M):
                K, L, q = P.momenta('dps', 'soft', 0, 0, coefficients, T, x, y, 0)
                external = {'K': P.sud(*K), 'L': P.sud(*L),
                            'p1': P.sud(F(1), F(0), F(0), F(0)),
                            'p2': P.sud(F(0), F(1), F(0), F(0)), 'Q1': P.sud(x, y, *q)}
                momenta = {line: P.add(*(P.scale(value, external[symbol])
                                         for symbol, value in graph.mom[line].items()))
                           for line, _, _, _ in graph.edges}
                tensors = numerators(graph, momenta, external, 1, q, gauge, x, y)
                for t in (F(2, 37), F(3, 41)):
                    denominators, expected = Z.integrand(graph, 'dps', 'soft', 0, 0, coefficients,
                                                         F(1) / t, gauge, x, y, cperp=0)
                    normalization = F(1)
                    if gauge is not None:
                        for line, _, _, parent in graph.edges:
                            if parent not in Z.LINES:
                                normalization *= Poly.lift(P.dot(momenta[line], gauge)).value(t, 1) ** 2
                    actual = {component: [Poly.lift(tensor[index][part]).value(t, 1) / normalization
                                          for tensor in tensors for part in range(2)]
                              for index, component in enumerate(('v2+a2', 'va'))}
                    if actual != expected:
                        raise AssertionError('The polynomial and numerical-momentum contractions disagree')
                    if denominators != {line: Poly.lift(P.dot(vector, vector)).value(t, 1)
                                        for line, vector in momenta.items()}:
                        raise AssertionError('The polynomial and numerical-momentum denominators disagree')
                    checked += 1
    return checked
