"""Scalar Symanzik polynomials using the canonical momentum-space graph generator.

The graph implementation is imported from checks/pinch_scan/graphs.py.
This module retains only the scalar tree/forest calculation and an adapter
for the existing public Graph(name) interface.
"""
from collections import defaultdict
from itertools import combinations
from pathlib import Path
import sys

_CHECKS_DIR = Path(__file__).resolve().parents[1]
if str(_CHECKS_DIR) not in sys.path:
    sys.path.insert(0, str(_CHECKS_DIR))

from pinch_scan.graphs import Graph as _CanonicalGraph, all_graphs  # noqa: E402


def Graph(name):
    """Preserve the public Graph('k|r') interface and its canonical routing."""
    a, b = name.split('@', 1)[0].split('|')
    graph = _CanonicalGraph(a, b)
    graph.name = name  # old public Graph kept the suffix but used canonical routing
    return graph


def _external(g, vertex):
    """Expand Q2 = p1 + p2 - Q1 for the common graph's external data."""
    if not hasattr(g, 'ext'):
        return g.external(vertex)  # the one-loop Box test also uses forest_terms
    result = defaultdict(int)
    for momentum, sign in g.ext[vertex]:
        if momentum == 'Q2':
            for key, coefficient in (('p1', 1), ('p2', 1), ('Q1', -1)):
                result[key] += sign * coefficient
        else:
            result[momentum] += sign
    return result


def forest_terms(g):
    """Yield complement monomials and component momenta of trees and two-forests."""
    V = len(g.vertices)
    E = len(g.edges)
    for size in (V - 1, V - 2):
        for selected in combinations(range(E), size):
            parent = {vertex: vertex for vertex in g.vertices}

            def find(vertex):
                while parent[vertex] != vertex:
                    vertex = parent[vertex]
                return vertex

            cyclic = False
            for index in selected:
                _, tail, head, _ = g.edges[index]
                root_tail, root_head = find(tail), find(head)
                if root_tail == root_head:
                    cyclic = True
                    break
                parent[root_tail] = root_head
            if cyclic:
                continue

            components = defaultdict(list)
            for vertex in g.vertices:
                components[find(vertex)].append(vertex)
            monomial = tuple(0 if i in selected else 1 for i in range(E))
            if size == V - 1 and len(components) == 1:
                yield 'U', monomial, None
            if size == V - 2 and len(components) == 2:
                momenta = defaultdict(int)
                for vertex in next(iter(components.values())):
                    for label, coefficient in _external(g, vertex).items():
                        momenta[label] += coefficient
                yield 'F', monomial, tuple(momenta[label] for label in ('p1', 'p2', 'Q1'))
