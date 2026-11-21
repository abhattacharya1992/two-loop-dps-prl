#!/usr/bin/env python3
"""Regression checks for T9's single shared graph implementation.

These reference hashes come from the original public graphs.py before the
adaptation and cover all 54 canonical graph momentum routings and forest terms.
"""
import hashlib
import json
import unittest

from graphs import Graph, all_graphs, forest_terms
from pinch_scan.graphs import Graph as CanonicalGraph, all_graphs as canonical_all_graphs


def digest(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


class SharedGraphs(unittest.TestCase):
    def test_reuses_canonical_class(self):
        self.assertIs(type(Graph('k|rb')), CanonicalGraph)
        names = [g.name for g in all_graphs()]
        self.assertEqual(len(names), len(set(names)))
        self.assertEqual(len(names), 54)
        self.assertEqual(names, [g.name for g in canonical_all_graphs()])
        with self.assertRaises(ValueError):
            Graph('a1|a1')
        # The old scalar interface retained this suffix but used canonical routing.
        suffix = Graph('k|rb@k:1:ell:1')
        plain = Graph('k|rb')
        self.assertEqual(suffix.name, 'k|rb@k:1:ell:1')
        self.assertEqual(suffix.mom, plain.mom)
        self.assertEqual(suffix.edges, plain.edges)

    def test_graph_routings_pinned(self):
        records = [dict(name=g.name, edges=g.edges, vertices=g.vertices,
                        mom=g.mom, ext=dict(g.ext)) for g in all_graphs()]
        self.assertEqual(digest(records),
                         '81926fcce46c5ccceac0876553cd96d87553c45a3d047f3ece8b14cdc9112956')

    def test_symanzik_forests_pinned(self):
        records = [(g.name, list(forest_terms(g))) for g in all_graphs()]
        self.assertEqual(digest(records),
                         '488dc1378859925fcdbbd83e730b11103c165e15b13256bc4d67f74a7eea584e')


if __name__ == '__main__':
    unittest.main(verbosity=2)
