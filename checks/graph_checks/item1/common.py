#!/usr/bin/env python3
"""Shared setup: the scan programs of checks/pinch_scan are imported unchanged."""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCAN = os.path.normpath(os.path.join(HERE, '..', '..', 'pinch_scan'))
if SCAN not in sys.path:
    sys.path.insert(0, SCAN)

import power as P          # noqa: E402
import graphs as G         # noqa: E402

DRAWS = (0, 1)              # coefficient draws random.Random(1000 + draw), as in run_power.py
GAUGES = {'feynman': None, 'axial': P.AXIAL_N, 'axial2': P.AXIAL_M}


def sha256_of(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def write_json(path, obj):
    """writes obj with an added field 'sha256' of its content (without that field)"""
    obj = dict(obj)
    obj.pop('sha256', None)
    obj['sha256'] = sha256_of(obj)
    with open(path, 'w') as f:
        json.dump(obj, f, indent=1, sort_keys=True)
    return obj['sha256']


def read_json(path, verify=True):
    with open(path) as f:
        obj = json.load(f)
    if verify:
        stored = obj.pop('sha256', None)
        if stored != sha256_of(obj):
            raise ValueError(f'{path}: SHA-256 does not match its content')
        obj['sha256'] = stored
    return obj


def region_keys(graph_names, kmodes=None, lmodes=None):
    """the full list of scanned regions, independently of the programs that process them"""
    keys = []
    for name in graph_names:
        for draw in DRAWS:
            for kmode in (kmodes or list(P.K_MODES)):
                for lmode in (lmodes or list(P.L_MODES)):
                    for cp, cm, ct in P.routings(kmode, lmode):
                        keys.append(f'{name}/{draw}/{kmode}/{lmode}/{cp},{cm},{ct}')
    return keys
