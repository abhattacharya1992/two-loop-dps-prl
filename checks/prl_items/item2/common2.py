#!/usr/bin/env python3
"""Shared setup for item 2: paths to the scan programs (imported unchanged), JSON with SHA-256."""
import hashlib
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCAN = os.path.normpath(os.path.join(HERE, '..', '..', 'pinch_scan'))
ITEM1 = os.path.normpath(os.path.join(HERE, '..', 'item1'))
# item1 and the scan directory also contain controls.py and run_power.py; this directory comes first
for p in (ITEM1, SCAN):
    if p not in sys.path:
        sys.path.append(p)
if HERE in sys.path:
    sys.path.remove(HERE)
sys.path.insert(0, HERE)


def sha256_of(obj):
    return hashlib.sha256(json.dumps(obj, sort_keys=True, separators=(',', ':')).encode()).hexdigest()


def write_json(path, obj):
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
