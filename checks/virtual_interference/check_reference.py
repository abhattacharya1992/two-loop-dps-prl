#!/usr/bin/env python3
"""Regression check of selected points of the bc8d7f3 amplitude archive."""

import argparse
import csv
import math
from pathlib import Path

# Values in order: highest two logs, all terms except r0, complete DPS.
EXPECTED = {
    ('hh', '1/4', 'forward', '4'): (0.3153066706008016, 0.8833731219020672, 0.8737794688026425),
    ('hh', '1/2', 'forward', '4'): (0.2559107943729103, 0.845735730331432, 0.8310099620255863),
    ('hh', '2/3', 'forward', '4'): (0.2145275672567394, 0.8040955270757875, 0.7827816298337179),
    ('hh', '1/2', 'forward', '6'): (0.48849098849044276, 0.9312737767275994, 0.9247119119615924),
    ('aa', '1/4', 'forward', '4'): (0.34126462663040924, 0.8748729296047647, 0.8647246896084019),
    ('aa', '1/2', 'forward', '4'): (0.28202445549013155, 0.8311932281875536, 0.8151132307801207),
    ('aa', '2/3', 'forward', '4'): (0.24076851386466258, 0.7824270800472751, 0.7585775239594512),
    ('aa', '1/2', 'forward', '6'): (0.5095149800379399, 0.9288239421632587, 0.9220422737712978),
    ('zz', '1/4', 'wide', '3'): (0.36576456193820134, 0.8153136756919042, 0.8994646996622845),
    ('zz', '1/2', 'wide', '4'): (0.3090973722281121, 0.8480340316953451, 0.9044349330001161),
    ('zz', '2/3', 'wide', '5'): (0.2997267520768905, 0.8815924798841617, 0.893440433774948),
    ('zz', '1/2', 'forward', '8'): (0.7816247272090676, 0.9704142659845372, 0.9902425613233904),
}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('csv', type=Path, nargs='?',
                   default=Path('checks/virtual_interference/data/virtual_interference.csv'))
    args = p.parse_args()
    with args.csv.open(newline='') as f:
        rows = {(r['process'], r['beta'], r['scan'], r['index']): r for r in csv.DictReader(f)}
    for key, expected in EXPECTED.items():
        if key not in rows:
            raise SystemExit(f'Missing reference point: {key}')
        actual = [float(rows[key][f'ratio_{k}']) for k in ('logs', 'no_r0', 'dps')]
        if not all(math.isfinite(a) and abs(a-b) <= 1e-9
                   for a, b in zip(actual, expected)):
            raise SystemExit(f'Regression failed: {key}, calculated {actual}, expected {expected}')
        print(f"{key}: " + ', '.join(f'{100*a:.4f}%' for a in actual))
    print(f'All {len(EXPECTED)} reference points passed.')


if __name__ == '__main__':
    main()
