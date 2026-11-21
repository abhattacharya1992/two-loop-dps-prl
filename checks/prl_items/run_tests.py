#!/usr/bin/env python3
"""The test suite of the PRL confirmation checks (items 1 and 2), run by `make test`.

Each part runs in its own process, in its own directory, because items 1 and 2 and the scan
programs contain modules of the same name (controls.py, run_power.py). A part passes only if every
command exits with 0, the unittest summary reports exactly the expected number of tests, and no
test is skipped or marked as an expected failure. A removed, renamed or skipped test therefore makes
the suite fail.

    python3 run_tests.py
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PY = sys.executable

# The scan's own tests (checks/pinch_scan, make test) are not part of this suite:
# two of their cross-checks use floating tolerances (numpy einsum at 1e-9, HiGHS at 1e-7), and the
# scan reads its powers off with a floating valuation. Items 1 and 2 use only the exact parts of the
# scan programs (graphs, regions, labellings, exact LPs, exact numerators).
PARTS = [
    ('census of graphs, regions, configurations; runner', HERE,
     [[PY, 'census.py'], [PY, '-m', 'unittest', '-v', 'test_census']], 19),
    ('item 1: hard exchanges between the subprocesses', os.path.join(HERE, 'item1'),
     [[PY, 'poly.py'], [PY, '-m', 'unittest', '-v', 'test_item1']], 18),
    ('item 2: soft gluons at the effective vertices; ZZ', os.path.join(HERE, 'item2'),
     [[PY, '-m', 'unittest', '-v', 'test_item2']], 20),
    ('T7: original and equal-mass evidence', HERE,
     [[PY, '-m', 'unittest', '-v', 'test_t7_evidence']], 8),
    ('T12: two-point survey, classes and exact witnesses', HERE,
     [[PY, '-m', 'unittest', '-v', 'test_t12_survey']], 24),
]

RAN = re.compile(r'^Ran (\d+) tests? in ', re.M)
STATUS = re.compile(r'^(OK|FAILED)(?: \(([^)]*)\))?\s*$', re.M)


def unittest_summary(text):
    ran = RAN.findall(text)
    status = STATUS.findall(text)
    if len(ran) != 1 or len(status) != 1:
        return None
    return int(ran[0]), status[0][0], status[0][1]


def run_part(name, cwd, cmds, expected):
    env = dict(os.environ, PYTHONHASHSEED='0', PYTHONDONTWRITEBYTECODE='1')
    problems, n_tests = [], None
    for cmd in cmds:
        p = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
        text = p.stdout + p.stderr
        if p.returncode != 0:
            problems.append(f'{" ".join(cmd[1:])}: exit code {p.returncode}\n' + '\n'.join(text.splitlines()[-25:]))
            continue
        summary = unittest_summary(text)
        if summary is None:
            continue                       # not a unittest command (census.py, poly.py)
        n, status, extra = summary
        n_tests = n
        if status != 'OK':
            problems.append(f'{" ".join(cmd[1:])}: {status} ({extra})')
        if extra:
            problems.append(f'{" ".join(cmd[1:])}: {extra} (skipped or expected failures are not allowed)')
        if n != expected:
            problems.append(f'{" ".join(cmd[1:])}: ran {n} tests, expected {expected}')
    if n_tests is None and not problems:
        problems.append('no unittest summary found')
    return n_tests, problems


def main():
    total, failed = 0, []
    print(f'{"part":58s} {"tests":>6s}  result')
    for name, cwd, cmds, expected in PARTS:
        n, problems = run_part(name, cwd, cmds, expected)
        total += n or 0
        print(f'{name:58s} {str(n):>6s}  {"ok" if not problems else "FAILED"}')
        for pr in problems:
            failed.append(f'[{name}] {pr}')
    print(f'{"total":58s} {total:>6d}  {"ok" if not failed else "FAILED"}')
    if failed:
        print()
        for f in failed:
            print(f)
        raise SystemExit(1)


if __name__ == '__main__':
    main()
