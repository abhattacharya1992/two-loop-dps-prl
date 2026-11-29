#!/usr/bin/env python3
"""Fit-free checks of the two-loop DPS amplitude residuals."""
import argparse
from collections import defaultdict
import csv
from pathlib import Path
import mpmath as mp


SCALAR = {'++': 0, '--': 0, '+-': 2, '-+': 2}
PROJECTIONS = {
    'hh': SCALAR,
    'aa': SCALAR,
    'zz': dict.fromkeys(('++++', '++--', '--++', '----'), 0)
          | dict.fromkeys(('+-++', '+---', '-+++', '-+--'), 2),
}


def amplitude(row, name):
    z = mp.mpc(row[name + '_re'], row[name + '_im'])
    if not mp.isfinite(z):
        raise ValueError('Non-finite amplitude')
    return z


def log_g(row):
    # Re G = ln(pT sqrt(s)/m^2); the imaginary part and the scale shift
    # to the quark-channel logarithm cancel in differences at fixed beta.
    return mp.log(mp.mpf(row['pt_over_m']) * mp.mpf(row['sqrt_s_over_m']))


def residual(row, name):
    return amplitude(row, 'exact') - amplitude(row, name)


def load_groups(path):
    groups = defaultdict(dict)
    scans = defaultdict(set)
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            if row['scan'] != 'forward':
                continue
            process, beta, hel = (row[k] for k in ('process', 'beta', 'helicity'))
            if process not in PROJECTIONS:
                raise ValueError(f'Unknown process: {process}')
            if row['index_kind'] != 'delta_exp':
                raise ValueError('Expected a forward delta scan')
            index = int(row['index'])
            scans[process, beta].add(index)
            if hel not in PROJECTIONS[process]:
                continue
            key = process, beta, hel
            if index in groups[key]:
                raise ValueError(f'Duplicate point: {key}, {index}')
            groups[key][index] = row
    if {p for p, _ in scans} != set(PROJECTIONS):
        raise ValueError('Expected all three processes')
    for (process, beta), indices in scans.items():
        for hel in PROJECTIONS[process]:
            if set(groups[process, beta, hel]) != indices:
                raise ValueError(f'Incomplete scan: {process}, {beta}, {hel}')
    return groups


def check_group(key, points, limit):
    process, beta, hel = key
    nu = PROJECTIONS[process][hel]
    rows = sorted(points.values(), key=lambda r: int(r['index']))
    if len(rows) < 3:
        raise ValueError(f'Insufficient points: {key}')
    a, b = rows[-2:]
    if int(b['index']) - int(a['index']) != 1:
        raise ValueError(f'Nonconsecutive final points: {key}')
    dg = log_g(b) - log_g(a)
    if not mp.isfinite(dg) or dg >= 0:
        raise ValueError(f'Not approaching the forward limit: {key}')
    if a['scheme'] != b['scheme']:
        raise ValueError(f'Mismatched subtraction schemes: {key}')
    if nu == 0:
        # Finite difference of the complex residual, not a polynomial fit.
        with_r0 = (residual(b, 'dps') - residual(a, 'dps')) / dg
        without_r0 = (residual(b, 'no_r0') - residual(a, 'no_r0')) / dg
        test = 'slope'
    else:
        with_r0 = residual(b, 'dps')
        without_r0 = residual(b, 'no_r0')
        test = 'endpoint'
    if abs(without_r0) == 0:
        raise ValueError(f'Zero reference residual: {key}')
    value = abs(with_r0) / abs(without_r0)
    return dict(process=process, beta=beta, helicity=hel, nu=nu, test=test,
                scheme=b['scheme'], previous_index=a['index'], index=b['index'],
                pt_over_m=b['pt_over_m'], pt_GeV=b['pt_GeV'],
                with_r0_re=mp.re(with_r0), with_r0_im=mp.im(with_r0),
                without_r0_re=mp.re(without_r0), without_r0_im=mp.im(without_r0),
                ratio=value, limit=limit,
                passed=bool(mp.isfinite(value) and value <= limit))


def write_csv(path, records):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]))
        writer.writeheader()
        for record in records:
            writer.writerow({k: mp.nstr(v, 18) if isinstance(v, mp.mpf) else v
                             for k, v in record.items()})


def upper_bound_tex(value):
    """Round the maximum upwards to two significant digits."""
    if value <= 0 or not mp.isfinite(value):
        raise ValueError('Expected a finite positive maximum')
    exponent = int(mp.floor(mp.log10(value)))
    mantissa = mp.ceil(value / mp.power(10, exponent - 1)) / 10
    if mantissa >= 10:
        mantissa /= 10
        exponent += 1
    return rf'{mp.nstr(mantissa, 2)}\times10^{{{exponent}}}'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path, help='directory containing helicities.csv')
    parser.add_argument('--digits', type=int, default=50)
    parser.add_argument('--limit', default='1e-7', help='numerical regression tolerance')
    parser.add_argument('--out', type=Path, help='output CSV (default: DIRECTORY/residual_checks.csv)')
    parser.add_argument('--tex', type=Path, help='output macro (default: DIRECTORY/residual_numbers.tex)')
    args = parser.parse_args()
    if args.digits < 30:
        parser.error('Use at least 30 working digits')
    mp.mp.dps = args.digits
    limit = mp.mpf(args.limit)
    if not mp.isfinite(limit) or limit <= 0:
        parser.error('Limit must be positive and finite')
    out = args.out or args.directory / 'residual_checks.csv'
    tex = args.tex or args.directory / 'residual_numbers.tex'
    groups = load_groups(args.directory / 'helicities.csv')
    records = [check_group(key, points, limit) for key, points in sorted(groups.items())]
    out.parent.mkdir(parents=True, exist_ok=True)
    write_csv(out, records)
    passed = sum(r['passed'] for r in records)
    for process in PROJECTIONS:
        subset = [r for r in records if r['process'] == process]
        worst = max(subset, key=lambda r: r['ratio'])
        print(f"{process.upper()}: {sum(r['passed'] for r in subset)}/{len(subset)} passed; "
              f"max ratio = {mp.nstr(worst['ratio'], 10)} "
              f"(beta={worst['beta']}, {worst['helicity']})")
    print(f'{passed}/{len(records)} amplitude checks passed; {out}')
    if passed != len(records):
        print('Regression failed; manuscript macro not written. Do not use any existing macro.')
        return 1
    maximum = max(r['ratio'] for r in records)
    tex.parent.mkdir(parents=True, exist_ok=True)
    tex.write_text('% Maximum residual ratio, rounded upwards.\n'
                   + rf'\newcommand{{\resRatioMax}}{{\ensuremath{{{upper_bound_tex(maximum)}}}}}'
                   + '\n')
    print(f'Maximum ratio = {mp.nstr(maximum, 12)}; {tex}')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
