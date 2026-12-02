#!/usr/bin/env python3
"""DPS approximation of finite virtual interferences in stored amplitude scans."""

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

import mpmath as mp


def number(value):
    if isinstance(value, str) and '/' in value:
        a, b = value.split('/')
        return mp.mpf(a) / mp.mpf(b)
    return mp.mpf(value)


def complex_pair(pair):
    z = mp.mpc(number(pair[0]), number(pair[1]))
    if not mp.isfinite(z):
        raise ValueError('Non-finite amplitude or logarithm')
    return z


def norm2(amplitudes):
    return sum(abs(a)**2 for a in amplitudes.values())


def interference(reference, amplitude):
    if reference.keys() != amplitude.keys():
        raise ValueError('Inconsistent helicity/component sets')
    return 2 * mp.re(sum(mp.conj(a) * amplitude[k] for k, a in reference.items()))


def ratio(a, b):
    return a / b if b != 0 else None


def amplitude_error(exact, approximate):
    return ratio(mp.sqrt(sum(abs(exact[k] - approximate[k])**2 for k in exact)),
                 mp.sqrt(norm2(exact)))


def compare(reference, exact, approximations, coupling, one_loop=None):
    """Compare amplitudes in a common normalization and subtraction scheme.

    reference is M^(0) for a tree-induced sector or M^(1) for a loop-induced
    sector. coupling is the corresponding squared-amplitude expansion factor
    (a_s^2 or alpha_s/(2*pi), respectively). one_loop, if supplied, is the exact
    M^(1) of a tree-induced sector, not the reference of a loop-induced sector.
    All dictionaries must use the same helicity labels or orthonormal components.
    """
    born = norm2(reference)
    full = interference(reference, exact)
    if one_loop is not None and reference.keys() != one_loop.keys():
        raise ValueError('Inconsistent one-loop component set')
    sq1 = norm2(one_loop) if one_loop is not None else None
    combined = full + sq1 if sq1 is not None else None
    row = {'born_norm': born, 'V_full': full, 'one_loop_squared': sq1,
           'NNLO_virtual_full': combined,
           'V_full_over_Born': ratio(full, born),
           'scaled_V_full_over_Born': ratio(coupling * full, born),
           'scaled_NNLO_virtual_full_over_Born':
               ratio(coupling * combined, born) if combined is not None else None}
    for name, amp in approximations.items():
        v = interference(reference, amp)
        row.update({f'V_{name}': v, f'ratio_{name}': ratio(v, full),
                    f'rel_error_{name}': ratio(abs(v-full), abs(full)),
                    f'amp_rel_error_{name}': amplitude_error(exact, amp),
                    f'scaled_V_{name}_over_Born': ratio(coupling*v, born),
                    f'scaled_delta_{name}_over_Born': ratio(coupling*(v-full), born)})
        if sq1 is not None:
            value = v + sq1
            row.update({f'NNLO_virtual_{name}': value,
                        f'NNLO_virtual_ratio_{name}': ratio(value, combined),
                        f'NNLO_virtual_rel_error_{name}':
                            ratio(abs(value-combined), abs(combined)),
                        f'scaled_NNLO_virtual_{name}_over_Born':
                            ratio(coupling*value, born)})
    return row


def kinematics(record):
    beta = number(record['beta'])
    if not 0 < beta < 1:
        raise ValueError('Require 0 < beta < 1')
    x = (1+beta)/2
    s = 1/(x*(1-x))
    pt2 = number(record['pT2'])
    G = complex_pair(record['G'])
    expected = (mp.log(s*pt2) + mp.j*mp.pi)/2
    if not mp.isfinite(pt2) or pt2 <= 0 or abs(G-expected) > mp.mpf('1e-18'):
        raise ValueError('Unexpected equal-mass kinematics or logarithm convention')
    return x, s, pt2, G


def gluon_dps(process, x, G, nc, nf):
    """HH/AA, Catani finite remainder at mu_R=m; a_s=alpha_s/(4*pi)."""
    aa = process == 'aa'
    y = 1-x
    v = x*y
    z2 = mp.zeta(2)
    beta0 = (11*nc-2*nf)/mp.mpf(3)
    B = 2*beta0
    L = -mp.log(v)
    Lstar = L + mp.j*mp.pi
    Lsub = -L + mp.j*mp.pi
    h = nc*(mp.pi**2+z2+(4 if aa else 0))
    delta0 = -nc*Lsub**2+nc*z2-beta0*Lsub
    known = 2*h+nc*Lstar**2+B*Lstar-delta0
    F = 1/v + (-2 if aa else 2)*v
    W = (x**4+y**4)/v
    c1 = (-1 if not aa else 1)*2*mp.pi*nc*F
    K = mp.pi*nc*W
    common = nc*(mp.mpf(134)/9-5*z2-4*mp.log(x)*mp.log(y))-mp.mpf(20)*nf/9
    r0 = common+2*(nc-nf)/(3*F)
    r2 = common+(-1 if aa else 1)*2*(nc-nf)/(3*W)
    logs = {'1': c1*(-4*nc*G**3/3-B*G**2),
            '2': K*(-4*nc*G**2+(4*nc-2*B)*G)}
    no_r0 = {'1': logs['1']+c1*known*G,
             '2': logs['2']+K*(known+B-2*nc)}
    dps = {'1': no_r0['1']+c1*r0*G, '2': no_r0['2']+K*r2}
    return {'logs': logs, 'no_r0': no_r0, 'dps': dps}


def quark_dps(x, G, nc, helicities):
    """ZZ, qT finite remainder at mu^2=s; alpha_s/(2*pi) per loop."""
    cf = mp.mpf(nc**2-1)/(2*nc)
    y = 1-x
    L = mp.log(x*y)
    z2 = mp.zeta(2)
    dc = 2*cf-nc
    B = 6*cf
    dk = 2*(nc-cf)*L
    ell = -2*L+mp.j*mp.pi
    lm = L-mp.j*mp.pi
    h = cf*(-lm**2+3*lm-8+z2)
    known = 2*h+dc*ell**2+(B-2*dk)*ell-nc*z2
    r0 = cf*(12-6*z2+2*mp.log(x/y)**2)+nc*(2+z2-2*(mp.log(x)**2+mp.log(y)**2))
    # G uses Q_g^2=m^4/s, rather than the quark-channel Q_*^2.
    p0 = -4*dc*G**3/3+(-B+2*dk)*G**2
    p2 = -4*dc*G**2+(4*dc-2*B+4*dk)*G
    out = {name: {} for name in ('logs', 'no_r0', 'dps')}
    for hel in helicities:
        if hel in ('++++', '----', '++--', '--++'):
            c1 = -8*mp.pi*mp.j*(x*x if hel in ('++++', '----') else y*y)
            a, b, c = c1*p0/2, c1*known*G/2, c1*r0*G/2
        elif hel in ('+-++', '+---', '-+++', '-+--'):
            K = -4*mp.pi*mp.j*x*y
            a, b, c = K*p2/2, K*(known+B-2*dc-2*dk)/2, K*r0/2
        else:
            a = b = c = mp.mpc(0)
        out['logs'][hel] = a
        out['no_r0'][hel] = a+b
        out['dps'][hel] = a+b+c
    return out


def gluon_point(process, records, nc, nf):
    x, s, pt2, G = kinematics(records[0])
    if kinematics(records[1]) != (x, s, pt2, G):
        # The two records may be rounded to different working precisions.
        if any(abs(a-b) > mp.mpf('1e-18') for a, b in
               zip(kinematics(records[1]), (x, s, pt2, G))):
            raise ValueError('Mismatched spin-0 and spin-2 kinematics')
    weights = {'N2': nc**2, 'N_Nf': nc*nf,
               'Nf_over_N': mp.mpf(nf)/nc, 'Nf2': nf**2}
    exact = {}
    one = {} if process == 'aa' else None
    tree = {'1': (1 if process == 'aa' else -1)*mp.j*s/2,
            '2': mp.j*pt2*s*(s-2)/(4*(1+s*pt2))}
    for d in records:
        key = str(d['gauge'])
        if process == 'hh':
            exact[key] = sum(w*complex_pair(d['A'][c]['0']) for c, w in weights.items())
            # L^2 coefficient = 3 beta0^2 M^(0); the N^2 part is 121/3 M^(0).
            a = d['A']['N2']
            tree_check = (complex_pair(a['1'])+complex_pair(a['-1'])-2*complex_pair(a['0']))*3/242
            if abs(tree_check-tree[key]) > mp.mpf('1e-15')*max(1, abs(tree[key])):
                raise ValueError('HH tree normalization check failed')
        else:
            if d.get('process') != 'aa' or 'file/64' not in d.get('normalisation', ''):
                raise ValueError('Unexpected AA normalization')
            exact[key] = sum(w*complex_pair(d['A'][c]) for c, w in weights.items())
            one[key] = nc*complex_pair(d['A1']['N'])+nf*complex_pair(d['A1']['Nf'])
    return tree, exact, gluon_dps(process, x, G, nc, nf), one


def zz_point(d, nc):
    x, _, _, G = kinematics(d)
    cf = mp.mpf(nc**2-1)/(2*nc)
    expected = {a+b+c+e for a in '+-' for b in '+-' for c in '+0-' for e in '+0-'}
    if set(d['M']) != expected:
        raise ValueError('ZZ input must contain all 36 helicities')
    one = {k: complex_pair(v['1l']) for k, v in d['M'].items()}
    exact = {k: cf*complex_pair(v['2l_CF'])+nc*complex_pair(v['2l_CA']) for k, v in d['M'].items()}
    return one, exact, quark_dps(x, G, nc, exact), None


def load_points(directory, pattern, scan, paired):
    """Use the highest-precision stored record at each kinematic point."""
    points = {}
    for path in sorted(directory.glob(pattern)):
        d = json.loads(path.read_text())
        index = d['j'] if scan == 'wide' else d['delta_exp']
        key = (d['beta'], index, d['gauge'] if paired else 0)
        if key not in points or d['dps'] > points[key][0]['dps']:
            points[key] = (d, path)
    if not points:
        raise ValueError(f'No amplitude records in {directory}')
    for beta, index in sorted({k[:2] for k in points}, key=lambda k: (number(k[0]), k[1])):
        keys = [(beta, index, g) for g in ((1, 2) if paired else (0,))]
        if any(k not in points for k in keys):
            raise ValueError(f'Incomplete point: {directory}, beta={beta}, index={index}')
        yield index, [points[k] for k in keys]


def write_csv(path, rows):
    fields = list(dict.fromkeys(k for row in rows for k in row))
    with path.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: mp.nstr(v, 18) if isinstance(v, mp.mpf) else v
                             for k, v in row.items()})


def run(repo, out, processes, masses, nc, nf, alpha_s, extra=False):
    sources = {'hh': [('calculations/hh/hh_two_loop/points', 'g[12]_*.json', 'forward')],
               'aa': [('common/dps/points_aa', 'aa_g[12]_*.json', 'forward')],
               'zz': [('calculations/zz/points', 'zz_b*.json', 'forward'),
                      ('calculations/zz/points_wide', 'zzw_b*.json', 'wide')]}
    if extra:
        sources['hh'].append(('calculations/r0/data/points_hh', 'g[12]_*.json', 'blind'))
        sources['zz'].append(('calculations/r0/data/points_zz', 'zz_b*.json', 'blind'))
    rows, components, hashes = [], [], {}
    for process in processes:
        zz = process == 'zz'
        coupling = alpha_s/(2*mp.pi) if zz else (alpha_s/(4*mp.pi))**2
        for folder, pattern, scan in sources[process]:
            for index, pairs in load_points(repo/folder, pattern, scan, not zz):
                records, paths = zip(*pairs)
                d = records[0]
                x, s, pt2, G = kinematics(d)
                reference, exact, approx, one = (zz_point(d, nc) if zz else
                                                  gluon_point(process, records, nc, nf))
                # Both scalar components represent two helicities, up to a common
                # helicity phase; retain their multiplicities in the sum.
                if not zz:
                    def duplicate(a):
                        return {h: a[k] for h, k in [('++','1'), ('--','1'), ('+-','2'), ('-+','2')]}
                    reference, exact = duplicate(reference), duplicate(exact)
                    approx = {k: duplicate(v) for k, v in approx.items()}
                    one = duplicate(one) if one is not None else None
                relpaths = [str(p.relative_to(repo)) for p in paths]
                for p, rel in zip(paths, relpaths):
                    hashes[rel] = hashlib.sha256(p.read_bytes()).hexdigest()
                base = {'process': process, 'scan': scan, 'beta': d['beta'], 'index': index,
                        'index_kind': 'j' if scan == 'wide' else 'delta_exp',
                        'sqrt_s_over_m': mp.sqrt(s), 'pt_over_m': mp.sqrt(pt2),
                        'sqrt_s_GeV': masses[process]*mp.sqrt(s), 'pt_GeV': masses[process]*mp.sqrt(pt2),
                        'scheme': 'qT; mu^2=s' if zz else 'Catani; mu=m',
                        'interference': '1L-2L' if zz else 'tree-2L',
                        'alpha_s': alpha_s, 'expansion_factor': coupling,
                        'inputs': ';'.join(relpaths)}
                rows.append({**base, **compare(reference, exact, approx, coupling, one)})
                for h, a in exact.items():
                    rec = {**base, 'helicity': h}
                    values = {'reference': reference[h], 'exact': a,
                              **{k: v[h] for k, v in approx.items()}}
                    if one is not None:
                        values['one_loop'] = one[h]
                    for k, v in values.items():
                        rec[f'{k}_re'], rec[f'{k}_im'] = mp.re(v), mp.im(v)
                    for k, v in approx.items():
                        rec[f'amp_rel_error_{k}'] = ratio(abs(v[h]-a), abs(a))
                        rec[f'V_{k}'] = 2*mp.re(mp.conj(reference[h])*v[h])
                    rec['V_full'] = 2*mp.re(mp.conj(reference[h])*a)
                    components.append(rec)
    out.mkdir(parents=True, exist_ok=True)
    write_csv(out/'virtual_interference.csv', rows)
    write_csv(out/'helicities.csv', components)
    try:
        commit = subprocess.check_output(['git', '-C', str(repo), 'rev-parse', 'HEAD'],
                                         text=True, stderr=subprocess.DEVNULL).strip()
    except (OSError, subprocess.CalledProcessError):
        commit = None
    metadata = {'commit': commit, 'nc': nc, 'nf': nf, 'alpha_s': str(alpha_s),
                'masses_GeV': {k: str(v) for k, v in masses.items()}, 'digits': mp.mp.dps,
                'extra': extra, 'processes': processes, 'points': len(rows),
                'input_sha256': hashes}
    (out/'metadata.json').write_text(json.dumps(metadata, indent=2)+'\n')
    print(f'{len(rows)} points; {len(components)} helicities; {out}')
    for row in rows:
        print(f"{row['process']:2s}  beta={row['beta']:5s}  {row['scan']:7s} "
              f"{row['index']:2d}  pT={float(row['pt_GeV']):10.5g} GeV  "
              f"V_DPS/V_full={mp.nstr(row['ratio_dps'], 8)}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', type=Path, default=Path('.'))
    parser.add_argument('--out', type=Path, default=Path('checks/virtual_interference/data'))
    parser.add_argument('--process', choices=('all', 'hh', 'aa', 'zz'), default='all')
    parser.add_argument('--nc', type=int, default=3)
    parser.add_argument('--nf', type=int, default=5)
    parser.add_argument('--alpha-s', default='0.10')
    parser.add_argument('--mh', default='125')
    parser.add_argument('--ma', default='125')
    parser.add_argument('--mz', default='91.1876')
    parser.add_argument('--extra', action='store_true', help='include HH and ZZ blind-test scans')
    args = parser.parse_args()
    mp.mp.dps = 50
    masses = {k: number(v) for k, v in [('hh', args.mh), ('aa', args.ma), ('zz', args.mz)]}
    alpha_s = number(args.alpha_s)
    if (args.nc < 2 or args.nf < 0 or not mp.isfinite(alpha_s) or alpha_s <= 0
            or any(not mp.isfinite(v) or v <= 0 for v in masses.values())):
        parser.error('Require Nc >= 2, nf >= 0, alpha_s > 0 and positive masses')
    processes = ['hh', 'aa', 'zz'] if args.process == 'all' else [args.process]
    run(args.repo.resolve(), args.out.resolve(), processes, masses, args.nc, args.nf,
        alpha_s, args.extra)


if __name__ == '__main__':
    main()
