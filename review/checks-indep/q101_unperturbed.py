"""Finite-sample bounds for the unperturbed direct and joint flows.

Run from review/checks-indep:
    /usr/bin/python3 -IB q101_unperturbed.py --jobs 2 > out/q101_unperturbed.txt
    /usr/bin/python3 -IB q101_unperturbed.py --summary-only
"""

import argparse
import csv
from collections import Counter
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_sampling as hull
import q101_nearby_stats as nearby
from q101_limits import nested
from q101_statistics import BASE, SCALE, count_tail, interval, read

KS = (6, 7, 8)
NAMES = [f'N{k}' for k in KS]
REUSED = ('F3', 'F4', 'F5', 'F6', 'F7', 'F8', 'N5')
TAIL = Fraction(1, 10000)
SLACK = Fraction(1, 10**16)
FIELDS = ['seed', *NAMES, 'N9', 'first_full', 'A1_B2plus', 'B1_A2plus']


def inputs():
    old = {}
    for r in read('trials'):
        k = int(r['k'])
        if k not in KS:
            continue
        assert r['N_status'] in ('unique', 'rank7', 'face')
        if r['N_status'] == 'face':
            status = 'hull'
        elif int(r['N_errors']):
            status = 'negative'
        elif int(r['N_ties_max']):
            status = 'tie'
        else:
            status = 'positive'
        old.setdefault(int(r['seed']), []).append((k, status))
    assert list(old) == list(range(20000, 24096))
    assert all(tuple(k for k, _ in v) == KS for v in old.values())
    extra = nearby.load(30000, 'q101_nearby.csv')
    pairs = []
    for (seed, v), row in zip(old.items(), extra):
        pairs.append((seed, [s for _, s in v]))
        pairs.append((int(row['seed']), [row[name] for name in NAMES]))
    return pairs, extra


def trial(job):
    seed, states = job
    done = False
    result = [seed]
    if 'hull' in states:
        pos, hard = hull.hard_rows(seed)
    for k, s in zip(KS, states):
        if s == 'hull':
            try:
                if not done:
                    A = hard[:, pos <= k]
                    r = hull.propose(A)
                    if r.success and r.fun < -1e-11:
                        hull.interior_witness(A, r.x[:-1] + r.x[-1])
                        done = True
                s = 'full' if done else 'weak'
            except (ArithmeticError, AssertionError, hull.np.linalg.LinAlgError):
                s = 'unknown'
        result.append(s)
    return result


def with_extra(row):
    """Count both extra mask types at the first certified full prefix."""
    if 'full' not in row:
        return [*row, '', '', '']
    k = 5 + row.index('full')
    X = nested(int(row[0]), k).reshape(-1, 8, 8)
    diag = hull.np.diagonal(X, axis1=1, axis2=2) * 2
    a = diag[:, :4].sum(axis=1)
    b = diag[:, 4:].sum(axis=1)
    return [*row, k, ((a == 1) & (b >= 2)).sum(), ((b == 1) & (a >= 2)).sum()]


def holdout():
    full = read('full')
    assert [int(r['seed']) for r in full] == list(range(40000, 48192))
    return [[r['seed'], '', '', '', r['status']] for r in full]


def bound(name, n, count, tail, upper):
    x = interval(n, count, tail)[int(upper)]
    assert (x <= SCALE // 20) == upper
    if upper and name in [*NAMES, 'H9+']:
        # Decreasing p by SLACK raises the binomial CDF by at most n * SLACK.
        assert Fraction(count_tail(n, count, x), SCALE**n) + n * SLACK <= tail
    print(name, 'hi' if upper else 'lo', n, count, tail, f'{x/SCALE:.6f}')


def summary(jobs, extra):
    data = read('unperturbed')
    rows, full = data[:len(jobs)], data[len(jobs):]
    assert [[r[c] for c in FIELDS[:5]] for r in full] == holdout()
    assert [int(r['seed']) for r in rows] == [s for s, _ in jobs]
    for r, (_, before) in zip(rows, jobs):
        assert not r['N9']
        for state, name in zip(before, NAMES):
            if state == 'hull':
                assert r[name] in ('full', 'weak', 'unknown')
            else:
                assert r[name] == state
    print('Pooled 20000..24095 and 30000..34095')
    print('arm positive full negative tie weak unknown')
    for name in NAMES:
        c = Counter(r[name] for r in rows)
        print(name, *(c[k] for k in ('positive', 'full', 'negative', 'tie', 'weak', 'unknown')))
    print('First certified full prefix: k seeds min_A1_B2plus min_B1_A2plus')
    for r in data:
        first = next((str(k) for k in (*KS, 9) if r[f'N{k}'] == 'full'), '')
        assert first == r['first_full']
    for k in (*KS, 9):
        group = [r for r in data if r['first_full'] == str(k)]
        counts = [min(int(r[c]) for r in group) for c in FIELDS[-2:]]
        assert min(counts) >= 1
        print(k, len(group), *counts)
    print('arm side n count alpha outward_bound')
    for name in REUSED:
        count = sum(nearby.count(r, name) for r in extra)
        bound(name, len(extra), count, nearby.TAIL, nearby.SIDE[name] == 'hi')
    for name in NAMES:
        count = sum(r[name] not in ('positive', 'full') for r in rows)
        bound(name, len(rows), count, TAIL, True)
    bound('H9+', len(full), sum(r['N9'] != 'full' for r in full), TAIL, True)
    assert 2 * Fraction(181, 225)**(256 * min(KS)) < SLACK
    print('Missing either extra mask type for k>=6 costs < 1e-16, within the four upper bounds.')
    own = len(REUSED)*nearby.TAIL + 4*TAIL
    combined = Fraction(45, 1000) + len(nearby.SIDE)*nearby.TAIL + 4*TAIL
    assert own <= Fraction(31, 10000) and combined <= Fraction(497, 10000)
    print('Union budgets:', own, '(listed bounds),', combined, '(with fixed primary and nearby)')
    print('Unperturbed-flow thresholds: direct 4, joint 6.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--summary-only', action='store_true')
    args = p.parse_args()
    jobs, extra = inputs()
    if not args.summary_only:
        with (BASE/'q101_unperturbed.csv').open('w', newline='') as f, Pool(args.jobs) as pool:
            writer = csv.writer(f, lineterminator='\n')
            writer.writerow(FIELDS)
            writer.writerows(with_extra([*row, '']) for row in pool.imap(trial, jobs, chunksize=8))
            writer.writerows(pool.imap(with_extra, holdout(), chunksize=8))
    summary(jobs, extra)
