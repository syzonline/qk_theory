"""Q101, independent paired test at k=8. See ../q101/holdout.md.

From review/checks-indep:
    /usr/bin/python3 -IB q101_holdout.py certify > out/q101_holdout.csv
    /usr/bin/python3 -IB q101_holdout.py report > out/q101_holdout.txt
"""
import argparse
from collections import Counter
import csv
from fractions import Fraction
from functools import lru_cache
from math import comb
from multiprocessing import Pool
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import nested, solve, np, D
import q101_certify as cert
import q101_sampling as hull
import q101_statistics as stats

SEEDS = range(200000, 331072)
K = 8
HEADER = ('seed', 'N_status', 'N_errors', 'N_ties', 'F_status', 'F_errors', 'F_ties')
ALPHAS = (Fraction(1, 100), Fraction(1, 30000))
UNKNOWN = ('unknown', -1, -1)
FAILURES = (cert.Unresolved, ArithmeticError, AssertionError, np.linalg.LinAlgError, ValueError)


def segment(state):
    return (state, 0, 0, 'identity', 0, 0)


def check(X, C, nuclear, idx, candidate=None):
    """Search a subset, then verify every original constraint and every test."""
    for attempt in range(4):
        if attempt == 3:
            idx = np.arange(len(X))
        if candidate is None:
            candidate = solve(X[idx], nuclear)
        g, weights = candidate
        candidate = None
        violated = X @ g < 1 - 1e-8
        violated[idx] = False
        if violated.any() and attempt < 3:
            idx = np.r_[idx, np.flatnonzero(violated)]
            continue
        warm = np.r_[g, idx, weights]
        errors, ties, status = cert.check(C, warm, nuclear)
        if status in ('unique', 'rank7'):
            return (status, errors, ties), idx
        if len(idx) == len(X):
            break
        if attempt < 3:
            idx = np.arange(len(X))
    return UNKNOWN, idx


def trial(seed):
    X = nested(seed, K).reshape(-1, 64)
    C = np.int64(2 * X)
    hard = np.flatnonzero(X @ D == 1)
    candidate = None
    try:
        candidate = solve(X[hard], False, tol=1e-11)
        g, w = candidate
        if np.max(abs(g-D)) < 1e-3:
            if cert.common_face(C, np.r_[g, hard, w]):
                return (seed, *segment('full'))
            status = hull._certificate(hull.from_X(X), True)
            if status in ('projected', 'full'):
                return (seed, *segment(status))
    except FAILURES:
        candidate = None

    idx = hard
    try:
        f, idx = check(X, C, False, hard, candidate)
    except FAILURES:
        f = UNKNOWN
    try:
        n, _ = check(X, C, True, idx)
    except FAILURES:
        n = UNKNOWN
    return seed, *n, *f


def run():
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(HEADER)
    with Pool(3) as pool:
        for i, result in enumerate(pool.imap(trial, SEEDS, chunksize=16), 1):
            writer.writerow(result)
            if i % 1024 == 0:
                sys.stdout.flush()
                print('Processed', i, 'of', len(SEEDS), file=sys.stderr)


def flags(row, method):
    """Adversarial missed certificates. Normalized zero scores count only above."""
    state = row[method + '_status']
    neg, tie = int(row[method + '_errors']), int(row[method + '_ties'])
    if state == 'unknown':
        assert (neg, tie) == (-1, -1)
        return False, True
    assert state in ('unique', 'rank7', 'full', 'projected', 'identity')
    if state in ('full', 'projected', 'identity'):
        assert (neg, tie) == (0, 0)
    assert min(neg, tie) >= 0 and neg+tie <= 1792 and (neg | tie) % 2 == 0
    return neg > 0, neg + tie > 0


@lru_cache(None)
def interval(count, tail):
    return stats.interval(len(SEEDS), count, tail)


def display(lo, hi):
    return f'[{lo / stats.SCALE:.8f},{hi / stats.SCALE:.8f}]'


def summary():
    counts = {label: [0, 0] for label in ('joint', 'direct', 'joint-only', 'direct-only')}
    kinds = Counter()
    with (stats.BASE / 'q101_holdout.csv').open() as stream:
        records = csv.DictReader(stream)
        assert tuple(records.fieldnames) == HEADER
        for seed in SEEDS:
            r = next(records)
            assert int(r['seed']) == seed
            kinds[r['N_status'], r['F_status']] += 1
            n, np_ = flags(r, 'N')
            f, fp = flags(r, 'F')
            indicators = ((n, np_), (f, fp), (n and not fp, np_ and not f),
                          (f and not np_, fp and not n))
            for values, (low, high) in zip(counts.values(), indicators):
                assert low <= high
                values[0] += low
                values[1] += high
        assert next(records, None) is None
    print('Independent k=8 paired holdout, seeds 200000..331071, n =', len(SEEDS))
    for (n, f), cnt in sorted(kinds.items()):
        print('Joint', n, 'direct', f, cnt)
    for name, pair in counts.items():
        print(name, 'lower and upper counts', *pair)
    x, y = counts['joint-only'][0], counts['direct-only'][1]
    assert x-y == counts['joint'][0] - counts['direct'][1]
    mc = Fraction(sum(comb(x+y, j) for j in range(y+1)), 2**(x+y))
    print('Favorable / unfavorable discordances', x, y)
    print('Conservative one-sided McNemar p', mc, f'{float(mc):.12g}')
    S = stats.SCALE
    for alpha in ALPHAS:
        print('Family alpha', alpha, 'CP tails', alpha/16, 'ratio lower tail', alpha/2)
        limits = {}
        for name, (a, b) in counts.items():
            limits[name] = interval(a, alpha/16)[0], interval(b, alpha/16)[1]
            print(name, display(*limits[name]))
        r = stats.interval(x+y, x, alpha/2)[0] if x else 0
        print('Conditional share lower', f'{r/S:.8f}')
        direct, joint = limits['direct'], limits['joint']
        a, b = limits['joint-only'], limits['direct-only']
        lo = max(joint[0]-direct[1], a[0]-b[1])
        if r > S//2:
            assert mc < alpha/2
            lo = max(lo, a[0]*(2*r-S)//r)
        hi = min(joint[1]-direct[0], a[1]-b[0])
        print('Joint minus direct', display(lo, hi))
    for name, budget in [('A', Fraction(974287, 19500000)), ('B', Fraction(319129, 6500000))]:
        total = budget + ALPHAS[1]
        assert total < Fraction(1, 20)
        print(name, 'plus stronger holdout, failure bound', total,
              'coverage >=', float(1-total))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Certificate assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=('certify', 'report'))
    args = parser.parse_args()
    if args.command == 'certify':
        run()
    else:
        # The event probabilities are small at k=8. Retain eight decimal places
        # in this standalone integer-tail calculation.
        stats.SCALE = 10**8
        summary()
