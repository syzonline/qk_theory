"""Joint and direct late-time error bounds from two existing fixed-size panels.

Run from review/checks-indep:
  python -IB q101_paired.py certify --jobs 2 > out/q101_paired.csv
  python -IB q101_paired.py report > out/q101_paired.txt
"""
import argparse
import csv
from fractions import Fraction
from functools import lru_cache
from math import comb, expm1, floor, fsum, log, log1p, prod
from multiprocessing import Pool
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_certify as cert
import q101_sampling as hull
from q101_limits import nested, solve, np
import q101_statistics as stats


FIRST = range(20000, 24096)
SECOND = range(30000, 34096)
SEEDS = (*FIRST, *SECOND)
KS = range(1, 9)
HEADER = 'seed,k,F_errors,F_ties,N_errors,N_ties,N_status'
TAIL = Fraction(1, 320000)
RATIO_TAIL = Fraction(1, 500000)
FOUR_TAIL = Fraction(1, 10000)
FIVE_TAIL = Fraction(44, 1000)
CAP = 7 * 256
GRID = (1, 8, 64, 512, 4096)


def jobs():
    trials = stats.read('trials')
    saved = {int(r['seed']): r for r in stats.read('unperturbed')}
    for i, seed in enumerate(FIRST):
        old = trials[8*i:8*i+8]
        assert [(int(r['seed']), int(r['k'])) for r in old] == [(seed, k) for k in KS]
        yield seed, old, saved[seed]
    second = stats.read('nearby')
    assert [int(r['seed']) for r in second] == list(SECOND)
    for seed, row in zip(SECOND, second):
        yield seed, row, saved[seed]


def signs(X, C, status, nuclear):
    if status == 'positive':
        return 0, 0
    g, w = solve(X, nuclear)
    active = np.flatnonzero((X @ g < 1 + 1e-5) | (w > 1e-7))
    warm = np.r_[g, active, w[active]]
    e, t, outcome = cert.check(C, warm, nuclear)
    if outcome not in ('unique', 'rank7'):
        return -1, -1
    if status == 'negative':
        assert e > 0
    if status == 'tie':
        assert e == 0 and t > 0
    return e, t


def trial(job):
    seed, r, saved = job
    Xs = None
    output = []
    for k in KS:
        if seed in FIRST:
            row = r[k-1]
            face = row['N_status'] == 'face'
            f, ft, n, nt = [int(row[c]) for c in ('F_errors', 'F_ties_max', 'N_errors', 'N_ties_max')]
            assert face == (row['F_status'] == 'identity')
            assert not face or (f, ft, n, nt) == (0, 0, 0, 1024)
        else:
            fc, nc = r.get(f'F{k}'), r.get(f'N{k}')
            face = fc == 'hull' or nc == 'hull'
        if face and k >= 6:
            state = saved[f'N{k}']
            assert state in ('full', 'weak')
        elif face:
            if Xs is None:
                Xs = nested(seed, 8)
            A = hull.from_X(Xs[:, :k])
            state = 'full' if hull._certificate(A, True) == 'full' else 'weak'
        else:
            state = 'unique'
            if seed in SECOND:
                if Xs is None:
                    Xs = nested(seed, 8)
                X = Xs[:, :k].reshape(-1, 64)
                C = np.int64(2*X)
                f, ft = signs(X, C, fc, False)
                n, nt = signs(X, C, nc, True)
                if min(f, n) < 0:
                    state = 'unresolved'
        if face:
            f, ft, n, nt = 0, 0, 0, 1024
        output.append((seed, k, f, ft, n, nt, state))
    return output


def run(workers):
    print(HEADER, flush=True)
    writer = csv.writer(sys.stdout, lineterminator='\n')
    with Pool(workers) as pool:
        for data in pool.imap(trial, jobs(), chunksize=8):
            writer.writerows(data)
            sys.stdout.flush()


@lru_cache(None)
def bounds(count):
    return stats.interval(len(SEEDS), count, TAIL)


def lower(x, t=1, tail=TAIL, cap=CAP):
    """Bound E[x/2048] using the product of (CAP + t*x), rounded out."""
    n = len(x)
    D, T, S = cap, stats.TESTS, stats.SCALE
    if D + t * min(x) == 0:
        return (-S * D) // (t * T)
    v = (fsum(log1p(t * z / D) for z in x) + log(float(tail))) / n
    p = floor(S * D * expm1(v) / (t * T))
    assert 0 <= D * S + t * T * p
    assert tail.denominator * (D*S + t*T*p)**n <= (
        tail.numerator * S**n * prod(D + t*z for z in x))
    return p


def mean_interval(lo, hi, signed=False):
    if signed:
        bottom = lower(lo)
    else:
        bottom = max(0, *(lower(lo, t, TAIL / len(GRID)) for t in GRID))
    top = -lower([-x for x in hi])
    assert bottom <= top
    return bottom, top


def capped_bound(k, x):
    """Deleting masks containing a fixed bit bounds the cost of a zero column."""
    tail, cost = {4: (FOUR_TAIL, 11), 5: (FIVE_TAIL, 1)}[k]
    z = Fraction(7*k, 9*120)
    exp_upper = 1 + z + z*z / (2*(1-z))
    avg = 0
    for h in range(k+1):
        t = Fraction(h, 30)
        weight = Fraction(comb(120, h) * comb(105, k-h), comb(225, k))
        avg += weight * (1 - t + t*t/2 - t**3/6 + t**4/24)
    assert (avg * exp_upper)**256 < Fraction(cost, stats.SCALE)
    cap = stats.TESTS // 2
    p = lower([max(-cap, d) for d in x], tail=tail, cap=cap)
    assert 2*p > cost
    print(f'k={k} zero-column probability < {cost} ppm, clipped mean lower', p,
          'ppm, joint-direct mean lower', p - cost/2, 'ppm')


def check_eight(seed, f, n):
    """Check ranks on every k=8 sample allowing an error."""
    X = nested(seed, 8).reshape(-1, 64)
    C = np.int64(2*X)
    g, w = solve(X, True)
    idx = np.flatnonzero((X @ g < 1 + 1e-5) | (w > 1e-7))
    # At k=8 this status requires a positive definite nuclear polar factor.
    assert cert.check(C, np.r_[g, idx, w[idx]], True) == (n, 0, 'unique')
    g, w = solve(X, False)
    active = C @ g - 2 < 1e-7
    rows, idx = np.unique(C[active], axis=0, return_inverse=True)
    pivots = cert.basis(rows)
    W = rows[pivots]
    mass = np.bincount(idx.ravel(), w[active] / 2)
    mass[pivots] = 0
    q = cert.quantize(mass, 8)
    assert q.min() >= 0
    base = rows.T @ q.astype(object)
    v, d = cert.integer_solve(W @ W.T, 2*cert.D - W @ base)
    R = W.T @ v + d*base
    assert min(v) >= 0 and (C @ R >= 2*d*cert.D).all() and (rows @ R == 2*d*cert.D).all()
    G = R.reshape(8, 8)
    margins = cert.S * (cert.S @ G)
    assert not (margins == 0).any() and (margins < 0).sum() == f
    assert cert.positive_definite(G.T @ G)
    print('k=8 seed', seed, 'both rank 8, no ties, direct/joint errors', f, n)


def report():
    rows = stats.read('paired')
    assert [(int(r['seed']), int(r['k'])) for r in rows] == [
        (seed, k) for seed in SEEDS for k in KS]
    # The recovery intervals for k=223..225 cover with certainty.
    common = (Fraction(11, 2600) + Fraction(4, 10000)
              + len(KS) * (14 * TAIL + RATIO_TAIL) + FOUR_TAIL)
    wide = common + Fraction(45, 1000) - Fraction(6, 45000)
    focused = common + FIVE_TAIL
    assert max(wide, focused) < Fraction(1, 20)
    print('Same independent datasets for both flows, nested k, n =', len(SEEDS))
    print('Post hoc fixed family, 112 one-sided tails of', TAIL, 'plus 8 ratio tails of', RATIO_TAIL)
    print('Both families include nearby and unperturbed, plus one k=4 mean tail of', FOUR_TAIL)
    print('A includes primary and excludes six deterministic tails:', wide, 'coverage >=', float(1-wide))
    print('B excludes primary and adds one k=5 mean tail of', FIVE_TAIL,
          ':', focused, 'coverage >=', float(1-focused))
    print('Two counts per event: strict lower, nonpositive upper.')
    print('Means per 1,000,000 tests, total counts per 8192 * 2048 tests.')
    print('The 62d hull and weaker recovered segments have zero errors and ties in the flow limit.')
    for k in KS:
        group = rows[k-1::8]
        totals = {'full': 0, 'weak': 0}
        f, n, fp, np_ = [], [], [], []
        for row in group:
            a, b, c, d = (int(row[j]) for j in ('F_errors', 'F_ties', 'N_errors', 'N_ties'))
            state = row['N_status']
            if state in totals:
                assert (a, b, c, d) == (0, 0, 0, 1024)
                totals[state] += 1
                d = 0
            else:
                assert state == 'unique'
            assert min(a, b, c, d) >= 0 and max(a+b, c+d) <= CAP
            assert (a | b | c | d) % 2 == 0
            f.append(a)
            fp.append(a+b)
            n.append(c)
            np_.append(c+d)
        print(f'\nk={k} full={totals["full"]} weak={totals["weak"]}')
        events = {}
        for key, low, high in [('direct', f, fp), ('joint', n, np_)]:
            events[key] = sum(x > 0 for x in low), sum(x > 0 for x in high)
        events['joint-only'] = (sum(x > 0 and y == 0 for x, y in zip(n, fp)),
                                sum(x > 0 and y == 0 for x, y in zip(np_, f)))
        events['direct-only'] = (sum(x > 0 and y == 0 for x, y in zip(f, np_)),
                                 sum(x > 0 and y == 0 for x, y in zip(fp, n)))
        for key, (x, y) in events.items():
            assert x <= y
            print(key, x, y, stats.display(bounds(x)[0], bounds(y)[1]))
        yes, no = events['joint-only'][0], events['direct-only'][1]
        assert yes - no == events['joint'][0] - events['direct'][1]
        r = stats.interval(yes + no, yes, RATIO_TAIL)[0] if yes else 0
        print('conditional joint share lower', f'{r / stats.SCALE:.6f}')
        if r > stats.SCALE // 2:
            ordinary = max(bounds(yes)[0]-bounds(no)[1],
                           bounds(events['joint'][0])[0]-bounds(events['direct'][1])[1])
            weighted = bounds(yes)[0] * (2*r - stats.SCALE) // r
            print('joint minus direct any-error lower', f'{max(ordinary, weighted) / stats.SCALE:.6f}')
        for key, low, high in [('direct', f, fp), ('joint', n, np_),
                               ('joint-direct', [x-y for x,y in zip(n, fp)],
                                [x-y for x,y in zip(np_, f)])]:
            endpoint = mean_interval(low, high, key == 'joint-direct')
            print(key, 'totals', sum(low), sum(high), 'ppm_bounds', *endpoint)
            if k in (4, 5) and key == 'joint-direct':
                capped_bound(k, low)
        if k == 8:
            for row, a, b, c, d in zip(group, f, fp, n, np_):
                if b or d:
                    assert a == b and c == d
                    check_eight(int(row['seed']), a, c)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['certify', 'report'])
    parser.add_argument('--jobs', type=int, default=2)
    args = parser.parse_args()
    if args.command == 'certify':
        run(args.jobs)
    else:
        report()
