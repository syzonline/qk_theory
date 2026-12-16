"""Aggregate all certified Q101 decisions. Verify binomial tails with integers.

From review/checks-indep: python -I q101_statistics.py > out/q101_statistics.txt
"""
import csv
from fractions import Fraction
from math import floor, fsum, log, prod, expm1, log1p
from pathlib import Path
from scipy.stats import beta

BASE = Path(__file__).resolve().parent / 'out'
SCALE = 10**6
TESTS = 2048


def count_tail(n, x, p):
    """SCALE**n times P(Bin(n,p/SCALE) <= x)."""
    if x < 0:
        return 0
    if x >= n or p == 0:
        return SCALE**n
    if p == SCALE:
        return 0
    if x > n // 2:
        return SCALE**n - count_tail(n, n - x - 1, SCALE - p)
    q = SCALE - p
    term = total = q**n
    for j in range(x):
        term = term * (n - j) * p // ((j + 1) * q)
        total += term
    return total


def interval(n, x, tail):
    """Outward-rounded two-sided Clopper-Pearson interval, exact check after rounding."""
    def upper(k):
        if k == n:
            return SCALE
        top = beta.isf(float(tail), k + 1, n - k)
        p = min(SCALE, 1 + floor(SCALE * top))
        assert count_tail(n, k, p) * tail.denominator <= SCALE**n * tail.numerator
        return p
    return SCALE - upper(n - x), upper(x)


def paired_lower(diffs):
    """One of 16 simultaneous bounds in the separate secondary analysis."""
    n = len(diffs)
    assert min(diffs) > -TESTS
    y = (fsum(log1p(d / TESTS) for d in diffs) - log(320)) / n
    p = floor(SCALE * expm1(y))
    assert 320 * ((SCALE + p) * TESTS)**n <= SCALE**n * prod(TESTS + d for d in diffs)
    return p


def display(a, b):
    return f'[{a / SCALE:.6f},{b / SCALE:.6f}]'


def read(name):
    with (BASE / f'q101_{name}.csv').open() as f:
        return list(csv.DictReader(f))


def summarize(rows, ks, start, n):
    assert [(int(r['seed']), int(r['k'])) for r in rows] == [
        (seed, k) for seed in range(start, start + n) for k in ks]
    print('k norm bad_draws errors rate_per_test ties_unique full_face rank7 CP_any_error')
    ci = {'F': {}, 'N': {}}
    for k in ks:
        group = [r for r in rows if int(r['k']) == k]
        assert all((r['F_status'] == 'identity') == (r['N_status'] == 'face') for r in group)
        for j in ('F', 'N'):
            errors = [int(r[j + '_errors']) for r in group]
            assert 0 <= min(errors) and max(errors) <= TESTS
            bad = sum(x > 0 for x in errors)
            s = [r[j + '_status'] for r in group]
            assert set(s) <= ({'unique', 'identity'} if j == 'F' else {'unique', 'face', 'rank7'})
            ties = sum(int(r[j + '_ties_max']) for r in group if r[j + '_status'] != 'face')
            full = s.count('face') + s.count('identity')
            remark = 'pilot'
            if n == 4096:
                ci[j][k] = interval(n, bad, Fraction(35, 32000))
                remark = display(*ci[j][k])
            print(k, j, bad, sum(errors), f'{sum(errors) / (TESTS * n):.9f}',
                  ties, full, s.count('rank7'), remark)
    return ci


def main():
    print('Pilot samples, original randomization at k=1,2,4,16')
    summarize(read('pilot'), [1, 2, 4, 16], 100, 32)
    print('\nNested samples, n=4096. Simultaneous CP coverage at least 96.5%')
    rows = read('trials')
    ci = summarize(rows, range(1, 9), 20000, 4096)
    rec = read('sampling')
    assert [int(r['seed']) for r in rec] == list(range(10000, 10512))
    print('\nPopulation recovery failure, n=512. Simultaneous CP coverage at least 99%')
    for k in (8, 9, 10):
        number = sum(int(r['k_recovery']) > k for r in rec)
        lo, hi = interval(512, number, Fraction(1, 45000))
        print(k, number, display(lo, hi))
        if k == 8:
            assert lo > SCALE // 20
        if k == 9:
            assert hi < SCALE // 20
    print('95% risk criteria. Joint coverage at least 95.5%')
    for j in ('F', 'N'):
        target = 1 + max(k for k, (lo, _) in ci[j].items() if lo > SCALE // 20)
        assert all(ci[j][k][1] <= SCALE // 20 for k in range(target, 9))
        print(j, 'any strict error threshold', target)
    print('population solution set threshold', 9)
    print('\nSecondary paired analysis, separate 95% coverage')
    print('k N_more same N_fewer mean_N_minus_F CI_mean_delta')
    for k in range(1, 9):
        d = [int(r['N_errors']) - int(r['F_errors']) for r in rows if int(r['k']) == k]
        lo, hi = paired_lower(d), -paired_lower([-x for x in d])
        print(k, sum(x > 0 for x in d), d.count(0), sum(x < 0 for x in d),
              f'{sum(d) / (len(d) * TESTS):.9f}', display(lo, hi))
    print('\nNonmonotone paths (one example per norm)')
    for j in ('F', 'N'):
        for start in range(0, len(rows), 8):
            batch = rows[start:start + 8]
            counts = [int(r[j + '_errors']) for r in batch]
            if any(x == 0 and y > 0 for x, y in zip(counts, counts[1:])):
                print(j, batch[0]['seed'], counts)
                break


if __name__ == '__main__':
    main()
