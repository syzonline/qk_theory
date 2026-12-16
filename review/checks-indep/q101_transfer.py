"""Enclose both visible 1/alpha coefficients for all k=16 flows. No external dependencies.

Run after q101_bias.py and q101_face.py for all variants.
    python -IB q101_transfer.py > out/q101_transfer.txt
"""
import csv
from fractions import Fraction as F
from itertools import combinations
from math import factorial, floor
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_aggregate import OUT, SEEDS, VARIANTS, read

TAIL = F(7, 10**6)


def constants():
    def exp_interval(x):
        partial = sum(x**j / factorial(j) for j in range(13))
        return partial, partial + x**13 / factorial(13) / (1 - x / 14)

    a = 2900
    lo, hi = exp_interval(F('1.6'))
    assert hi < 5 and F('.012') * (1 - 1 / lo) / F('1.6') > F('.0059')
    assert F('.17') * exp_interval(F('.2'))[1] * F('.05')**2 / 2 < F('.00026')
    assert (F('.00026') + F(2, a)) / 3 < F('.00032')
    # The square-root term is bounded by squaring two positive numbers.
    budget = TAIL / F('1.5') - F(51, 2 * a**2)
    assert budget > 0 and budget**2 > F('16.2')**2 * F('.00032') / (3 * a**3)
    r, d = F('.32'), F('.85') * F('.4')
    rem = F('16.2') * d / a + F(51, a**2)
    assert 3 * rem < F('.01')
    barrier = -F('.0059') + ((F('1.2') / r + F('16.2') * F('.85')) / a +
                               F(51, a**2) / r) / F('1.6')
    assert 8 / F('2.01') * barrier + F('1.5') * rem / a / F('1.6')**2 < 0
    assert 8 / F('2.01') * (F('.8') - F('16.2') / a) > 3
    assert 8 / F('1.99') * (F('1.2') + F(51, a))**2 / F('3.2') < 2


def outward(x, low):
    v = (x if low else -x) * 10**12
    n = (1 if low else -1) * (v.numerator // v.denominator)
    return ('-' if n < 0 else '') + f'{abs(n) // 10**12}.{abs(n) % 10**12:012d}'


def sign(interval):
    lo, hi = interval
    assert lo <= hi and (lo > 0 or hi < 0), interval
    return 1 if lo > 0 else -1


def subtract(x, y):
    return x[0] - y[1], x[1] - y[0]


def distance(x):
    return max(x[0], -x[1], 0)


def bound(flow, bias):
    assert flow['status'] == 'certified' and F(flow['alpha_lower']) >= 2900
    assert F(flow['distance_upper']) <= F('.05')
    lo, hi = F(flow['b_lower']), F(flow['b_upper'])
    assert F('-.17') <= lo <= hi <= F('.17')
    beta = lo - TAIL, hi + TAIL

    def coeff(ij):
        def term(tag, slope):
            vals = [F(bias[f'{tag}_{ij}_{s}']) / (1 + slope * b)
                    for s in ('lo', 'hi') for b in beta]
            return min(vals), max(vals)
        return tuple(map(sum, zip(term('A', 1), term('B', -1), term('cross', 0))))

    d, rev = coeff(15), coeff(51)
    return beta, d, rev, subtract(d, rev)


def uniform_sign(bias, coordinate, radius):
    """Bound (1-b^2) times a coordinate (or their difference) by quadratics."""
    def block(tag, side):
        def value(ij, edge):
            return F(bias[f'{tag}_{ij}_{edge}'])
        if coordinate == 'difference':
            return value(15, side) - value(51, 'hi' if side == 'lo' else 'lo')
        return value(coordinate, side)
    for side, s in (('lo', 1), ('hi', -1)):
        u, v, w = (block(tag, side) for tag in ('A', 'B', 'cross'))
        points = [-radius, radius]
        if w and abs((v-u)/(2*w)) < radius:
            points.append((v-u)/(2*w))
        if all(s*(u*(1-b)+v*(1+b)+w*(1-b*b)) > 0 for b in points):
            return s
    return 0


def uniform_counts(bias):
    print('radius uniform_sign_15 uniform_sign_51 different opposite opposite_seeds')
    for radius in ('1', '.8432', '.170007'):
        signs = {s: [uniform_sign(row, tag, F(radius)) for tag in (15, 51, 'difference')]
                 for (s, _), row in bias.items()}
        opposite = [s for s, (x, y, _) in signs.items() if x*y < 0]
        print(radius, *(sum(v[j] != 0 for v in signs.values()) for j in range(3)),
              len(opposite), *opposite)


def main():
    constants()
    bias = read('bias', (16,))
    uniform_counts(bias)
    roots = [tuple(tuple(F(row[f'Y_{ij}_{s}']) for s in ('lo', 'hi')) for ij in (15, 51))
             for row in bias.values()]
    print('k=16. Opposite signs at the common residual:',
          sum(sign(y) != sign(z) for y, z in roots), 'of', len(bias))
    print('variant min_alpha max_distance max_abs_b0 forward_pos reverse_pos opposite min_abs_D15 min_abs_D51 min_abs_difference')
    data = {}
    for variant in VARIANTS:
        rows = read('face_' + variant, (16,))
        for key, flow in rows.items():
            assert flow['variant'] == variant
            data[variant, key[0]] = bound(flow, bias[key])
        bounds = [data[variant, seed] for seed in SEEDS]
        for _, d, rev, diff in bounds:
            sign(d), sign(rev), sign(diff)
        print(variant, floor(min(F(r['alpha_lower']) for r in rows.values())),
              outward(max(F(r['distance_upper']) for r in rows.values()), False),
              outward(max(abs(F(r[k])) for r in rows.values() for k in ('b_lower', 'b_upper')), False),
              sum(sign(z[1]) > 0 for z in bounds), sum(sign(z[2]) > 0 for z in bounds),
              sum(sign(z[1]) != sign(z[2]) for z in bounds),
              *(outward(min(distance(z[j]) for z in bounds), True) for j in (1, 2, 3)))
    print('Distinct certified limits on the same samples, out of 32. Pairs b_inf D15 D51')
    for a, b in combinations(VARIANTS, 2):
        print(a, b, *(sum(distance(subtract(data[a, s][j], data[b, s][j])) > 0
                          for s in SEEDS) for j in (0, 1, 2)))
    with (OUT / 'q101_transfer.csv').open('w', newline='') as file:
        csvout = csv.writer(file, lineterminator='\n')
        csvout.writerow(['variant', 'seed', 'k'] +
                        [tag + suffix for tag in ('b_inf', 'D15', 'D51', 'difference')
                         for suffix in ('_lo', '_hi')])
        for (v, s), values in data.items():
            csvout.writerow([v, s, 16, *(outward(x, i == 0) for pair in values
                                          for i, x in enumerate(pair))])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    main()
