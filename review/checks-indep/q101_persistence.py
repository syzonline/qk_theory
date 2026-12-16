"""Rational bounds for actual late errors at rank-four endpoints of the optimal segment.

    python3 -IB q101_persistence.py > out/q101_persistence.txt
Requires the integer polynomial from q101_sampling.py (see sampling.md, §3).
"""
from fractions import Fraction as Q
from math import comb
from itertools import product
import json
from pathlib import Path


def single_switch(k):
    closed = sum(comb(28, i)*comb(169, k-2*i) for i in range(min(k//2, 28)+1))
    return 1 - Q(closed, comb(225, k))


def concentration(p):
    return sum(comb(32, i)*p**i*(1-p)**(32-i)*Q(comb(i, i//2), 2**i)
               for i in range(33))


def hull_bound(coeff, k):
    a = Q(225-k, 225)
    good_u = sum(c*a**(2*i) for i, c in enumerate(coeff))
    miss = 1-good_u**2
    return 8*miss**4 + 48*miss**6 + 576*a**64


def display(k, q, u):
    vals = (q, u, 1-q-u**4, 1-q-4*u**4, 512*(1-q-u), 1-q-8*u**4)
    print(k, *(f'{float(x):.10g}' for x in vals))
    return vals


def main():
    path = Path(__file__).resolve().parent/'out/q101_sampling.txt'
    coeff, = [json.loads(s[len('P6 coefficients '):]) for s in path.read_text().splitlines()
              if s.startswith('P6 coefficients ')]
    assert len(coeff) == 65 and sum(coeff) == 0 and coeff[0] == 1
    # Orthogonal sign directions. Any nonzero vector has at least eight
    # sign projections of nonzero value by conditioning on one nonzero bit.
    H = [v+(v[0]*v[1]*v[2],) for v in product((1, -1), repeat=3) if v[0] > 0]
    assert all(sum(i*j for i, j in zip(x, y)) == (4 if x == y else 0)
               for x in H for y in H)
    assert all(comb(i+1, (i+1)//2) <= 2*comb(i, i//2) for i in range(32))
    probabilities = [single_switch(k) for k in range(1, 225)]
    p, p9 = min(probabilities), min(probabilities[8:-8])
    assert p == Q(56, 225) and p9 == single_switch(9)
    u, u9 = concentration(p), concentration(p9)
    assert u < Q('.275176') and u9 < Q('.144591')
    print('Single query, at least one available switch: lower bounds k=1..224, 9..216',
          float(p), float(p9))
    print('k hull_failure_upper one_direction_atom_upper P_at_least_64_lower '
          'P_at_least_256_lower expected_liminf_lower both_256_lower')
    q38, q50 = (hull_bound(coeff, k) for k in (38, 50))
    assert q38 < Q('.044157') and q50 < Q('.000082')
    for ks, q, v in [('38..49', q38, u9), ('50..224', q50, u), ('223..224', Q(0), u)]:
        table = display(ks, q, v)
        assert table[5] > Q('.95') and table[4] > 370
    assert table[2] > Q('.99426') and table[3] > Q('.97706')
    line, = (s for s in (path.parent/'q101_full.txt').read_text().splitlines()
             if s.startswith('Failure probability <='))
    print('Holdout k=9.', line)
    q9 = Q(line.split()[-1])
    for ks, q, v in [('9..17', q9, u9), ('18..224', q9**2, u)]:
        table = display(ks, q, v)
        assert table[5] > Q('.95') and table[4] > 370


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    main()
