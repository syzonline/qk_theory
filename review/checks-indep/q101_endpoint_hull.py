"""Endpoint exclusion by twelve rank-one probes per orientation.

From review/checks-indep run
    /usr/bin/python3 -IB q101_endpoint_hull.py > out/q101_endpoint_hull.txt
"""

import sys
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import comb, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import nested, np
from q101_sampling import _certificate, from_X, sparse_witness
from scipy.optimize import linprog


def bad_edges():
    # First sign distinguishes the two vertices of a B-cube edge.
    cube = list(product((-1, 1), repeat=4))
    patterns = [(1, 0, 0, 0), (2, 1, 1, 1), (1, 1, 1, 0)]
    hemispheres = {
        sum((sum(a*b*c for a, b, c in zip(x, s, v)) > 0) << j
            for j, x in enumerate(cube))
        for pattern in patterns for v in set(permutations(pattern)) for s in cube
    }
    bad = {0}
    for h in hemispheres:
        assert h.bit_count() == 8
        x = h
        while x:
            bad.add(x)
            x = (x - 1) & h
    assert len(hemispheres) == 104 and len(bad) == 5249
    return bad


def negative_bound(k, bad):
    # All arithmetic through the final comparison is exact.
    missing = Fraction(225-k, 225)**2
    a, b = (1-missing).as_integer_ratio()
    weight = [a**i.bit_count() * (b-a)**(8-i.bit_count()) for i in range(256)]
    degree = [0]*256
    for z in bad:
        degree[z >> 8] += weight[z & 255]
    f, g, star = [Fraction(sum(w*d**i for w, d in zip(weight, degree)),
                           b**(8*(1+i))) for i in (1, 2, 3)]
    path = Fraction(sum(weight[z >> 8]*degree[z >> 8]*weight[z & 255]*degree[z & 255]
                        for z in bad), b**32)
    r = 4*f
    t = 8*(g + f*f)
    u = 8*f**3 + 24*f*g + 8*star + 24*path
    # Assign one failure per omission to a pivot j and a class (i,relative sign).
    v = [1, 8*r, 8*t + 56*r*r, 8*u + 168*t*r + 336*r**3]
    probes = 2*sum(prod(v[z.count(j)] for j in range(4))
                   for z in product(range(4), repeat=4)
                   if all(i != j for i, j in enumerate(z)))
    hard = 32*(60*missing**16 + 2*comb(32, 5)*missing**20)
    return probes, hard


def verify_probe(X, o, j, signs):
    """Integer X=2 times each hard row, with occupied group first."""
    other = [i for i in range(4) if i not in (o, j)]
    v = np.eye(4, dtype=np.int64)[j]
    v[other] = signs
    selected = (X[:, 4+j, 4+j] == 1) & (X[:, 4:8, 4+j][:, other] == signs).all(1)
    Y = X[selected].reshape(-1, 64)
    # Sum of the selected 2X under the proposed probability equals target/4.
    target = np.eye(8, dtype=np.int64)
    target[4:, 4:] = 0
    target[4:, 4+j] = 4*v
    A = np.vstack((np.ones(len(Y), dtype=np.int64), (4*Y-target.ravel()).T))
    res = linprog(np.zeros(len(Y)), A_eq=A, b_eq=np.eye(65)[0], method="highs-ds")
    assert res.success
    sparse_witness(A[:, res.x > 1e-9])
    return len(Y)


def examples():
    # The displayed omissions are witnesses selected after inspecting the seeds.
    # The two entries refer to local indices in the missing group, zero based.
    cases = {40000: (1, 1), 40001: (3, 3), 40002: (1, 2), 40003: (2, 1)}
    print('Examples only, k=64, each extends through k=225 by nesting.')
    print('seed hard_hull omitted_if_A_occupied omitted_if_B_occupied '
          'exact_probes min_candidates')
    for seed, omitted in cases.items():
        sample = nested(seed, 64)
        status = _certificate(from_X(sample), True)
        assert status == 'full'
        X = np.int64(2*sample.reshape(-1, 8, 8))
        hard = X[X.trace(axis1=1, axis2=2) == 2]
        counts = []
        for shift, o in zip((0, 4), omitted):
            idx = np.arange(8) ^ shift
            rows = hard[:, idx, :][:, :, idx]
            for j in range(4):
                if j != o:
                    for signs in product((-1, 1), repeat=2):
                        counts.append(verify_probe(rows, o, j, signs))
        assert len(counts) == 24
        print(seed, status, 5+omitted[0], 1+omitted[1], len(counts), min(counts))


def up(x):
    y = -(x.numerator * 10**9 // -x.denominator)
    return f'{y//10**9}.{y%10**9:09d}'


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    bad = bad_edges()
    print('Bad 4-cube subsets by size', sorted(Counter(z.bit_count() for z in bad).items()))
    print('k probe_failure hard_hull_failure union_upper (outward rounded)')
    for k in (102, 103, 110, 128, 160, 225):
        a, b = negative_bound(k, bad)
        assert (a+b < Fraction(1, 20)) == (k >= 103)
        print(k, up(a), up(b), up(a+b))
    examples()
