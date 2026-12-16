"""Check the endpoint error criterion on all original k=16 samples using integers.

    /usr/bin/python3 -IB q101_endpoint.py > out/q101_endpoint.csv

A, B denote the occupied and missing groups in the possible endpoint.  A pair
is sought only among rows active there.  Its B masks may differ.
"""
from itertools import combinations, product
from pathlib import Path

import numpy as np


def components():
    # Two unordered disjoint nonempty subsets of four coordinates.
    # A sign pattern per subset is defined up to an overall sign.
    group = set(range(4))
    for a, b in ((1, 1), (1, 2), (1, 3), (2, 2)):
        for s in combinations(range(4), a):
            for t in combinations(sorted(group - set(s)), b):
                if a == b and s > t:
                    continue
                for first in product((1, -1), repeat=a - 1):
                    for second in product((1, -1), repeat=b - 1):
                        yield (s, np.array((1, *first))), (t, np.array((1, *second)))


def check(rows, offset):
    # Put A first.  The inputs are the matrices 2 X in row-major order.
    perm = np.arange(8) ^ offset
    X = rows.reshape(-1, 8, 8)[:, perm, :][:, :, perm]
    mask = np.diagonal(X, axis1=1, axis2=2)
    active = mask[:, :4].sum(axis=1) == 1
    X, mask = X[active], mask[active]
    ai = np.argmax(mask[:, :4], axis=1)
    rel = X[np.arange(len(X)), :, ai]  # s_i s, with entry i equal to +1
    if not (np.all(abs(rel) == 1) and np.all(mask[:, 4:].sum(axis=1) > 0)
            and np.array_equal(X, rel[:, :, None] * (rel * mask)[:, None, :])):
        raise ValueError('Invalid active mask row')
    missing = mask[:, 4:]
    checks = 0
    min_rows, min_pairs = len(X), 64
    for (s, first), (t, second) in components():
        keep = missing.sum(axis=1) == missing[:, s + t].sum(axis=1)
        for component, signs in ((s, first), (t, second)):
            uniform = abs(rel[:, 4:][:, component] @ signs) == len(component)
            keep &= (missing[:, component].sum(axis=1) == 0) | uniform
        for i in range(4):
            R = rel[(ai == i) & keep][:, np.arange(8) != i]
            # The 7 relative signs have 128 patterns, so the complement is 127-c.
            codes = set(((R == 1) @ (2 ** np.arange(7))).tolist())
            pairs = sum(127 - c in codes for c in codes if c < 64)
            if not pairs:
                raise ArithmeticError((offset, s, t, first, second, i))
            min_rows, min_pairs = min(min_rows, len(R)), min(min_pairs, pairs)
            checks += 1
    if checks != 232:
        raise ArithmeticError('Missing component pattern')
    return checks, min_rows, min_pairs


if __name__ == '__main__':
    print('seed,k,occupied,checks,min_rows,min_antipodal_pattern_pairs')
    with np.load(Path(__file__).resolve().parent / 'out/q101_inputs.npz') as data:
        rows = data['C16']
        if rows.shape != (32, 4096, 64) or rows.dtype.kind != 'i':
            raise ValueError('Unexpected input')
        for seed, sample in enumerate(rows, 100):
            for tag, offset in (('A', 0), ('B', 4)):
                print(seed, 16, tag, *check(sample, offset), sep=',')
