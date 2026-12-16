"""Endpoint residuals on the rank-four manifold for both ends of 32 k=16 pilots.

Python with NumPy, SciPy and python-flint.
    python -IB q101_rank_endpoint.py > out/q101_rank_endpoint.csv
"""
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_bias import A, E, EPS, Mat, OUT, equilibrium_moments, frob, np, outward, strict_pd

BASIS = np.stack([E[i, i]-E[3, 3] for i in range(3)] +
                 [E[i, j] for i in range(8) for j in range(8)
                  if i != j and min(i, j) < 4], axis=1)
V = Mat(BASIS.tolist())
I = Mat(np.eye(47, dtype=int).tolist())
SIGNS = Mat([list(s) for s in product((-1, 1), repeat=4)])


def trial(seed, C, side):
    rows = np.roll(C.reshape(-1, 8, 8), (4*side, 4*side), axis=(1, 2))
    count_a = rows[:, :4, :4].trace(axis1=1, axis2=2)
    count_b = rows[:, 4:, 4:].trace(axis1=1, axis2=2)
    if min(count_a) < 1 or min(count_b) < 1:
        raise ArithmeticError('invalid mask')
    H = rows[count_a == 1].reshape(-1, 64)
    y, g, M = equilibrium_moments(H @ BASIS / 2)
    if not (frob(g) < EPS/100 and strict_pd(M - g*g.transpose() - 3*I/100)):
        raise ArithmeticError('endpoint residual has no certificate')
    # The radius in y is EPS. The basis has operator norm 2 and each query
    # has norm 2 on the occupied group. Enclose the unhalved tests jointly.
    Y = Mat(8, 8, (V*y).entries())
    cross = Mat([[Y[i, j] for j in range(4, 8)] for i in range(4)])
    gap = min(abs(z).lower() for z in (SIGNS*cross).entries()) - 4*EPS
    if not gap > A(2)/10**6:
        raise ArithmeticError('unresolved endpoint test')
    return seed, 16, 'AB'[side], len(H), outward(frob(g), False), outward(gap, True), 512


if __name__ == '__main__':
    print('seed,k,occupied,active_rows,gradient_upper,min_test_absolute_lower,eventual_errors')
    with np.load(OUT/'q101_inputs.npz') as states:
        for i, C in enumerate(states['C16'], 100):
            for side in range(2):
                print(*trial(i, C, side), sep=',', flush=True)
