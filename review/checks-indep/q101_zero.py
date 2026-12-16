"""Exact algebra checks for zero.md, plus transfer of existing confidence endpoints.

Use Python with NumPy from review/checks-indep.
    python3 -IB q101_zero.py > out/q101_zero.txt
"""
from fractions import Fraction as Q
from pathlib import Path
import numpy as np


def inner(left, right):
    return (left * right).sum()


def matrix(rows):
    return np.array([[Q(e) for e in row] for row in rows], dtype=object)


def product(B):
    return B[:, :2].T @ B[:, 2:]


def apply(B, M):
    return np.c_[B[:, 2:] @ M.T, B[:, :2] @ M]


def algebra():
    # A pair of nonaligned orthonormal bases. Hyperbolic angles use rational exp.
    P = matrix([[3, -4], [4, 3]]) / 5
    R = matrix([[5, 12], [-12, 5]]) / 13
    B = matrix([[1, 2, 0, 3], [2, -2, 1, -3], [0, -1, 1, 3], [-1, 0, -2, 0]]) / 11
    X = [P, R, matrix([[2, 3], [-4, 2]])]
    b = np.array([Q(2, 3), Q(2, 3), Q(1, 3)])
    M = sum(x * t**2 for x, t in zip(X, b))
    # Unit parameter sphere ∥Z∥²=2 and its weight lift. Test every coordinate derivative.
    Z = np.eye(4, dtype=object) * Q(2, 3)
    Z[0, 1], Z[3, 0] = Q(1, 3), Q(1, 3)
    gamma = Q(1, 8)
    zeta = inner(product(Z), M)
    assert zeta and inner(Z, Z) == 2 and b @ b == 1

    def psi(U, p):
        return sum(t**2 * (inner(product(U), x) - gamma * inner(U, U) / 2)
                   for t, x in zip(p, X))

    dZ = zeta * (apply(Z, M) / zeta - Z) + (zeta - gamma) * Z
    for k in range(Z.size):
        H = np.zeros_like(Z)
        H.flat[k] = Q(1)
        assert (psi(Z + H, b) - psi(Z - H, b)) / 2 == dZ.flat[k]
    for j, e in enumerate(np.eye(3, dtype=int)):
        assert (psi(Z, b + e) - psi(Z, b - e)) / 2 == 2*b[j]*(inner(product(Z), X[j])-gamma)
    print('Polynomial gradients: all factor and weight coordinates agree exactly.')

    n = 0
    for rank in (1, 2):
        L = np.diag([Q(2), Q(rank-1)])
        D = np.diag([Q(1), Q(rank-1)])
        target = P @ L @ L @ R.T
        normal = P @ D @ R.T / (L @ L).trace()
        for x, y in ((0, 1), (Q(3, 5), Q(4, 5)), (Q(4, 5), Q(3, 5)), (1, 0)):
            # a=1 and initialization c=2x². Hidden columns (x, x) and (y, -y).
            C = np.r_[x * L, x * L]
            V = np.r_[y * L, -y * L]
            for e in range(1, 9):
                ch, sh = Q(e*e+1, 2*e), Q(e*e-1, 2*e)
                ref = np.c_[(ch*C+sh*V) @ P.T, (sh*C+ch*V) @ R.T]
                assert np.array_equal(product(ref), 2*sh*ch*target)
                assert inner(ref, ref)/2 == (L @ L).trace()*(ch*ch+sh*sh)
                diff = B-ref
                assert inner(diff, apply(B, M)-apply(ref, normal)) == (
                    inner(product(B)-product(ref), M-normal) + inner(product(diff), M+normal))
                n += 1
    print('Hyperbolic comparator and joint derivative:', n, 'cases, ranks 1 and 2.')

    for i in range(1, 10):
        for j in range(1, 10):
            ch = np.diag([Q(e*e+1, 2*e) for e in (i, j)])
            sh = np.diag([Q(e*e-1, 2*e) for e in (i, j)])
            W = np.block([[ch @ P.T, sh @ R.T], [sh @ P.T, ch @ R.T]])
            A, K, G = W[:, :2].T @ W[:, :2], W[:, 2:].T @ W[:, 2:], product(W)
            inv = np.diag([1/r for r in ch.diagonal()**2+sh.diagonal()**2])
            Z = P @ ch @ sh @ inv @ R.T
            assert np.array_equal(A @ Z+Z @ K, G)
            S = inner(W, W)/2
            assert 2*inner(G, Z) == S-inv.trace() <= (S*S-4)/S
    print('Scalar initialization metric identity: 81 rational spectra.')


def report():
    # The table is from q101_nearby_stats.py. No second allocation of confidence.
    lines = (Path(__file__).resolve().parent/'out/q101_nearby.txt').read_text().splitlines()
    bounds = {key: (side, Q(value)) for key, side, n, count, value, ties, failures
              in map(str.split, lines[2:-1])}
    for norm, k in (('F', 4), ('N', 6)):
        side, lo = bounds[norm+str(k-1)]
        assert side == 'lo' and lo > Q(1, 20)
        upper = [bounds[norm+str(j)] for j in range(k, 9)] + [bounds['H9']]
        assert all(s == 'hi' and u <= Q(1, 20) for s, u in upper)
        print(norm, 'threshold', k, 'previous lower', lo, 'max later upper', max(u for _, u in upper))
    print('Common isotropic factors: k>=9 sufficient, H9 upper', bounds['H9'][1])


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    algebra()
    report()
