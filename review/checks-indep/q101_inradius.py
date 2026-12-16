"""Certify hard-row inradii of the original k=16 pilot in all 62 dimensions.

From review/checks-indep run
/usr/bin/python3 -IB q101_inradius.py > out/q101_inradius.csv
Only integer inequalities verify the final radius. See ../q101/inradius.md.
"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[variable] = "1"

from math import isqrt
from pathlib import Path
import sys

import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from q101_sampling import from_X
from scipy.linalg import eigvalsh

GRAM = np.eye(62, dtype=np.int64)
GRAM[:3, :3] += 1
GRAM[3:6, 3:6] += 1
SCALE = 10000


def propose(A, target=.070, iterations=128):
    """Seek an entrywise nonnegative quadratic combination of pairs of slacks."""
    C = np.zeros((63, 63))
    C[0, 0] = 1
    C[1:, 1:] = -4 * target**2 * GRAM
    L = np.linalg.inv(np.linalg.cholesky(A @ A.T))
    U = L @ A
    C = L @ C @ L.T
    Z = D = C
    for j in range(iterations):
        B = np.maximum(0, U.T @ Z @ U)
        last, D = D, Z - (U @ B @ U.T - C)
        Z = D + (j / (j + 3)) * (D - last)
    return np.rint((B + B.T) * 2**43).astype(np.int64)


def integer_pd(H):
    """Strict diagonal dominance after an integer congruence proves positivity."""
    inv = np.linalg.inv(np.linalg.cholesky(H))
    R = np.rint(inv * 2**42).astype(np.int64).astype(object)
    K = R @ H.astype(object) @ R.T
    diff = 2 * K.diagonal() - abs(K).sum(axis=1)
    if diff.min() <= 0:
        raise ArithmeticError("inconclusive congruence")
    return int(diff.min())


def certify(A, B):
    n = A.shape[1]
    if (A.shape[0] != 63 or abs(A).max() > 1 or B.shape != (n, n)
            or B.min() < 0 or not np.array_equal(B, B.T)
            or n*n*int(B.max()) >= 2**60):
        raise ArithmeticError("invalid quadratic weights or integer range")
    T = A @ B @ A.T
    a = int(T[0, 0])
    b = T[1:, 0].tolist()
    H = -T[1:, 1:]
    # beta >= sqrt(b.T @ GRAM^{-1} @ b), using the two 3x3 diagonal blocks.
    squared = 4*sum(x*x for x in b) - sum(b[:3])**2 - sum(b[3:6])**2
    beta = isqrt(squared) // 2 + 1
    lam = eigvalsh(H, GRAM)[0]
    q = int(SCALE * ((beta*beta + a*lam)**.5 - beta) / (2*a))
    c = (4*a*q*q + 4*beta*q*SCALE + SCALE**2 - 1) // SCALE**2
    if q <= 0 or c >= 2**60:
        raise ArithmeticError("nonpositive candidate or integer range")
    pd_margin = integer_pd(H - c * GRAM)
    return q, a, beta, c, pd_margin


def trial(seed, rows):
    A = from_X(rows / 2)
    q, a, beta, c, margin = certify(A, propose(A))
    print(seed, 16, A.shape[1], f"{q / SCALE:.4f}", a, beta, c, margin,
          sep=",", flush=True)


if __name__ == "__main__":
    print("seed,k,hard_rows,eta_lower,a,beta,c,congruence_margin")
    with np.load(HERE / "out/q101_inputs.npz") as inputs:
        data = inputs["C16"]
    for seed, rows in enumerate(data, 100):
        trial(seed, rows)
