#!/usr/bin/env python3
"""Numerical check of the static intuition in 03-assessment.md §3.3.

(a) For the 2x2 block [[a, lam + c], [c, a]] the nuclear norm equals sqrt(4a^2 + lam^2)
    for every c with a^2 > c(lam + c) (det > 0), while the Frobenius norm grows with c.
(b) For M = a*I + S + A (S symmetric, A antisymmetric, 8x8, fixed), the nuclear norm satisfies
    ||M||_* = tr M + ||A||_F^2 / (2a) + O(a^-2): the symmetric part is invisible at first order.

Usage: python -I static_nuclear.py
"""
import numpy as np


def nuc(M):
    return np.linalg.svd(M, compute_uv=False).sum()


lam = 2 * np.arctanh(0.2)
print("(a) 2x2 block, lam = %.6f" % lam)
for a in (5.0, 20.0):
    for c in (0.0, 0.05, 0.2, 0.5):
        M = np.array([[a, lam + c], [c, a]])
        print(f"  a={a:5.1f} c={c:4.2f}  nuc={nuc(M):.12f}  sqrt(4a^2+lam^2)={np.sqrt(4*a*a+lam*lam):.12f}"
              f"  frob={np.linalg.norm(M):.6f}")

print("(b) 8x8: (||M||_* - tr M - ||A||^2/(2a)) * a^2 should stay bounded")
rng = np.random.default_rng(0)
R = rng.normal(size=(8, 8))
S, A = (R + R.T) / 2, (R - R.T) / 2
for a in (10.0, 40.0, 160.0, 640.0):
    M = a * np.eye(8) + S + A
    first = np.trace(M) + np.linalg.norm(A) ** 2 / (2 * a)
    naive_sym = np.trace(M) + np.linalg.norm(S - np.trace(S) / 8 * np.eye(8)) ** 2 / (2 * a)
    print(f"  a={a:6.1f}  resid*a^2={(nuc(M) - first) * a * a: .5f}"
          f"   (if S mattered instead: {(nuc(M) - naive_sym) * a: .5f} * 1/a)")
