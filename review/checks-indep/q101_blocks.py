"""Exact checks and a floating three-group diagnostic for blocks.md and selection.md.

From review/checks-indep run
    OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -IB q101_blocks.py > out/q101_blocks.txt
"""
from itertools import product
from fractions import Fraction as Q

import numpy as np
import sympy as sp
from scipy.integrate import solve_ivp


def coordinates(sizes):
    for start, n in zip(np.cumsum((0,) + sizes), sizes):
        yield list(range(start, start + n))


def masks(sizes):
    d = sum(sizes)
    for choice in product(*coordinates(sizes)):
        m = np.zeros(d, dtype=int)
        m[list(choice)] = 1
        for sign in product([-1, 1], repeat=d):
            yield np.outer(sign, m * sign).ravel()


def check_groups(sizes):
    d = sum(sizes)
    rows = np.stack(list(masks(sizes)))
    n = len(rows)
    # Exact covariance of X=C/2. The full matrix includes the trace-null directions.
    mu = rows.sum(axis=0)
    expected = sp.zeros(d*d)
    center = sp.zeros(d)
    groups = list(coordinates(sizes))
    for i, a in enumerate(groups):
        p = len(a)
        for x, y in product(a, repeat=2):
            center[x, x] = sp.Rational(1, 2*p)
            expected[x*d+y, x*d+y] = sp.Rational(1, 4*p)
            expected[x*d+x, y*d+y] -= sp.Rational(1, 4*p*p)
        for b in groups[i+1:]:
            q = len(b)
            for x, y in product(a, b):
                f, r = x*d+y, y*d+x
                expected[f, f], expected[r, r] = sp.Rational(1, 4*q), sp.Rational(1, 4*p)
                expected[f, r] = expected[r, f] = sp.Rational(1, 4*p*q)
    assert 2*n*center == sp.Matrix(mu.reshape(d, d))
    assert 4*n*n*expected == sp.Matrix(n*(rows.T @ rows)-np.outer(mu, mu))
    rank = expected.rank()
    assert rank == d*d-len(sizes)
    print("hard rows, covariance rank", sizes, n, rank)
    return rows/2.


def check_formula():
    p, q = sp.symbols('p q', positive=True)
    H = sp.Matrix([[p, 1], [1, q]])/(4*p*q)
    R = sp.Matrix([[1/(2*p), 1/(2*q)], [1/(2*q), 1/(2*p)]])
    C = 2*sp.Matrix([[q*q-p, q*(p-1)], [p*p-q, p*(q-1)]])/(p*q-1)
    assert (H*C-R).applyfunc(sp.simplify) == sp.zeros(2)
    assert C.subs({p: 4, q: 4}) == sp.ones(2)*sp.Rational(8, 5)
    assert C[1, 0].subs(q, p*p) == 0
    print("all p,q with pq>1: H C = R, equal p=q=4: C/2=4/5, q=p^2: C21=0")


def check_selection():
    C = []
    A = np.array([[5, 8, 0, 0], [8, 20, 0, 0], [0, 0, 35, -8], [0, 0, -8, 20]])
    assert sp.Matrix(A).is_positive_definite
    for s in product([-1, 1], repeat=4):
        if s[0]*s[1] == s[2]*s[3]:
            for mask in ([1, 0, 1, 0], [0, 1, 0, 1]):
                x = np.outer(s, np.array(s)*mask)
                assert (x*A).sum() == 40
                C.append(x)
    assert np.sum(C, axis=0).tolist() == (len(C)*np.eye(4, dtype=int)//2).tolist()
    signs = np.array(list(product([-1, 1], repeat=4)))
    gaps = signs * (signs @ A)
    assert (gaps < 0).sum() == 8 and gaps.min() == -3
    print("four-bit example: training rows, errors, min gap at unit train margin",
          len(C), (gaps < 0).sum(), Q(int(gaps.min()), 40))
    # Check the signed rank-one construction with radicals.
    for v in ([1, 1, sp.Rational(1, 2)], [2, 0, sp.Rational(3, 4)]):
        mean = sp.zeros(3)
        for signs in product([-1, 1], repeat=3):
            u = sp.Matrix([s*sp.sqrt(x) for s, x in zip(signs, v)])
            mean += u*u.T/8
        assert mean == sp.diag(*v)
    # e in [2.718,2.719]. At d0=-exp(-2s), the margin gap exceeds 1000 exp(s).
    lo, hi = Q(2718, 1000), Q(2719, 1000)
    assert (lo**10-1)/16 - hi**6/2 > 1000
    print("three-dimensional example: rank-one means and d0 barrier lower bound passed")


def diagnostic(X, sizes):
    # Positive weights, shared endpoints, distinct rates, asymmetric initial factors.
    d = sum(sizes)
    groups = list(coordinates(sizes))
    widths = np.repeat(sizes, sizes)
    Z = np.zeros((d, d))
    for i, j, x in [(0, 1, .4), (0, 3, .2), (1, 3, .45), (3, 1, -.14),
                    (5, 2, .2), (4, 4, -.1), (2, 2, .15), (3, 4, .1)]:
        Z[i, j] = x
    U = np.eye(d)*2 + .06*np.triu(np.ones((d, d)), 1)
    V = np.roll(np.eye(d), 1, axis=0)*.2
    delta = U @ U.T-V @ V.T
    assert np.linalg.eigvalsh(delta)[0] > 3

    def rhs(s, w):
        U, V = w.reshape(2, d, d)
        G = U.T @ V
        E = G-Z
        for indices in groups:
            E[indices, indices] -= np.mean(E[indices, indices])
        logits = -(X @ E.ravel())  # common terms cancel for exponential loss
        prob = np.exp(logits-logits.max())
        M = ((prob/prob.sum()) @ X).reshape(d, d)
        return np.array([V @ M.T, U @ M]).ravel()

    samples = [5, 8, 11, 14]
    sol = solve_ivp(rhs, (0, max(samples)), np.array([U, V]).ravel(), method="Radau",
                    t_eval=samples, rtol=2e-9, atol=2e-11)
    assert sol.success, sol.message
    pairs = [(0, 1), (0, 3), (1, 3), (2, 5)]
    print("three groups, exponential loss, floating diagnostic")
    print("pairs uv:", pairs, "columns: s, a_i/exp(s/n_i), (a_i+a_j)(G_uv-Z_uv,G_vu-Z_vu)")
    for s, w in zip(samples, sol.y.T):
        U, V = w.reshape(2, d, d)
        G = U.T @ V
        a = np.array([G[i, i].mean() for i in groups])
        diag = np.repeat(a, sizes)
        obs = [(diag[i]+diag[j])*(G[u, v]-Z[u, v])
               for i, j in pairs for u, v in [(i, j), (j, i)]]
        print(s, *(f"{x:.5f}" for x in [*list(a/np.exp(s/np.array(sizes))), *obs]))
    limit = []
    for i, j in pairs:
        p, q = widths[i], widths[j]
        H = np.array([[p, 1], [1, q]])/(4*p*q)
        force = np.array([[1/p, 1/q], [1/q, 1/p]]) @ [Z[i, j], Z[j, i]]/2
        limit.extend(np.linalg.solve(H, force))
    print("limits for pairs:", *(f"{x:.5f}" for x in limit))


if __name__ == "__main__":
    check_formula()
    check_selection()
    check_groups((2, 2, 2))
    sizes = (1, 2, 3)
    diagnostic(check_groups(sizes), sizes)
