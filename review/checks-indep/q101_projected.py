"""Finite checks of promotion.md, incidence.md §5, filter.md §6, projected.md.

Run /usr/bin/python3 -IB q101_projected.py > out/q101_projected.txt.
All comparisons are exact over the rationals. Sine factors in partition
identities may be replaced by arbitrary scalars. The probability estimates
require the arguments in the linked notes.
"""
from itertools import product
from pathlib import Path
from runpy import run_path

from sympy import Matrix, Rational as F, diag, eye, ones, zeros


case = run_path(str(Path(__file__).with_name("q101_ridge.py")))
A, p, d, m, edges = [case[k] for k in ("A", "p", "d", "m", "edges")]


def support_calculus():
    # v and w as linear functions of Gaussian (Z, g), including all signs of
    # the independent comparison row. Eta is a rational square in this example.
    root = F(2, 3)
    eta = root**2
    R = eta * (eta**2 * eye(m) + A * A.T).inv()
    P = (eye(d) - A.T * R * A / eta) / eta
    V = R / eta * (-root * A).row_join(root**3 * eye(m))
    W = (root * eye(d)).row_join(zeros(d, m)) + A.T * V
    assert V * V.T == R
    assert W * W.T == eta**2 * P
    assert W * V.T == zeros(d, m)
    print("Gaussian forcing: both covariances and cross-covariance exact")

    # Fix the last coordinate x. On each support for the other variables
    # evaluate the derivative of the reduced objective at two points.
    gram = A * A.T + eta**2 * eye(m)
    linear = Matrix([1, -2, 4, -7, 11, 14, -17])
    slopes = 0
    for mask in range(1 << (m-1)):
        D = [i for i in range(m-1) if mask >> i & 1]
        G = gram.extract(D, D).inv()
        C = A.extract(D, range(d))
        row = A.row(m-1)
        phat = eye(d) - C.T * G * C
        deriv = []
        for x in (0, F(1, 7)):
            y = G * (linear.extract(D, [0]) - x * C * row.T)
            deriv.append(gram[m-1, m-1]*x - linear[m-1] + (row * C.T * y)[0])
        assert (deriv[1] - deriv[0])*7 == eta**2 + (row * phat * row.T)[0]
        slopes += 1
    print("Profile slopes after fixing one row:", slopes)


def redraw():
    b = (1, -2, 3, 5, -8, 13)
    r = F(1, 5)
    eps = (1, 1, -1, 1, -1, -1)
    base = sum(c*x for c, x in zip(b, eps))
    vals = []
    for nxt in product((1, -1), repeat=len(b)):
        k = sum(x != y for x, y in zip(nxt, eps))
        prob = (r*r/2)**k * (1-r*r/2)**(len(b)-k)
        vals.append((prob, sum(c*x for c, x in zip(b, nxt)) - base))
    assert sum(pr for pr, _ in vals) == 1
    mean = sum(pr*delta for pr, delta in vals)
    var = sum(pr*(delta-mean)**2 for pr, delta in vals)
    assert mean == -r**2 * base
    assert var == (2*r**2-r**4)*sum(c*c for c in b)
    print("One-row redraw: mean and variance exact on", len(vals), "outcomes")


def split_labels():
    B = Matrix(m, 2*p, lambda e, i: int(i in edges[e]))
    center = eye(p) - ones(p)/p
    Pi = diag(center, center)
    assert Pi * Pi == Pi
    R = (eye(m) + A * A.T).inv()
    Rp = R - diag(*R.diagonal())
    sigma = Matrix([(-1)**(k*k//3) for k in range(m)])
    signs = diag(*sigma)
    chi = Matrix([2, -1, 0, 3, 1, 1, -3])
    mu = Matrix([F(i+1, i+2) for i in range(m)])
    v0 = Pi * B.T * mu
    c = B * Pi * B.T
    sine = diag(*[F((-1)**k, k+1) for k in range(m)])
    direct = sine * (B * v0 + (c - diag(*c.diagonal()))*chi)
    off = B.T * signs * Rp * direct
    avg_z = zeros(m, 1)
    avg_off = zeros(2*p, 1)
    for mask in range(1 << m):
        take = diag(*[(mask >> i) & 1 for i in range(m)])
        kept = eye(m)-take
        avg_z += 2*take*sine*(B*v0 + 2*c*kept*chi)
        # For g=e the three labels f,e,g give only two distinct labels,
        # so the contribution has been counted twice.
        left = B.T * signs * kept
        s0 = left * Rp * take * sine * B * v0
        s1 = left * Rp * take * sine * c * kept * chi
        s2 = left * diag(*chi) * Rp.multiply_elementwise(c.T) * take * sine * ones(m, 1)
        avg_off += 4*s0 + 8*s1 - 4*s2
    assert avg_z == 2**m * direct
    assert avg_off == 2**m * off
    print("Both label-splitting identities on", 2**m, "partitions, including g=e")


def powers():
    a, b, l, r = F(68, 100), F(36, 100), F(2, 1000), F(23, 100)
    q_infty, energy = l-(1-b)/2, l+(1-b)/2
    incidence = max(l+(1+b)/2, 2*l+F(1, 2))
    assert incidence < F(69, 100)
    main = max(2-a, 1+energy, F(3, 2)+q_infty,
               F(3, 2)-b/2, 1+b/2, F(1, 2)+F(69, 100))
    assert main == F(1322, 1000)
    assert q_infty+r == F(-88, 1000)
    assert 2 - 2*r + q_infty == F(1222, 1000) < main
    gain = (1-a)/2
    assert 2-F(677, 1000) == gain+F(1163, 1000) > main
    assert gain+F(841, 1000) > 1
    print("Weighted bound, absorption coefficient, remainder exponents:",
          main, q_infty+r, 2-2*r+q_infty)
    print("Margin and width leading-order slack:", 2-F(677, 1000)-main)

    # Alternative regime, ignoring polylogarithms. At equality in absorption,
    # r gets an extra logarithmic factor after the other bounds are fixed.
    a, b, r = F(3, 4), F(1, 2), F(1, 4)
    q_infty = -(1-b)/2
    assert q_infty + r == 0
    terms = (2-a, F(3, 2)-b/2, 1+b/2, F(1, 2)+(1+b)/2,
             1+(1-b)/2, F(3, 2)+q_infty, 2-2*r+q_infty)
    assert set(terms) == {F(5, 4)}
    margin, width, trace = terms[0]-2, terms[0]-(1-a)/2, 1-(1-a)/2
    assert (margin, width, trace) == (F(-3, 4), F(9, 8), F(7, 8))
    print("With logarithmic slack, margin, width, trace exponents:", margin, width, trace)


if __name__ == "__main__":
    support_calculus()
    redraw()
    split_labels()
    powers()
