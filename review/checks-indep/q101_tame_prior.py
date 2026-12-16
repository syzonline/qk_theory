"""Exact 3-by-3 coordinate classifier from review/q105/tame.md."""

from fractions import Fraction as F


def matrix(entry):
    return [[entry(i, j) for j in range(3)] for i in range(3)]


def mult(a, b):
    return matrix(lambda i, j: sum(a[i][k] * b[k][j] for k in range(3)))


def inner(a, b):
    return sum(a[i][j] * b[i][j] for i in range(3) for j in range(3))


def split(a, b):
    return matrix(lambda i, j: a * p[i][j] + b * q[i][j])


def min_margin(g):
    return min(y[i][j] * g[i][j] for i in range(3) for j in range(3))


eye = matrix(lambda i, j: F(i == j))
p = matrix(lambda i, j: eye[i][j] - F(1, 3))
q = matrix(lambda i, j: F(1, 3))
assert mult(p, p) == p and mult(q, q) == q and mult(p, q) == split(0, 0)
y = matrix(lambda i, j: 2 * eye[i][j] - 1)
assert y == split(2, -1)
dual = split(1, -1)
assert mult(dual, dual) == eye and min_margin(dual) > 0
assert inner(y, dual) == 5 and min_margin(y) == 1

# The limiting active rows are the six negative off-diagonal entries.
h = matrix(lambda i, j: eye[i][j] - 1)
limit = split(3, 0)
assert h == split(1, -2) and mult(h, p) == p
assert inner(eye, limit) == inner(h, limit) == 6 and min_margin(limit) == 1

# One exact update with representative positive weights. The proof covers all 0<u<=v.
factor = split(5, 1)
assert min_margin(mult(factor, factor)) == 8
u, v, eta = F(1, 10), F(1, 5), F(1, 4)
force = matrix(lambda i, j: u if i == j else -v)
assert force == split(u + v, u - 2 * v)
step = matrix(lambda i, j: eye[i][j] + eta * force[i][j])
updated = mult(factor, step)
assert mult(updated, updated) == split(25 * (1 + eta * (u + v))**2,
                                      (1 + eta * (u - 2 * v))**2)
print("initial minimum=8, projector and update identities exact=PASS")
print("limit 3P: minimum=1, nuclear=6, active force eigenvalues=1,1,-2")
print("optimum 2P-Q: minimum=1, nuclear=5, dual P-Q eigenvalues=1,1,-1")
