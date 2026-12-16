"""Exact finite checks for ridge.md and resolvent.md. Run python3 -IB q101_ridge.py."""
from random import Random

from sympy import Matrix, Rational as F, eye, zeros


p = 4
edges = [(0, 4), (2, 5), (1, 4), (0, 7), (3, 6), (2, 4), (0, 4)]
m = len(edges)
targets = range(2 * p)
coords = [(u, i) for u in targets for i in targets if u != i]
d = len(coords)
rng = Random(1798)
A = zeros(m, d)
for e, (i, j) in enumerate(edges):
    t = rng.choice((-1, 1))
    for u in targets:
        if u != i and u != j:
            a = F(rng.choice((-1, 1)), 2)
            A[e, coords.index((u, i))] = a
            A[e, coords.index((u, j))] = t * a


def signs():
    # The scaling of the linear term in (3) is absorbed in b.
    z = F(1, 9)
    gram = A * A.T + z**2 * eye(m)
    b = Matrix([rng.randrange(1, 10000) for _ in edges])
    codes = set()
    for mask in range(2**m):
        keep = [i for i in range(m) if mask >> i & 1]
        v = zeros(m, 1)
        if keep:
            w = gram.extract(keep, keep).inv() * b.extract(keep, [0])
            for i, wi in zip(keep, w):
                v[i] = wi
        grad = gram * v - b
        assert all(vi * gi == 0 and vi + gi != 0 for vi, gi in zip(v, grad))
        code = tuple(1 if val > 0 else -1 for val in v + grad)
        assert all(si * vi >= 0 and si * gi >= 0 for si, vi, gi in zip(code, v, grad))
        assert code not in codes
        codes.add(code)
    print("Strict KKT supports / distinct orthants incl. empty:", len(codes), "/", 2**m)


def inverses():
    z = F(2, 5)
    R = z * (z**2 * eye(m) + A * A.T).inv()
    Q = R * A / z
    P = (eye(d) - A.T * Q) / z
    assert (z**2 * eye(d) + A.T * A) * P == z * eye(d)
    assert Q == A * P / z
    assert z * P + A.T * Q == eye(d)
    assert A.T * (z * R**2) * A == z**2 * (P - z * P**2)
    assert P.trace() == R.trace() + (d - m) / z
    assert 2 * z * R**2 == R - z * (R / z - 2 * R**2)
    X = eye(d)
    for k, (u, i) in enumerate(coords):
        X[k, k] = (-1)**u
    flip = A * X
    assert flip * flip.T == A * A.T
    assert (z**2 * eye(d) + flip.T * flip) * X * P * X == z * eye(d)
    assert R * flip / z == Q * X
    print("Resolvent, covariance, trace, input-reflection identities OK")

    deleted = []
    for e in range(m):
        cut = A.copy()
        cut.row_del(e)
        Pe = (eye(d) - cut.T * (z**2 * eye(m - 1) + cut * cut.T).inv() * cut) / z
        row = A.row(e)
        assert 1 / R[e, e] == z + (row * Pe * row.T)[0]
        assert Q.row(e) == R[e, e] * row * Pe
        deleted.append(Pe)
    # Equation (11) checks the orientation of the partial trace map L_ij.
    for i in targets:
        E = [e for e, pair in enumerate(edges) if i in pair]
        for j in targets:
            pairs = [(coords.index((u, i)), coords.index((u, j)))
                     for u in targets if u != i and u != j]
            trace = sum(P[k, l] for k, l in pairs)
            rhs = 0
            for e in E:
                AP = A.row(e) * deleted[e]
                rhs += R[e, e] * sum(AP[l] * A[e, k] for k, l in pairs)
            assert (2 * p - 1) * int(i == j) - z * trace == rhs

        cut = A.extract([e for e in range(m) if e not in E], range(d))
        P0 = eye(d) - cut.T * (z**2 * eye(cut.rows) + cut * cut.T).inv() * cut
        star = A.extract(E, range(d))
        inner = (z**2 * eye(len(E)) + star * P0 * star.T).inv()
        assert z * inner == R.extract(E, E)
        assert P0 - P0 * star.T * inner * star * P0 == z * P
        J = [k for k, (_, j) in enumerate(coords) if j == i]
        C = star.extract(range(len(E)), J)
        rest = star * P0 * star.T - C * C.T
        reduced = (z * eye(len(E)) + rest / z).inv()
        assert P.extract(J, J) == (z * eye(len(J)) + C.T * reduced * C).inv()
    print("Single-row removals, partial traces, star and target Schur complements OK")


def gains():
    rho = F(1, 1000)
    xi = F(1, 80000)
    # Power gains after truncating small |v|, filtering and splitting large columns.
    small, beta, tau = rho / 3, rho / 8, rho / 12
    l1 = min(rho / 2 - small, small / 2)
    assert l1 == rho / 6
    gains = (l1 - beta, tau / 5, beta / 2 - tau / 2)
    assert gains == (rho / 24, rho / 60, rho / 48)
    assert min(*gains, rho / 4) > xi
    print("Powers saved on three terms:", *gains)
    print("Margin exponent:", F(1, 2) + xi, "exceptional column exponent:", 1 - 11 * xi / 10)


if __name__ == "__main__":
    signs()
    inverses()
    gains()
