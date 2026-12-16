"""Exact primal-dual checks for review/q105/huang.md, with zero rows/columns omitted."""

from fractions import Fraction as F
from math import isqrt


def root(n):
    r = isqrt(n)
    assert r * r == n
    return F(r)


def matmul(a, b):
    cols = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col, strict=True)) for col in cols] for row in a]


def psd_rank(a):
    assert all(list(row) == col for row, col in zip(zip(*a), a))
    rank = 0
    while a:
        p, *x = a[0]
        assert p >= 0
        if not p:
            assert not any(x)
            a = [row[1:] for row in a[1:]]
        else:
            a = [[u - row[0] * y / p for u, y in zip(row[1:], x)] for row in a[1:]]
            rank += 1
    return rank


def check(n, a, b):
    if a <= b:
        rho = root(a) / root(b)
        x, y, z = F(0), 1 / root(a), 1 / root(b)
        cost = root(n) + (n - 1) * (root(a) + root(b))
    else:
        rho, scale = F(1), root(2 * (a + b))
        x, y, z = (a - b) / (a * scale), (a + b) / (a * scale), 2 / scale
        cost = root(n) + (n - 1) * scale
    # x, y, z include the per-column normalizers 1/sqrt(a), 1/sqrt(a), 1/sqrt(b).
    assert x + y * rho == z and y > 0
    t = n * (a + b)
    g, d, target = ([[F(0)] * (t + 2) for _ in range(2 * n)] for _ in range(3))
    for j in range(2 * n):
        for s in range(t):
            p = F(int(j % n == s % n)) - F(1, n)
            g[j][s] = p if j < n or s < n * a else rho * p
            target[j][s] = p * ((x if j < n else y) if s < n * a else (z if j < n else 0))
        for r in range(2):
            g[j][t + r] = F(1 if r == j // n else -1, 2)
            target[j][t + r] = g[j][t + r] / root(n)

    dual_sum = F(0)
    for s in range(t):
        train_subject = s < n * a
        for r in range(2):
            train = train_subject or r == 0
            label = r * n + s % n
            scores = [row[s] + row[t + r] for row in g]
            assert min(scores[label] - w for j, w in enumerate(scores) if j != label) == (
                1 if train else rho)
            if not train:
                continue
            for j in range(2 * n):
                if j == label:
                    continue
                if j // n == r:
                    coef = ((x if r == 0 else y) if train_subject else z) / n
                elif train_subject and j % n == s % n:
                    coef = 1 / (2 * a * root(n))
                else:
                    coef = F(0)
                assert coef >= 0 and (not coef or scores[label] - scores[j] == 1)
                dual_sum += coef
                for column in (s, t + r):
                    d[label][column] += coef
                    d[j][column] -= coef
    assert d == target and dual_sum == cost
    ddt = matmul(d, list(zip(*d)))
    psd_rank([[F(i == j) - q for j, q in enumerate(row)] for i, row in enumerate(ddt)])
    assert matmul(ddt, g) == g
    dtg = matmul(list(zip(*d)), g)
    rank = psd_rank(dtg)
    assert sum(row[i] for i, row in enumerate(dtg)) == cost
    print(f"n={n} a={a} b={b} rank={rank} cost={cost} train_min=1 test_min={rho} exact=PASS")


if __name__ == "__main__":
    for a, b in [(1, 4), (1, 1), (7, 1)]:
        check(4, a, b)
