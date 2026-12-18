"""Check the paired 4-cycle construction by exhaustive integer arithmetic.

Run: python cycle_check.py
Requires Python >=3.9 and NumPy. No files or random draws are used.

Each query has two groups of four signs. Within each group the signed
cycle has edge weights +1, +1, +1, -1 on 12, 23, 34, 41 (one-based).
The two masks assigned to a query under laws A and B differ only in the
second chosen vertex. The loss is the mean of pairwise logistic losses.

C is the 4-cycle matrix, D = diag(C,C), S = D/sqrt(2), H = I + (3/5)D.
U0 = [sqrt(H);0], V0 = [0;sqrt(H)] give the common initial score zero.
We check the algebraic identities for all G = m I + z S. No numerical
ODE integration or convergence of a convex solver is needed.
"""

from itertools import combinations, product
from math import gcd

import numpy as np


C = np.array([[0, 1, 0, -1],
              [1, 0, 1,  0],
              [0, 1, 0,  1],
              [-1, 0, 1, 0]], dtype=np.int64)
D = np.kron(np.eye(2, dtype=np.int64), C)
d = D.shape[0]
I = np.eye(d, dtype=np.int64)
T = np.diag([1] * 4 + [-1] * 4)
H5 = 5 * I + 3 * D
QUERIES = np.array(list(product((-1, 1), repeat=d)), dtype=np.int64)
N = len(QUERIES)


def check(condition, message):
    if not condition:
        raise ArithmeticError(message)


def exact_rank(rows):
    """Rank over Q, using integer row operations and unbounded Python ints."""
    pivots = {}
    for row in rows.reshape(len(rows), -1).tolist():
        for k in range(len(row)):
            if not row[k]:
                continue
            if k not in pivots:
                common = gcd(*row[k:])
                pivots[k] = [x // common for x in row[k:]]
                break
            pivot = pivots[k]
            a, b = pivot[0], row[k]
            row[k:] = [a * x - b * y for x, y in zip(row[k:], pivot)]
    return len(pivots)


def cycle_state(x):
    """Return majority sign, minority edge start, group parity."""
    edges = x * np.roll(x, -1) * np.array([1, 1, 1, -1])
    check(abs(edges.sum()) == 2, "cycle frustration")
    majority = int(np.sign(edges.sum()))
    (edge,) = np.flatnonzero(edges != majority)
    return majority, int(edge), int(x.prod())


def vertex(edge, other_parity, incident):
    # Other parity +1 allows one-based 1 and 3. Parity -1 allows 2 and 4.
    allowed = (0, 2) if other_parity == 1 else (1, 3)
    endpoints = (edge, (edge + 1) % 4)
    (chosen,) = [i for i in allowed if (i in endpoints) == incident]
    return chosen


def selected_pair(s, law):
    """Zero-based column indices in the full 8-dimensional vector."""
    alpha, edge_x, parity_x = cycle_state(s[:4])
    beta, edge_y, parity_y = cycle_state(s[4:])
    same = alpha == beta
    i = vertex(edge_x, parity_y, same)
    j = vertex(edge_y, parity_x, same if law == "B" else not same)
    return i, 4 + j


def check_law(law):
    pairs = np.array([selected_pair(s, law) for s in QUERIES])
    # All 16 masks have exactly the same mass. Every nonconstant Walsh
    # monomial through degree three averages to zero within each mask.
    for i, j in product(range(4), range(4, 8)):
        cell = QUERIES[(pairs[:, 0] == i) & (pairs[:, 1] == j)]
        check(len(cell) == 16, (law, "mask mass", i, j))
        for degree in (1, 2, 3):
            for cols in combinations(range(d), degree):
                total = cell[:, cols].prod(axis=1).sum()
                check(total == 0, (law, "moment", i, j, cols))

    mask = I[pairs].sum(axis=1)
    # X2 = 2X, Z8 = 8(X - I/8). All entries are integers.
    X2 = QUERIES[:, :, None] * (QUERIES * mask)[:, None, :]
    Z8 = 4 * X2 - I
    check(np.array_equal(X2.sum(axis=0), (2 * N // d) * I), "E[X]=I/d")
    check(np.all((X2 * T).sum(axis=(1, 2)) == 0), "T invisibility")
    sym2 = X2 + X2.transpose(0, 2, 1)
    ranks = tuple(exact_rank(x) for x in (
        X2, sym2, Z8, Z8 + Z8.transpose(0, 2, 1)))
    expected = (60, 35, 59, 34) if law == "A" else (60, 34, 59, 33)
    check(ranks == expected, (law, "ranks", ranks))

    # W = <D,X>. For G=mI+zS a training margin equals m+zW/sqrt(2).
    twice_W = (D * X2).sum(axis=(1, 2))
    check(np.all(twice_W % 2 == 0), "W must be integral")
    W = twice_W // 2
    train10 = (H5 * X2).sum(axis=(1, 2))
    check(np.array_equal(train10, 10 + 6 * W), "H margins")

    # For logistic h(q)=1/(1+exp(q)), F=E[X h(<G,X>)].
    # B: W=0, so F=h(m)I/d. A: W=+-1, E[WX]=D/(2d).
    # Hence F=(h_++h_-)I/(2d)+(h_+-h_-)S/(2 sqrt(2) d).
    # These identities check closure for all m,z without sampling them.
    if law == "B":
        check(np.all(W == 0), "B must have constant training margin")
    else:
        check(np.all(abs(W) == 1) and W.sum() == 0, "A two strata")
        check(np.array_equal((W[:, None, None] * X2).sum(axis=0),
                             (N // d) * D), "gradient closure")

    hits = {int(t): int(np.count_nonzero(train10 == t))
            for t in np.unique(train10)}
    print(f"{law}: 16 queries per mask, conditional moments 1-3 verified")
    print(f"   ranks (X, sym X, Z, sym Z) = {ranks}")
    print(f"   counts by 10 times H margin = {hits}; gradient closure verified")


def main():
    # H eigenvalues are 1 +- 3 sqrt(2) / 5, both positive.
    check(np.array_equal(D @ D, 2 * I) and 5**2 > 2 * 3**2, "H positive")
    for law in ("A", "B"):
        check_law(law)
    test10 = QUERIES * (QUERIES @ H5)
    wrong = (test10 < 0).sum(axis=0)
    check(np.all(wrong == 64) and np.all(test10 != 0), "H test signs")
    print(f"H test errors: {wrong.sum()}/{test10.size}, no ties.")
    print("At t>0 B's joint flow stays on the H ray. Both direct flows "
          "stay on the I ray. The eventual A result uses the scalar ODE proof.")


if __name__ == "__main__":
    main()
