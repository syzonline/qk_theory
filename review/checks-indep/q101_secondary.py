"""Exact rank-one witness for the secondary-direction test. Standard library only."""

from fractions import Fraction as F
from itertools import product


def measurement(t, w, theta, s):
    a = [(F(w, 4) - 1) / t, 1 + F(w, 4)]
    x = a + [s, s*t]
    y = [-t, 1, 2*s, (w + theta)*s]
    return [[xi*yj for yj in y] for xi in x]


def rank(rows):
    basis = {}
    for row in rows:
        row = list(map(F, row))
        for j, value in enumerate(row):
            if not value:
                continue
            if j not in basis:
                basis[j] = [entry / value for entry in row]
                break
            row[:] = [a - value*b for a, b in zip(row, basis[j])]
    return len(basis)


def candidate(indices, rows):
    data = [rows[index] for index in indices]
    avg = [[sum(F(x[i][j]) for x in data) / len(data) for j in range(4)] for i in range(4)]
    for i, j in product(range(4), repeat=2):
        if i < 2 or j < 2:
            assert avg[i][j] == int(i == j)
    return [row[2:] for row in avg[2:]]


def gram(left, right):
    return [[sum(a*b for a, b in zip(row, col)) for col in zip(*right)] for row in zip(*left)]


def main():
    rows = {key: measurement(*key) for key in product((-3, -1, 1, 3), (-2, 2), (-2, 2), (-1, 1))}
    tangent = []
    for x in rows.values():
        assert x[0][0] + x[1][1] == x[2][2] == 2
        assert x[2][0] + x[3][1] == 0
        tangent.append([x[0][0] - x[1][1], x[0][1], x[1][0]]
                       + [x[i][j] for i, j in product(range(4), repeat=2) if (i < 2) != (j < 2)])
    assert rank(tangent) == 10
    assert candidate(rows, rows) == [[2, 0], [0, 0]]
    print(f"rank-one measurements = {len(rows)}")
    print("normalized margins at diag(1/2,1/2,0,0) and E33/2 = 1 throughout")
    print("nuclear norms = 1 and 1/2; uniform dual matrix = diag(1,1,2,0)")
    print("tangent dimension = 11; exact measurement rank = 10")
    for k in (-1, 1):
        indices = [(t, w, 2, s) for t, w in ((k, 2), (-3*k, -2)) for s in (-1, 1)]
        c = candidate(indices, rows)
        assert c == [[2, 2], [-2*k, 2*k]] and gram(c, c) == [[8, 0], [0, 8]]
        print(f"kappa = {k}: C^T C = 8 I")
    a, b = [candidate((key for key in rows if key[2] == theta), rows) for theta in (-2, 2)]
    defect = gram(a, b)[0][1] - gram(b, a)[0][1]
    assert abs(defect) == 8
    print(f"absolute commutator entry = {abs(defect)}")


if __name__ == "__main__":
    main()
