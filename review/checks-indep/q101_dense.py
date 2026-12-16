"""Exact finite combinatorics in review/q101/dense.md. Run with python3 -IB."""

from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product


def hall_cases():
    # A bit mask represents deleted hard edges, in row-major order.
    def edges(rows, cols):
        return sum(1 << (4 * i + j) for i in rows for j in cols)

    vertices = range(4)
    stars = [edges([i], vertices) for i in vertices]
    stars += [edges(vertices, [j]) for j in vertices]
    rectangles = {
        edges(a, b)
        for k in (2, 3)
        for a in combinations(vertices, k)
        for b in combinations(vertices, 5 - k)
    }
    matchings = [sum(1 << (4 * i + j) for i, j in enumerate(p))
                 for p in permutations(vertices)]
    print("hard deletions: h  perfect  star  rectangle")
    for h in range(7):
        counts = [0, 0, 0]
        for chosen in combinations(range(16), h):
            deleted = sum(1 << i for i in chosen)
            has_matching = any(not deleted & m for m in matchings)
            missing_stars = sum(deleted & s == s for s in stars)
            rect = deleted in rectangles
            assert has_matching + missing_stars + rect == 1
            counts[missing_stars + 2 * rect] += 1
        print(h, *counts)


def transport():
    # t = p / 1000 + (sqrt(2) - 1.415) / 6 for the same shift in all positions.
    assert 1414 ** 2 < 2 * 1000 ** 2 < 1415 ** 2
    v = (1700, 874, 1291, 710, 1420, 1420)
    assert sum(v) == 7415
    choices = sorted({
        p for p in permutations(v)
        if all(sum(p[:i]) >= sum(v[:i]) for i in range(1, 6))
    })
    conditions = [s for n in range(4) for s in combinations(range(6), n)]

    def accepts(p, subset):
        total = sum(p[i] for i in subset)
        return (True, total >= 1416, total >= 2001, total <= 4000)[len(subset)]

    verified = 0
    for a, b in combinations_with_replacement(conditions, 2):
        assert any(accepts(p, a) and accepts(p, b) for p in choices)
        verified += 1
    print("template", *v)
    print("prefix-dominating permutations", len(choices))
    print("pairs of requirements including repeats and empty", verified)
    print("m  expected dot product (integer units)")
    for m in range(1, 7):
        total = 0
        for z in product((-1, 1), repeat=m):
            y = sorted(z + (0,) * (6 - m), reverse=True)
            total += sum(a * b for a, b in zip(v, y))
        assert total > 0
        print(m, Fraction(total, 2 ** m))


def protected_column():
    # All decimals in the proof are rational.
    f = Fraction
    t = f(14, 25)
    g = 1 + 7 * t / 8
    a = -81 * t / 25 - 38 * g / 75
    b = -f(9, 5) + 36 * t / 25 + 2 * g / 25
    c = f(2, 5) - 4 * t / 25 - 7 * g / 25
    d = -f(1, 5) + 37 * t / 20
    e = f(3, 5) - 4 * t / 5
    h = -t / 8
    determinant = a * c - b * b / 4
    assert a < 0 and determinant > 0
    maximum = h - (d * d * c + e * e * a - b * d * e) / (4 * determinant)
    assert maximum < -f(1, 800)
    print("protected F: quadratic coefficients", a, b, c, d, e, h)
    print("determinant", determinant, "maximum", maximum)
    # Square 9.5 - 17.016 b > 7.34 sqrt(7(1 - 2b - b^2/3)/8).
    q, r, s = map(f, ("9.5", "17.016", "7.34"))
    u, v, w = r*r + 7*s*s/24, -2*q*r + 7*s*s/4, q*q - 7*s*s/8
    assert q-r/2 > 0 and u > 0 and v*v-4*u*w < 0
    print("squared comparison discriminant", v*v-4*u*w)
    assert maximum + f("0.04")**2/(4*t) < 0


if __name__ == "__main__":
    hall_cases()
    transport()
    protected_column()
