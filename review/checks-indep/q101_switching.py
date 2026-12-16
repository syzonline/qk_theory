"""Check the externally switched, corank-two example in review/q101/switching.md.

Run from the project root with Python 3.11 or later. Only decimal is used.
The numerical calculation exponentiates each full lifted matrix directly.
"""

from decimal import Decimal as D, getcontext


def identity(n):
    return [[D(i == j) for j in range(n)] for i in range(n)]


def scale(x, matrix):
    return [[x * entry for entry in row] for row in matrix]


def add(left, right):
    return [[x + y for x, y in zip(a, b)] for a, b in zip(left, right)]


def product(left, right):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*right)]
            for row in left]


def error(left, right):
    return max(abs(x - y) for a, b in zip(left, right) for x, y in zip(a, b))


def lift(matrix):
    zeros = [D(0)] * len(matrix)
    return [zeros + row for row in matrix] + [list(col) + zeros for col in zip(*matrix)]


def exponential(matrix):
    result = term = identity(len(matrix))
    for j in range(1, 129):
        term = scale(D(1) / j, product(term, matrix))
        result = add(result, term)
    return result


def period(sequence):
    result = identity(4)
    for matrix in sequence:
        result = product(result, exponential(lift(matrix)))
    return result


def rank_one_average(matrix):
    (c, b), (a, d) = matrix
    result = scale(0, identity(3))
    for s in (-1, 1):
        for t in (-1, 1):
            u = [D(1), D(s), a / c * s + t]
            v = [D(1), c * s, b * s + (d - a * b / c) * t]
            term = [[x * y for y in v] for x in u]
            assert term[0][0] == 1 and term[1][1] == c > 1
            result = add(result, scale(D("0.25"), term))
    return result


def positive_example():
    def generator(s):
        return [[D(s), D(1), D(2), D(0)], [D(1), D(s), D(0), D(2)],
                [D(2), D(0), D(-s), D(1)], [D(0), D(2), D(1), D(-s)]]

    a, b = generator(1), generator(-1)
    commutator = error(product(a, b), product(b, a))
    print(f"positive example max abs commutator = {commutator}")
    assert commutator > 0
    result = product(exponential(a), exponential(b))
    geometric_mean = D(1)
    for row in result:
        assert min(row) > 0
        geometric_mean *= sum(row)
    geometric_mean = geometric_mean.sqrt().sqrt()
    print(f"positive example geometric mean / exp(6) = {geometric_mean / D(6).exp():.12f}")
    assert geometric_mean >= D(6).exp()


def main():
    getcontext().prec = 65
    e4 = D(4).exp()
    sinh = (e4 - 1 / e4) / 2
    cosh = (e4 + 1 / e4) / 2
    p = 1 + sinh ** 2 / 2
    q = cosh * sinh
    t = ((q + p) / (q - p)).ln() / 2
    b = D(12).sqrt()
    i = identity(2)
    r = [[D(0), D(-1)], [D(1), D(0)]]
    z = [[D(1), D(0)], [D(0), D(-1)]]
    x = [[D(0), D(1)], [D(1), D(0)]]
    first = [add(scale(2, i), scale(b, r)), add(scale(2, i), scale(-b, r)), scale(-t, i)]
    second = [add(scale(2, z), scale(-b, x)), scale(-t, z), add(scale(2, z), scale(b, x))]
    combined = [add(a, b) for a, b in zip(first, second)]
    print(f"T = {t:.16f}")
    print(f"minimum C[1,1] = {min(c[0][0] for c in combined):.16f}")
    print(f"feasible alternative nuclear norm = {1 / (2-t):.16f} < 1")
    checks = {
        "cross commutators": max(error(product(lift(a), lift(b)), product(lift(b), lift(a)))
                                 for a in first for b in second),
        "rank-one decompositions": max(error(rank_one_average(c),
                                          [[1, 0, 0]] + [[0] + row for row in c])
                                        for c in combined),
    }
    for name, sequence, sign in [("first", first, -1), ("second", second, -1),
                                 ("combined", combined, 1)]:
        m = period(sequence)
        checks[f"{name} squared monodromy"] = error(product(m, m), scale(sign, identity(4)))
    for name, residual in checks.items():
        print(f"{name} max abs error = {residual:.3E}" if residual else f"{name} max abs error = 0")
        assert residual < D("1e-40")
    positive_example()


if __name__ == "__main__":
    main()
