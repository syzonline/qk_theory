"""Exact checks for entropy.md §§1–4. Standard library, no ODE integration."""

from fractions import Fraction as F


def probability(weights):
    return [w / sum(weights) for w in weights]


def distance(p, q):
    return sum(abs(x - y) for x, y in zip(p, q))


def check(n, t):
    # Active four signs in R^3. Split ++ into two exact copies. Append one
    # active but forced-zero row (e1+e3)e1^T and one inactive row 2e1e1^T.
    signs = [(1, 1), (1, 1), (-1, -1), (1, -1), (-1, 1)]
    weights = [F(2, 3), F(4, 3), F(2), F(1, 2), F(1, 2)]
    exp_a, tilt = F(n**5), F(n + 1, n)
    exp_margin = [exp_a * tilt**(2*s + u) * t**(s*u) for s, u in signs]
    exp_margin += [n * exp_a, exp_a**2]
    pi = probability([w / (1 + e) for w, e in zip(weights + [1, 1], exp_margin)])
    p = probability([w / e for w, e in zip(weights + [1], exp_margin)]) + [F(0)]
    q = probability([w / t**(s*u) for w, (s, u) in zip(weights, signs)]) + [F(0)] * 2
    assert pi[1] == 2*pi[0] and p[1] == 2*p[0] and q[1] == 2*q[0]
    for j in range(2):
        assert sum(x*sig[j] for x, sig in zip(q, signs)) == 0
    normal = sum(x*s*u for x, (s, u) in zip(q, signs))
    assert normal == (4 - t*t) / (4 + t*t)
    # Equation (5) at the two vertices, squared to avoid square roots.
    scaled = [x / w for x, w in zip(q, weights)]
    assert scaled[0]*scaled[2] / (scaled[3]*scaled[4]) == t**-4
    tangent = max(abs(sum(x*sig[j] for x, sig in zip(p, signs))) for j in range(2))
    tangent = max(tangent, p[5])
    assert distance(p, q) <= 5*tangent
    assert distance(pi, p) <= F(16, n**4)
    print(f"{n:4} {str(t):>7} {str(normal):>13} {float(tangent):12.4g} "
          f"{float(distance(p,q)):12.4g} {float(distance(pi,p)):12.4g}")


if __name__ == "__main__":
    print("   n    e^z             D      tangent     ||p-q||1    ||pi-p||1")
    for n in (4, 20, 100, 10000):
        for t in (F(2), F(n), F(1, n)):
            check(n, t)
    print("Exact checks passed for finite and escaping costs, duplicate and forced-zero rows.")
