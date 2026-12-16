"""Exact checks for the width proofs. Python standard library, no simulations.

    python -IB q101_width.py > out/q101_width.txt
These finite identities check normalizations, signs and exponent arithmetic.
They do not replace the uniform probability estimates.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import isqrt


def contraction():
    def g(x, d):
        return x - abs(x+d), -x - abs(x-d), max(abs(x), abs(d)), max(abs(x), abs(d))
    for x, d in product((-4, 0, 4), (-2, 2)):
        vals = g(x, d)
        assert sum(vals) == 0
        dx = [z-v for z, v in zip(g(x+1, d), vals)]
        dd = [z-v for z, v in zip(g(x, d+1), vals)]
        assert sum(max(t, 0) for t in dx) <= 2 and max(map(abs, dd)) <= 1

    def atan_bounds(u):
        lower = sum((-1)**i * u**(2*i+1) / (2*i+1) for i in range(4))
        return lower, lower + u**9 / 9
    a, b = atan_bounds(Q(1, 5))
    c, d = atan_bounds(Q(1, 239))
    assert 25 < 8 * (16*a - 4*d) < 8 * (16*b - 4*c) < 26
    print('Contraction: 6 linearity regions. Machin identity gives 25 < 8*pi < 26.')


def data(p):
    n = 2*p
    edges = list(product(range(p), range(p, n)))
    triples = Counter(tuple(sorted((i, j, l))) for i, l in edges for j in range(n) if j not in (i, l))
    assert len(triples) == p*p*(p-1) and set(triples.values()) == {2}
    signs = list(product((-1, 1), repeat=n))
    G = [[(17*i + 5*j + 3*i*j + 2) % 11 - 5 for j in range(n)] for i in range(n)]
    for start in (0, p):
        G[start][start] -= sum(G[i][i] for i in range(start, start+p))

    def flip(s, indices):
        return tuple(-x if t in indices else x for t, x in enumerate(s))
    r = {s: [s[j]*sum(s[l]*G[l][j] for l in range(n)) for j in range(n)] for s in signs}
    mean = 0
    witnesses = violations = 0
    for i, j in edges:
        a, b = G[i][i] + G[j][j], G[i][j] + G[j][i]
        rest = [l for l in range(n) if l not in (i, j)]
        totals = []
        for s in signs:
            y = r[s][i] + r[s][j]
            totals.append(y)
            u = s[i]*s[j]
            assert y == a + u*b + sum(s[i]*s[l]*(G[l][i]+u*G[l][j]) for l in rest)
            orbit = [r[flip(s, J)] for J in ((), (i,), (j,), (i, j))]
            assert sum(v[i]+v[j] for v in orbit) == 4*a
            for t in rest:
                hit = min(v[i]+v[j] for v in orbit) <= 2 and max(v[t] for v in orbit) < 0
                if hit:
                    assert min(v[i]+v[j]+v[t] for v in orbit) < 2
                witnesses += hit
                violations += y + r[s][t] < 2
        assert sum(totals) == a * len(signs)
        assert sum(y*y for y in totals) == len(signs)*(a*a+b*b+sum(G[l][i]**2+G[l][j]**2 for l in rest))
        mean += sum(totals)
    assert mean == 0 and 0 < witnesses <= 4 * violations
    for j in range(n):
        for t in range(n):
            if t == j:
                continue
            influences = sum((r[s][j]<0) != (r[flip(s, (t,))][j]<0) for s in signs)
            assert influences == 2*abs(sum(s[j]*s[t] for s in signs if r[s][j]<0))
    print(f'p={p}: {len(edges)*len(signs)} hard rows, {len(triples)} triple masks. '
          f'Partner-flip count {witnesses} <= 4 x {violations}. All influences exact.')


def harmonic():
    # A 2-by-2 incidence system with 3-4-5 endpoint norms. All edge labels vary.
    edges = [(0, 2), (0, 3), (1, 2), (1, 3)]
    systems = 0
    equality = 0
    for u in product((0, 3, 4, 5), repeat=4):
        r2 = [sum(v*v for e, v in zip(edges, u) if i in e) for i in range(4)]
        r = list(map(isqrt, r2))
        if not any(u) or any(x*x != y for x, y in zip(r, r2)):
            continue
        assert sum(t*t*(Q(1, r[i])+Q(1, r[j])) for (i, j), t in zip(edges, u) if t) == sum(r)
        for h in product((0, 1, 2), repeat=4):
            weighted = sum(Q(r[i]*r[j], r[i]+r[j])*w*w for (i, j), w in zip(edges, h) if r[i]+r[j])
            arithmetic = sum(Q(r[i]+r[j], 4)*w*w for (i, j), w in zip(edges, h))
            local = max(sum(v*v for e, v in zip(edges, h) if i in e) for i in range(4))
            dot = sum(v*w for v, w in zip(u, h))
            assert dot**2 <= sum(r)*weighted <= sum(r)*arithmetic <= Q(local, 4)*sum(r)**2
            equality += 4*dot**2 == local*sum(r)**2 > 0
            systems += 1
    assert equality > 0
    print('Harmonic Cauchy bound:', systems, 'assignments,', equality, 'nonzero equalities.')


def exponents():
    for k in range(1, 27):
        assert (Q(k, 2)**2 > 2*k) == (k > 8)
        assert (Q(k, 2)**2 == 2*k) == (k == 8)
        assert (Q(k, 4) < 2) == (k < 8)
    # critical.md §2. Ignore logs only in comparisons with strictly positive slack.
    rho, R, nu, beta, rank = Q(1, 1000), Q(1, 100), Q(2, 5), Q(2, 100), Q(1, 3)
    sparse, freeze = 2*(nu+R), Q(92, 100)
    common = 1 + sparse - freeze
    assert (sparse, common) == (Q('.82'), Q('.9'))
    variance = 1 + 2*R + freeze
    errors = [2 - R/4, 2 - nu, (variance + 2)/2, 1 + R + (1+common)/2,
              2 - beta, 3 + 2*beta - 3*nu, 1 + R + (1+rank)/2,
              beta + 2*R + 2 - rank/2, Q(3, 2) + R]
    concentration = 2*(2-rho) - 2 - 2*R
    assert max(errors) < 2 - rho and concentration > 1 + sparse
    assert 3 + 3*(Q(1, 20) - nu) < 2  # dense separation after smoothing by polylogs
    print('Paired recovery changes sign at k=8, where the strict separation bound also vanishes.')
    print('Critical comparison: largest error power', max(errors), '<', 2-rho,
          'and concentration power', concentration, '>', 1+sparse)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    contraction()
    data(2)
    data(3)
    harmonic()
    exponents()
