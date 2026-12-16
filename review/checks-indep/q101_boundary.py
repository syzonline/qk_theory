"""Finite checks of boundary.md §§2–5 and the Gaussian constants in column.md.

Run python3 -IB q101_boundary.py > out/q101_boundary.txt.
Only integer and rational arithmetic. The asymptotic estimates are proved in
the notes. No floating point evaluation of a near-one normal CDF is used.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import ceil, factorial


def constants():
    # e<3, pi<4. Hence 3/A < e^-60 and sqrt(pi/(2*s0)) < A^-3/2.
    A = 3**61
    mu = Q(1, 64*A*A)
    s0 = 8*A**6
    assert Q(3, A) == Q(1, 3**60)
    assert 16*mu*A*A <= Q(1, 2) and 4*4*A**6 <= 2*s0
    nu, beta = mu/16, mu/500
    kappa, h0 = beta/4, ceil(10/beta)
    assert 16*nu <= 2*mu and beta/(2*mu) == Q(1, 1000)
    assert kappa*h0 >= 2 and h0 >= 10
    # The coefficient bounds in the two parts of the moment sum.
    delta = min(kappa/8, nu/8, Q(1, 2*h0))
    assert 2*delta*h0 <= 1 and 4*delta <= nu/2
    assert kappa/2 - 2*delta >= kappa/4
    H = s0 + ceil(120/delta)
    assert delta*(H-s0) >= 120 and -60+4 < -50
    print(f"Boundary constants: A=3^61, s0=8*A^6, fixed C=H+402 has {len(str(H+402))} digits.")
    # B=4: q0=Pr(0<g<B/sqrt(2)) >= 1/2-exp(-4) > 12/25.
    assert sum(Q(4**j, factorial(j)) for j in range(8)) > 50
    q0 = Q(12, 25)
    assert 5*q0**2 > 1 and 9*q0**2 > 2
    print("Gaussian test B=4: positive single-column gap at k=5 and paired gap at k=9.")


def compress(points, j):
    """Move each nonempty coordinate fiber to an initial integer interval."""
    lengths = Counter(x[1-j] for x in points)
    return {(a, b) if j == 0 else (b, a) for b, n in lengths.items() for a in range(n)}


def sumset_size(points):
    return len({(x+u, y+v) for x, y in points for u, v in points})


def doubling():
    # q=5, h=2. Check the stronger bound before discarding low-support terms.
    box = list(product(range(3), repeat=2))
    for mask in range(1 << len(box)):
        original = {x for j, x in enumerate(box) if (mask >> j) & 1}
        E = compress(compress(original, 0), 1)
        assert len(E) == len(original)
        images = [(2*x-i, 2*y-j) for x, y in E
                  for i in range(1+(x != 0)) for j in range(1+(y != 0))]
        assert len(images) == len(set(images))
        assert set(images) <= {(x+u, y+v) for x, y in E for u, v in E}
        assert len(images) <= sumset_size(E) <= sumset_size(original)
    print("Discrete doubling: all 512 subsets of the 3 by 3 box passed.")


def lazy_moment():
    # q=3, L=2, d=3, mu=1/8. Compare concentration moments and kernel sizes.
    rows = list(product(range(3), repeat=3))
    weight = {x: 6**x.count(0) for x in rows}
    assert sum(weight.values()) == 8**3
    rho = {z: Q(sum(weight[x] for x in rows if sum(a*b for a, b in zip(x, z)) % 3 == 0),
                8**3) for z in rows}
    assert all(r == (1+2*Q(5, 8)**(3-z.count(0)))/3 for z, r in rho.items())
    moment = sum(r*r for r in rho.values())
    kernels = 0
    for x, y in product(rows, repeat=2):
        rank = int(any(x+y))
        if any((x[i]*y[j]-y[i]*x[j]) % 3 for i in range(3) for j in range(i)):
            rank = 2
        kernels += weight[x]*weight[y]*3**(3-rank)
    assert moment == Q(kernels, 8**6)
    print(f"Lazy matrix: sum rho(z)^2 = E|ker M| = {moment} over all 729 matrices.")


def forest():
    # q=3, p=2. Vertices 0,2 in B. Vertices 1,3 are identified as the root.
    # Two forests of two edges, with a parallel pair across the forests.
    edges = [(0, 2, 1), (0, 3, -1), (1, 2, 1), (0, 2, 1)]
    forests = [(0, 1), (2, 3)]
    coords = [[l for l in range(4) if l not in (i, j)] for i, j, _ in edges]
    counts = [Counter(), Counter()]
    total = 0
    for marks in product(range(3), repeat=8):
        v = [marks[:4], (0,)*4, marks[4:], (0,)*4]
        labels = [tuple((v[i][l]+t*v[j][l]) % 3 for l in idx)
                  for (i, j, t), idx in zip(edges, coords)]
        for count, (r, s) in zip(counts, forests):
            count[labels[r]+labels[s]] += 1
        # For q=3, |cos(2*pi*w*z/3)| equals 1 if z=0 and 1/2 otherwise.
        total += Q(1, 2**sum(a != 0 for z in labels for a in z))
    for count in counts:
        assert len(count) == 3**4 and set(count.values()) == {3**4}
    upper = 2**4*total/3**8
    holder = 3**4*((1+2*Q(1, 4))/3)**4
    # Enumerate the exact count of nonzero finite-field coefficient choices.
    successes = 0
    for bits in product((-1, 1), repeat=8):
        cols = []
        for r, ((i, j, t), idx) in enumerate(zip(edges, coords)):
            s = {i: 1, j: t, idx[0]: bits[2*r], idx[1]: bits[2*r+1]}
            cols.append([s[a]*s[l] if a in (i, j) else 0
                         for a in (0, 2) for l in range(4) if l != a])
        for weights in product((-1, 1), repeat=4):
            if all(sum(w*x for w, x in zip(weights, c)) % 3 == 0 for c in zip(*cols)):
                successes += 1
    exact = Q(successes, 2**8)
    assert 0 < exact <= upper <= holder
    print("Forest labels: both uniform laws verified over all 6561 assignments.")
    print(f"Expected witness count {exact} <= Fourier bound {upper} <= Holder bound {holder}.")


if __name__ == "__main__":
    constants()
    doubling()
    lazy_moment()
    forest()
