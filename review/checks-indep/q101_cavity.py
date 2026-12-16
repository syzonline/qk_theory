"""Exact checks of identities and powers used in ../q101/{cavity,close}.md.

From review/checks-indep:
    /usr/bin/python3 -IB q101_cavity.py > out/q101_cavity.txt
"""
from fractions import Fraction as F
from itertools import product


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def transpose(A):
    return list(zip(*A))


def mul(A, B):
    return [[dot(a, b) for b in transpose(B)] for a in A]


def add(A, B, weight=1):
    return [[a + weight * b for a, b in zip(x, y)] for x, y in zip(A, B)]


def inner(A, B):
    return sum(dot(x, y) for x, y in zip(A, B))


def trace(A):
    return sum(row[i] for i, row in enumerate(A))


def check_powers():
    rho = F(1, 1000)
    xi = F(1, 80000)
    assert 0 < 4 * xi < rho / 2
    # Powers from the sparse and low-rank offsets in (6).
    assert F(1, 2) + F(145, 100) < 2 - rho
    assert 1 + F(1, 6) + F(1, 2) + F(1, 100) < 2 - rho
    # Ordered bounds at t=p^v. Ignore logarithms in this calculation only.
    def scores(v):
        return ((1-v)/4, F(1, 2) - rho/4 - v/2)
    v = 1 - 2*rho/3
    assert max(scores(F(0))) == F(1, 2) - rho/4
    assert max(scores(v)) == rho/6
    assert max(v + 2*a for a in scores(v)) == 1 - rho/3
    assert 1 - rho/2 + max(scores(v)) == 1 - rho/3
    assert 1 - rho/3 < 1 - 2*xi
    assert max(scores(1 - 4*xi)) == xi
    hard = F(1, 2) + xi
    generic_tail = 2*(hard - (F(1, 2)-xi))
    optimal_tail = 2*(hard - max(scores(F(0))))
    assert generic_tail == 4*xi
    assert optimal_tail == 2*xi + rho/2
    print('rho', rho, 'xi', xi, 't0 exponent', v)
    print('Powers in exponential tails, generic', generic_tail,
          'optimal before log loss', optimal_tail)


def check_cube():
    p = 3
    n = 2*p
    D = [[(i+1)*(j+1) % 9 - 5 for j in range(n)] for i in range(n)]
    means = [F(sum(D[i][i] for i in range(k, k+p)), p) for k in (0, p)]
    H = [[a - (means[i//p] if i == j else 0) for j, a in enumerate(row)]
         for i, row in enumerate(D)]
    assert sum(H[i][i] for i in range(p)) == trace(H) == 0
    hard = easy = 0
    for s in product((-1, 1), repeat=n):
        d = [s[j]*dot(s, col) for j, col in enumerate(transpose(D))]
        h = [s[j]*dot(s, col) for j, col in enumerate(transpose(H))]
        for mask in product((0, 1), repeat=n):
            if not (any(mask[:p]) and any(mask[p:])):
                continue
            diff = dot(mask, d) - dot(mask, h)
            if sum(mask) == 2:
                assert diff == F(trace(D), p)
                hard += 1
            else:
                assert diff >= sum(means) + (sum(mask)-2)*min(means)
                easy += 1
    print('Exact projection/offset checks on six bits, hard', hard, 'easy', easy)


def check_insertion():
    # A complete four-row Hadamard design without its constant column.
    V = [[x, y, x*y] for x, y in product((-1, 1), repeat=2)]
    assert mul(V, transpose(V)) == [[4*(i == j)-1 for j in range(4)]
                                     for i in range(4)]
    count = 0
    for b in product(range(-2, 3), repeat=4):
        a = F(sum(b), 4)
        x = [F(dot(col, b), 4) for col in transpose(V)]
        assert all(a + dot(row, x) == v for row, v in zip(V, b))
        assert 4*(a*a + dot(x, x)) == dot(b, b)
        count += 1
    print('Single-column insertion, exact right-hand sides', count)


def check_polar():
    n = 4
    I = [[int(i == j) for j in range(n)] for i in range(n)]
    T = [[(1 if i < 2 else -1) * a for a in row] for i, row in enumerate(I)]
    A = add(I, T, F(1, 5))
    P = add(A, [[int(abs(i-j) == 1) for j in range(n)] for i in range(n)], F(1, 20))
    assert P == [list(r) for r in transpose(P)]
    assert all(2*row[i] - sum(map(abs, row)) >= F(7, 10) for i, row in enumerate(P))
    count = 0
    for r, t in product((F(1, 23), F(-1, 19), F(1, 71)), (F(1, 41), F(-1, 59))):
        Q = I
        for i, j, u in ((0, 1, r), (1, 2, t), (2, 3, -r)):
            R = [row[:] for row in I]
            R[i][i] = R[j][j] = (1-u*u)/(1+u*u)
            R[i][j], R[j][i] = 2*u/(1+u*u), -2*u/(1+u*u)
            Q = mul(R, Q)
        assert mul(transpose(Q), Q) == I
        G = mul(Q, P)
        U = add(Q, I, -1)
        E = add(G, A, -1)
        U2 = mul(transpose(U), U)
        assert 2*inner(E, U) == inner(add(P, A), U2)
        assert inner(E, U) >= F(7, 10)*inner(U, U)
        assert add(add(P, mul(U, A)), mul(U, add(P, A, -1))) == G
        assert mul(transpose(Q), T) != mul(T, Q)
        assert inner(U, T)*2 == -inner(U2, T)
        count += 1
    print('Exact polar identities for noncommuting rational pairs', count)


def check_transfer():
    # Exponents in close.md §4. No floating point comparisons.
    margin, width = F(677, 1000), F(1163, 1000)
    trace_cost, radius = F(841, 1000), F(165, 1000)
    assert trace_cost + radius < width and width - 1 < radius
    exponent = F(1, 2) + (width - 1) - margin
    assert exponent == -F(14, 1000)
    print('Deleted-column exponent', width-1, 'worst relative shift', exponent)

    # Stronger exponents in §5, ignoring fixed logarithmic factors.
    margin, width = F(3, 4), F(9, 8)
    assert F(7, 8) + radius < width and width - 1 < radius
    exponent = F(1, 2) + (width - 1) - margin
    assert exponent == -F(1, 8)
    assert width - 1 - margin == -F(5, 8)
    assert F(1, 2) - margin == -F(1, 4)
    assert 2*margin == F(3, 2)
    assert F(1, 2) - 2*margin == -1 and 1 - 2*margin == -F(1, 2)
    print('Stronger column exponent', width-1, 'relative shift', exponent,
          'relative norm savings', -2*margin)

    # p=4. S pairs consecutive bits within each group. H=S/2 has L(H)=p.
    # G=I+T/4+S/16 is positive definite and has nuclear norm 8.
    p = 4
    n = 2*p
    pairs = [(i, p+(i+step) % p) for i in range(p) for step in (0, 1)]
    signs = list(product((-1, 1), repeat=n))
    diagonal16 = [20]*p + [12]*p
    assert min(diagonal16) > 1 and sum(diagonal16) == 16*n
    assert 9*n < min(diagonal16)**2  # h>=3: sqrt(2p)/16 < t_min/3
    # Hard rows with zero S score. At most eight per query.
    active = []
    dual = [[0]*n for _ in range(n)]
    for i, j in pairs:
        for s in signs:
            if s[i]*s[i^1] + s[j]*s[j^1] != 0:
                continue
            active.append((i, j, s))
            for l in (i, j):
                for r in range(n):
                    dual[r][l] += s[r]*s[l]
    assert dual == [[256*(i == j) for j in range(n)] for i in range(n)]
    assert 2*len(active) == 256*n  # nuclear dual=8, F-squared/2 dual=4

    # For each j clip the deleted matrix by m_j=2 at R*=1/4.
    # D is H with its j-th column zeroed, divided by two. Scores in units 1/4.
    radius = F(1, 4)
    lengths = [F(1, 2)]*n
    assert sum(lengths) == p
    for j in range(n):
        scale = max(1, lengths[j] / radius)
        deleted4 = [int(4*x/scale) if k != j else 0 for k, x in enumerate(lengths)]
        assert max(deleted4) == 4*radius and sum(deleted4) <= 4*p
        assert lengths[j]/scale == min(lengths[j], radius)
        used = [0]*n
        deficit = opposite = 0
        for a, b, s in active:
            scores4 = [x*s[l]*s[l^1] for l, x in enumerate(deleted4)]
            if j not in (a, b):
                assert scores4[a] + scores4[b] == 0
                continue
            l = b if j == a else a
            if used[l] < 8:
                used[l] += 1
                deficit += max(0, -s[j]*s[j^1])
                opposite += abs(scores4[l])
        assert sum(used) == 16 and deficit <= opposite == 16
    # All non-hard constraints are strict, as are their margins at I.
    masks = [m for m in product((0, 1), repeat=n)
             if any(m[:p]) and any(m[p:]) and sum(m) >= 3]
    slack16 = 1000
    for s in signs:
        y = [diagonal16[i] + s[i]*s[i^1] for i in range(n)]
        assert min(y) > 0
        for m in masks:
            margin16 = dot(m, y)
            assert margin16 >= 32+(sum(m)-2)*min(diagonal16)-sum(m) > 32
            assert 16*sum(m) > 32
            slack16 = min(slack16, margin16 - 32)
    print('Eight-bit transfer, active rows', len(active), 'capped stars', n,
          'non-hard masks x queries', len(masks)*len(signs))
    print('Dual I with weight 1/256, least non-hard slack', F(slack16, 16))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    check_powers()
    check_cube()
    check_insertion()
    check_polar()
    check_transfer()
