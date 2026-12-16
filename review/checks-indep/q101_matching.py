"""Exact checks for the paired-flow theorem and the four-edge counterexample.

Python 3.10 or later, standard library only.
    python -IB q101_matching.py > out/q101_matching.txt
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import lcm


def rotation():
    count = 0
    for a, b, u, v in product(range(3), range(3), range(-2, 3), range(-2, 3)):
        for n in range(-4, 5):
            t = Q(n, 5)
            c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
            # M has rows (a,u), (v,b).  O is the rotation of angle theta.
            MO = [[a*c+u*s, -a*s+u*c], [v*c+b*s, -v*s+b*c]]
            angle_dot = MO[0][1] - MO[1][0]
            log_volume_dot = MO[0][0]+MO[1][1] - s*angle_dot/c
            assert log_volume_dot == (a+b)/c >= a+b
            count += 1
    print('Paired area identity and inequality:', count, 'rational rotations and blocks.')


def columns(p, signs):
    # Coefficients use units of log(2), making every conditional odds ratio rational.
    for j in range(p):
        z = signs[j]*(2*signs[p+j]) + signs[(j+1)%p]*signs[p+j]
        odds = Q(2)**z
        yield (odds-1)/(odds+1)


def marginals(p):
    d = 2*p
    full = (1 << p)-1
    # Store the sole key index and (p-1) times the mask coefficient.
    masks = {}
    for j in range(p):
        bit = 1 << j
        for a in range(1, full+1):
            val = {1: p-1, 2: -2}.get(a.bit_count(), 0)
            if val:
                for A, B in ((a, bit), (full-a, bit | (1 << ((j+1) % p)))):
                    m = A | (B << p)
                    assert A and m not in masks
                    masks[m] = j, val
    all_masks = [a | (b << p) for a, b in product(range(1, full+1), repeat=2)]
    all_s = [tuple(1 - 2*((k >> i) & 1) for i in range(d)) for k in range(1 << d)]
    gs = [tuple(columns(p, s)) for s in all_s]
    common = lcm(*(v.denominator for g in gs for v in g))
    delta = [{m: int(g[j]*common)*f for m, (j, f) in masks.items()} for g in gs]
    keys = Counter()
    for s, row in enumerate(delta):
        assert sum(row.values()) == 0
        assert all(sum(x for m, x in row.items() if (m >> i) & 1) == 0 for i in range(d))
        for m in all_masks:
            x = row.get(m, 0)
            assert common*(p-1)+x > 0
            keys[s ^ m] += x
            assert delta[s ^ full].get(m, 0) == -x  # fixes within-block statistics
            assert delta[s ^ ((1 << d)-1)].get(m, 0) == x  # global sign reversal
    assert all(x == 0 for x in keys.values())
    print(f'p={p}: {len(all_s)*len(all_masks)} weighted comparisons. Both marginals, '
          'conditional mask means, group and global symmetries exact.')


def hard(p):
    d = 2*p
    for s in product((-1, 1), repeat=d):
        for i, j in product(range(p), range(p, d)):
            yield s, i, j, {(r, c): s[r]*s[c] for r in range(d) for c in (i, j)}


def curvature(p):
    gram = Counter()
    n = p*p*4**p
    for _, _, _, x in hard(p):
        for a, u in x.items():
            for b, v in x.items():
                gram[a, b] += u*v
    for i, j, l, h in product(range(2*p), repeat=4):
        # Check full operator before projecting away I,T.
        want = Q(i == l and j == h)
        if (j < p) != (h < p) and ((i == j and l == h) or (i == h and j == l)):
            want += Q(1, p)
        assert Q(p*gram[(i, j), (l, h)], n) == want
    print(f'p={p}: {n} hard rows. min curvature {Q(p-1, 4*p)}, '
          f'single edge coefficient {Q(p, p+1)}.')


def four_edges():
    p, n = 4, 4096
    coords = [(u, 4) for u in range(4)] + [(4, u) for u in range(4)]
    raw, linear, gram = [], Counter(), Counter()
    for s, i, j, x in hard(p):
        # Second-order coefficient of sech(z_j) - <X,D2> in unnormalized weights.
        # D2 equals -1/8 on (1,2),(2,1) and -(norm^2-3/4)/4 at each B diagonal.
        dot, norm2 = {4: (s[0], 1), 5: (s[0]+s[1], 2)}.get(j, (0, 0))
        D2_score = -Q(x.get((0, 1), 0)+x.get((1, 0), 0), 16) - (norm2-Q(3, 4))/8
        raw.append((-Q(dot*dot, 8)-D2_score, x))
    mean = sum(y for y, _ in raw)/len(raw)
    assert len(raw) == n and mean == -Q(3, 32)
    for y, x in raw:
        z = 32*(y-mean)
        assert z.denominator == 1
        z = int(z)
        for a, u in x.items():
            linear[a] += z*u
        for a, b in product(coords, repeat=2):
            gram[a, b] += z*x.get(a, 0)*x.get(b, 0)
    assert all(x == 0 for x in linear.values())  # all 64 equilibrium equations
    # First-order solution = (4/5)e_1 in both directions.
    mult = [sum(Q(p*gram[a, coords[b]], 32*n)*Q(4, 5) for b in (0, 4)) for a in coords]
    assert mult == [0, Q(3, 80), 0, 0, 0, Q(1, 80), 0, 0]
    for strength, expected in ((Q(1, 40), (-Q(1, 60), Q(1, 60))),
                               (Q(0), (-Q(11, 300), -Q(1, 300)))):
        u, v = strength-mult[1], strength-mult[5]
        f, r = (u-v/p)/(1-Q(1, p*p)), (v-u/p)/(1-Q(1, p*p))
        assert (f, r) == expected
        print('C25 cubic coefficient', strength, 'gives D25, D52 cubic coefficients', f, r)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    rotation()
    for p in (2, 3, 4):
        if p >= 3:
            marginals(p)
        curvature(p)
    four_edges()
