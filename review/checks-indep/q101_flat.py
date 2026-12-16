"""Exact checks of the training-invisible symmetric perturbations in flat.md.

Python 3.10 or later, standard library only.
    python3 -IB q101_flat.py > out/q101_flat.txt
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb


def mean_check(acc, n, d):
    # acc is the sum of 2X. Each selected column is counted once per row.
    assert all(d*acc[i,j] == 2*n*(i == j) for i in range(d) for j in range(d))


def rotation():
    # Diagonal and cross entries in units of 1/[9(1+r^2)].
    # Check equality of the training polynomials over the entire interval.
    diag = [(1,0,11), (7,0,17), (9,0,9), (9,0,9),
            (11,0,1), (17,0,7), (9,0,9), (9,0,9)]
    for k in (1, 2):
        acc, tests = Counter(), []
        for s in product((-1, 1), repeat=8):
            u, v, z = s[0]*s[4], s[1]*s[5], s[2]*s[3]*s[6]*s[7]
            edges = [(0,5),(1,4)] if u == v else [(2,6),(3,7)]
            cross = [10*u,-10*v,0,0,10*u,-10*v,0,0]
            w = [(a,b+x,c) for (a,b,c),x in zip(diag, cross)]
            tests.extend(w)
            for i,j in (edges if k == 2 else [edges[z < 0]]):
                assert 0 <= i < 4 <= j < 8
                assert tuple(a+b for a,b in zip(w[i], w[j])) == (18,0,18)
                for col in (i,j):
                    for h in range(8):
                        acc[h,col] += s[h]*s[col]
        mean_check(acc, 256*k, 8)
        print(f'k={k}: mean X=I/8 and all {256*k} margins identically 1.')
        for x,y,expected in ((0,1,0), (1,2,128), (1,1,0), (2,1,128)):
            z = [a*y*y+b*x*y+c*x*x for a,b,c in tests]
            bad = Counter(i%8+1 for i,v in enumerate(z) if v < 0)
            assert len(z) == 2048 and 0 not in z and sum(bad.values()) == expected
            print(f'  r={Fraction(x,y)}, strict by bit={dict(bad)}, '
                  f'min double margin={Fraction(min(z),9*(x*x+y*y))}.')


def bins(m):
    # Endpoint signs give pairs of vectors (u,v) that are uniform on the cube.
    # Start with mutually opposite pairs of equal-sum vectors for bin 0.
    cube = list(product((-1,1), repeat=2*m))
    size = len(cube)//(2*m)
    first = [w for w in cube if w[0] < 0 and sum(w[:m]) == sum(w[m:])]
    assert len(first) == comb(2*m,m)//2 and 2*len(first) >= size and not size%2
    a = {x:0 for w in first[:size//2] for x in (w,tuple(-t for t in w))}
    rest = [w for w in cube if w not in a]
    a.update({w:1+i//size for i,w in enumerate(rest)})
    assert Counter(a.values()) == {i:size for i in range(2*m)}
    return a


def stars(m):
    p = 4*m
    d = 2*p
    labels = 2*m
    assert 4*(labels.bit_length()-1) <= 2*(3*m-1)
    # All first and distinct second moments vanish in each idle quartet
    # conditional on its product. Different quartets are independent.
    for bit in (-1,1):
        quads = [s for s in product((-1,1), repeat=4) if s[0]*s[1]*s[2]*s[3]==bit]
        assert len(quads) == 8 and all(sum(s[i] for s in quads)==0 for i in range(4))
        assert all(sum(s[i]*s[j] for s in quads)==0 for i in range(4) for j in range(i))
    parts = bins(m)
    active = (*range(m+1),*range(p,p+m+1))
    acc, n, bad, bad_query = Counter(), 0, 0, 0
    for x in product((-1,1),repeat=2*m+2):
        s = dict(zip(active,x))
        u = tuple(s[0]*s[p+i] for i in range(1,m+1))
        v = tuple(s[p]*s[i] for i in range(1,m+1))
        j = parts[u+v]
        # These are s_l s^T H_l, before multiplying by (1+1/m)/m.
        h = {0:sum(u), p:-sum(v)}
        for i in range(1,m+1):
            h[i], h[p+i] = -v[i-1], u[i-1]
        vals = [m*m+(m+1)*t for t in h.values()]
        assert 0 not in vals
        count = sum(t<0 for t in vals)
        bad += count
        bad_query += (count > 0)
        for label in range(1,labels+1):
            if label <= m:
                i = label if u[label-1] == v[label-1] else m+label
            else:
                i = 0 if j == 0 else 2*m+j
            assert 0 <= i < p and h.get(i,0)+h.get(p+i,0) == 0
            for col in (i,p+i):
                if col in s:
                    for t in active:
                        acc[t,col] += s[t]*s[col]
                else:
                    acc[col,col] += 1
            n += 1
    mean_check(acc,n,d)
    err = Fraction(bad,2**len(active)*d)
    anyerr = Fraction(bad_query,2**len(active))
    assert err == Fraction(2,2**m*d)
    assert anyerr == Fraction(2,2**m)-Fraction(1,2**(2*m))
    print(f'm={m}, d={d}: {n} conditional cells, mean X=I/{d}, identical '
          f'training margins, per-test risk {err}, per-query risk {anyerr}.')


if __name__ == '__main__':
    rotation()
    stars(4)
