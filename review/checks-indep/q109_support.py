"""Exact finite checks for Q109 / Q111. From review/checks-indep run
    /usr/bin/python3 -IB q109_support.py > out/q109_support.txt
"""
import csv
from fractions import Fraction
from itertools import product
from math import comb, prod
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from q101_sampling import MASKS, rank_mod, np

S = np.array(list(product((-1, 1), repeat=8)))
I = np.eye(8, dtype=int)


def rows(signs, masks):
    """Integer rows 2X, flattened in row-major order."""
    return (signs[:, :, None]*(signs*masks)[:, None, :]).reshape(-1, 64)


def rank_bounds():
    vectors = np.array(list(product(range(3), repeat=8))[1:])
    max_zero = (MASKS @ vectors.T % 3 == 0).sum(0).max()
    assert max_zero == 113
    # For D=(e1+e5)(e1-e5)^T only the equal-sign half must avoid splitting 1,5.
    d = np.outer(I[0]+I[4], I[0]-I[4])
    ok = (S*(S @ d)) @ MASKS.T == 0
    assert np.array_equal(ok.sum(1), np.where(S[:, 0]==S[:, 4], 113, 225))
    lines = {}
    for r in range(1, 9):
        num = prod((3**8-3**i)**2 for i in range(r))
        den = 2*prod(3**r-3**i for i in range(r))
        lines[r] = num//den
    assert 2*sum(lines.values()) == 3**64-1
    print('rank loss: max zeros mod 3', max_zero, 'rank-r lines', list(lines.values()))
    print('k  lower  upper')
    for k in (1, 2, 114):
        h = Fraction(comb(113,k),comb(225,k))
        upper = sum(n*h**(256-2**(8-r)) for r,n in lines.items())
        assert upper < Fraction(558,10**34)
        print(k, f'{float(h**128):.9g}', f'{float(upper):.9g}')


def face_event():
    # Exclude hard edges {1,j}, j=6,7,8. Force one matching edge per query.
    q = (S[:,:4].prod(1)>0).astype(int) + 2*(S[:,4:].prod(1)>0)
    matching = I[q]+I[q+4]
    assert np.array_equal(rows(S,matching).sum(0), 64*I.ravel())
    keep = ~((MASKS.sum(1)==2) & (MASKS[:,0]==1) & (MASKS[:,4]==0))
    assert keep.sum()==222
    outside = 2*I - np.diag(I[0]) + np.diag(I[4])
    assert (MASKS[keep] @ outside.diagonal()).min() == 4
    print('C0 without C1: 256 forced matching rows, 222 allowed masks, witness diagonal /2',
          outside.diagonal())
    with (HERE/'out/q101_sampling.csv').open() as f:
        trials = list(csv.DictReader(f))
    assert [int(r['seed']) for r in trials] == list(range(10000, 10512))
    assert all(r['before']=='separated' and r['at'] in ('full','projected') for r in trials)
    print('nested samples: C0 before C1 in 0 /',len(trials))
    for alpha in (.05,.01):
        print(f'one-sided {1-alpha:.0%} upper {1-alpha**(1/len(trials)):.10f}')


def witnesses():
    # A = B/45 is the r=1/2 rotation in flat.md. All checks below use integers.
    B = np.diag([15,45,45,45,45,75,45,45])
    B[0,4] = B[4,0] = 20
    B[1,5] = B[5,1] = -20
    assert B.trace()==360 and 15*45>20**2 and 45*75>20**2
    tests = S*(S @ B)
    assert (tests<0).sum()==128 and tests.min()==-5 and not (tests==0).any()
    same = S[:,0]*S[:,4] == S[:,1]*S[:,5]
    z = S[:,2]*S[:,3]*S[:,6]*S[:,7]
    edge = np.array([I[0]+I[5], I[1]+I[4], I[2]+I[6], I[3]+I[7]])
    # Half of the cube: one long mask per query suffices for full rank.
    i = np.arange(128)
    long = 1-I[(i+i//8+i//64)%8]
    fill = rows(S[:128],long)
    assert rank_mod(fill,107)==64
    print('full-rank filler: rank 64 mod 107; test errors I vs A: 0 vs 128, no ties')
    for d in (2,4):
        base = 2*(~same).astype(int)
        masks = edge[base+(z<0)] if d==2 else edge[base]+edge[base+1]
        core = rows(S,masks)
        assert np.all(masks.sum(1)==d) and (masks[:,:4].sum(1)>0).all() and (masks[:,4:].sum(1)>0).all()
        assert np.array_equal(core[:128], core[128:][::-1])
        assert np.array_equal(core[128:].sum(0), 16*d*I.ravel())
        assert np.all(core @ B.ravel() == 45*d)
        assert np.all(fill @ B.ravel() >= 45*d)
        feasible = (MASKS.sum(1)>=d) & (tests @ MASKS.T >= 45*d)
        sizes,counts = np.unique(feasible.sum(1),return_counts=True)
        print('d', d, 'core rank mod 107',rank_mod(core,107),
              'min filler score numerator',min(fill@B.ravel()),'allowed counts',dict(zip(sizes,counts)))
        assert min(sizes) == (201 if d==2 else 67)


if __name__ == '__main__':
    rank_bounds()
    face_event()
    witnesses()
