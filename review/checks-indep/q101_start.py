"""Small-initialization early signs on 128 fixed samples; certify singular gap via Arb.

    python -IB q101_start.py > out/q101_start.txt
"""
from collections import Counter
import csv
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_enclose import A, Mat, OUT, frob, np
from q101_gap import strict_pd
from q101_aggregate import VARIANTS, SEEDS, read
from q101_bias import outward
from flint import ctx

ctx.prec = 120
SIGNS = Mat([list(s) for s in product((-1, 1), repeat=8)])
ID = Mat(np.eye(16, dtype=int).tolist())
TINY = A(1)/10**8


def singular_pair(C):
    # Numpy is used only to propose two vectors and a separating threshold.
    n = len(C)
    raw = C.astype(np.int64).sum(0).reshape(8, 8)
    u, lam, v = np.linalg.svd(raw/(4*n))
    M = Mat(raw.tolist())/(4*n)
    zero = np.zeros_like(raw)
    J = Mat(np.block([[zero, raw], [raw.T, zero]]).tolist())/(4*n)
    assert M.trace()/8 > A(12)/100 and M.trace()/8 < A(14)/100

    def approximate(t):
        x = Mat(np.r_[u[:, t], v[t, :]][:, None].tolist())
        y = J*x
        r = (x.transpose()*y)[0, 0]/frob(x)**2
        err = frob(y-r*x)/frob(x)
        return x, r, err

    q, r, err = approximate(0)
    _, r2, err2 = approximate(1)
    b = A(float(lam[1]+1e-10))
    assert r > b > r2+err2 and r > A(1)/10
    assert strict_pd(b*ID-J+r*(q*q.transpose()))
    assert r-err > b
    # Nearest eigenvalue to r is top. The interval at r2 lies entirely below it.
    lo, hi = 1-b/r, 1-(r2-err2)/(r+err)
    assert lo > A(36)/100000 and hi-lo < TINY
    # True top eigenvector scaled to norm sqrt(2), with compatible sign.
    diff = abs(frob(q)-A(2).sqrt()) + 2*err/(r-b)
    assert diff < TINY
    return M, q, lo, hi


def trial(C, states):
    M, x, lo, hi = singular_pair(C)
    u, v = [Mat(8, 1, [A(t,TINY) for t in x.entries()[i:i+8]]) for i in (0, 8)]
    angle = (u.transpose()*v)[0, 0]
    assert angle > A(98)/100
    init = []
    for state in states:
        W = Mat(state.tolist())
        assert frob(W)+A(1)/10**9 < 2
        norm = frob(W*Mat(16, 1, u.entries()+v.entries()))-A(2).sqrt()/10**9
        assert norm > A(34)/100
        init.append(norm.lower())
    joint = (SIGNS*u)*v.transpose()
    direct = SIGNS*M
    margins_j = [a*b for a, b in zip(SIGNS.entries(), joint.entries())]
    margins_d = [a*b for a, b in zip(SIGNS.entries(), direct.entries())]
    small = min(abs(t).lower() for t in margins_j)
    large = min(t.lower() for t in margins_d)
    assert small > A(1)/10**6 and large > A(48)/1000
    bad = sum(t < 0 for t in margins_j)
    assert bad >= 744
    return [outward(z, lower) for z, lower in (
        (lo, True), (hi, False), (angle, True), (min(init), True),
        (small, True), (large, True))] + [bad, 0]


def main():
    with np.load(OUT/'q101_inputs.npz') as inputs, (OUT/'q101_start.csv').open('w') as f:
        out = csv.writer(f, lineterminator='\n')
        out.writerow(('seed', 'k', 'gap_lo', 'gap_hi', 'angle_lo', 'projection_lo',
                      'min_abs_joint_lo', 'min_direct_lo', 'joint_errors', 'direct_errors'))
        for k in (1, 2, 4, 16):
            for i, seed in enumerate(SEEDS):
                out.writerow((seed, k, *trial(inputs['C'+str(k)][i], [inputs[v][i] for v in VARIANTS])))
    table = read('start', (1, 2, 4, 16))
    print('k min_gap_lo max_gap_hi min_angle_lo min_projection_lo min_abs_uv_margin_lo '
          'min_direct_margin_lo joint_errors min max direct_errors')
    for k in (1, 2, 4, 16):
        rows = [table[s, k] for s in SEEDS]
        errors = [int(r['joint_errors']) for r in rows]
        keys = ('gap_lo', 'gap_hi', 'angle_lo', 'projection_lo', 'min_abs_joint_lo', 'min_direct_lo')
        vals = [(max if key=='gap_hi' else min)((r[key] for r in rows), key=Q) for key in keys]
        print(k, *vals, sum(errors), min(errors), max(errors), sum(int(r['direct_errors']) for r in rows))
    # For all 2^8 sign tests the optimal choice of the query sign for a rank-one
    # score makes exactly this many bit errors. This also handles ties in the vote.
    print('Rank-one lower bound without zero test margins:',
          sum((8-abs(sum(s)))//2 for s in product((-1, 1), repeat=8)))
    # Uniform random nonempty four-bit mask, conditional per-query covariance.
    masks = list(product((0, 1), repeat=4))[1:]
    cov = Counter()
    for i, j in product(range(4), repeat=2):
        z = sum((15*m[i]-8)*(15*m[j]-8) for m in masks)//15
        assert z == (56 if i==j else -4)
        cov[z] += 1
    print('Within-group mask covariance times 225:', dict(cov), 'minimum eigenvalue 44.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    main()
