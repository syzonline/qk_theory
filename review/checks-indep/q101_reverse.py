"""Certify strict reversal for actual flows starting at zero score (canonical stack).

python -IB q101_reverse.py > out/q101_reverse.txt
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_enclose as vf
import q101_gap as gap
import q101_local as local
from q101_path import FREQ, propose, np
from flint import arb, arb_mat, ctx
from fractions import Fraction

ctx.prec = 120


def certify_gap():
    # In local.md the dual coefficients multiply 2X, here called C.
    C, family, w, _ = local.reversed_design()
    r = arb(57).sqrt()
    q0 = local.chart([14, -4, 4, 7, 7, 0, 0])
    q1 = local.chart([0, 0, 0, 1, -1, 2, 2])
    Q = (arb_mat(q0.tolist()) + arb_mat(q1.tolist()) * r) / (2 * r)
    N = arb_mat(local.chart([6, 0, 4, 13, -5, 4, 10]).tolist()) / 13
    P = Q.transpose() * N
    p = arb(1) / 4
    if not gap.strict_pd(P - gap.IDENTITY * p):
        raise ArithmeticError('singular bound')
    u0 = [-165, 165, -68, -4, 102, 38, 46]
    u1 = [33, -7, 24, 6, -10, 8, -4]
    coeff = [(a + b * r) / (26 * r * int(w[family == j].sum()))
             for j, (a, b) in enumerate(zip(u0, u1), 1)]
    rows = [row.ravel().tolist() for row in C]
    mats = [[coeff[t - 1] * int(scale) * x for x in row] for row, t, scale in zip(rows, family, w)]
    Ys = arb_mat(mats)
    A, T = gap.forms(P, Q)
    g = gap.gap_bound(A, T, Ys.transpose() * Ys, p, 2)
    threshold = gap.decimal_bound(P.trace() + g)
    print('Nuclear upper', gap.decimal_bound(P.trace(), True))
    print('Rank <=6 lower', threshold, flush=True)
    return C.reshape(-1, 64) / 2, threshold


def main():
    if not __debug__:
        raise RuntimeError('Static identities require Python assertions')
    local.reversed_risk()
    X, cut = certify_gap()
    W = np.eye(16)
    initial_radius = arb(1) / 10**9
    path = propose(X, W, 11, 1e-11)
    X = arb_mat(X.tolist())
    J = X.transpose()
    state = [arb_mat(v.tolist()) for v in np.hsplit(W, 2)]
    delta = initial_radius
    for i, coeff in enumerate(path):
        state, delta = vf.advance(X, J, coeff, i / FREQ, FREQ, state, delta)
        if not delta < arb(1) / 100:
            raise ArithmeticError(('tube', i, delta))
        if (i + 1) % FREQ == 0:
            bound = vf.cost_bound(state, delta, X, spectral=True)
            if bound and Fraction(bound) < Fraction(cut):
                print('Certified q', (i + 1) // FREQ, 'tube upper', vf.upper(delta), 'cost upper', bound)
                print('All starts within 1e-9 of I_16 (matched G0): joint 0, direct 128.')
                return
    raise ArithmeticError(('tube could not exclude rank 6', bound, cut))


if __name__ == '__main__':
    main()
