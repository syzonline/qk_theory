"""Costs below a rank-seven nuclear optimum, used by q101_single.py.
See ../q101/single.md. Only integer and Arb inequalities enter the proof.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_gap as gap
import q101_gap_extra as extra
from q101_gap import arb, arb_mat, cert


def enclose(A, t):
    return arb_mat([[arb((int(x), -144), (int(t), -144)) for x in row] for row in A])


def rank6_lower(C, warm, tau, num):
    W, lam, M, P, z, t = cert.boundary(C, warm[:64].reshape(8, 8), return_root=True)
    M = enclose(M, t * len(lam))
    P, z = enclose(P, t), enclose(z[:, None], t)
    Y = enclose(W * (lam - t)[:, None], 0)
    # M^T M + zz^T = I. Complete M to the orthogonal polar factor Q.
    s2 = (z.transpose() * z)[0, 0]
    cert.need(0 < s2 < 1, 'gap to unit singular value')
    rho = (1-s2).sqrt()
    weight = (1+rho)/2
    N = (z*z.transpose())/s2
    Q = M*(gap.IDENTITY + N*(1/rho - 1))
    H = P + N*tau
    p = arb(1)/5
    cert.need(gap.strict_pd(H - gap.IDENTITY*p), 'filled singular value')
    F, T = gap.forms(H, Q)
    L = []
    G = (M*P).entries()
    for row in C.tolist():
        slack = sum(a*b for a,b in zip(row, G))-2
        if slack > 0:
            L.append([arb(a)/slack.upper() for a in row])
    g = arb(num)/10000
    c = gap.threshold(g/weight, p, 1, arb.sqrt)
    extra.verify((F*(weight/c)-T*g)*g, Y, arb_mat(L), g, False)
    return gap.decimal_bound(P.trace()+g)
