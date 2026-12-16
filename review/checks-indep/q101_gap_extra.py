"""Tighter low-rank costs for selected pilot datasets. See ../q101/gap.md §6.

From review/checks-indep:
    python -IB q101_gap_extra.py /tmp/q101/warm > out/q101_gap_extra.csv
Only the final integer and Arb inequalities enter the proof.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_gap as gap
from q101_gap import cert, arb, arb_mat, midpoint
import numpy as np


def data(C, warm):
    active, rows, use, x, P, Q, t = gap.enclosed_solution(C, warm)
    p = int(np.linalg.eigvalsh(P.astype(float))[0]*0.999999)
    cert.need(p > 0 and cert.positive_definite(P-(p+8*t)*gap.E), "singular value")
    P, Q = gap.enclose(P, t), gap.enclose(Q, t*len(use))
    x[use] -= t
    cert.need(min(x) >= 0, "dual lower bound")
    Y = gap.enclose(rows*x[:, None], 0)
    G = Q*P
    L = []
    for row in C[~active].tolist():
        slack = sum(a*b for a, b in zip(row, G.entries())) - 2
        cert.need(slack > 0, "strict inactivity")
        L.append([arb(a)/slack.upper() for a in row])
    return P.trace(), *gap.forms(P, Q), arb((p, -49)), Y, arb_mat(L)


def complete(B, P, D, A):
    """Find a positive matrix dominated entrywise by the Schur upper bound."""
    AP = P @ A
    R = P @ D
    C = B + 1 - (R + R.T)/2 - AP @ AP.T
    if C.diagonal().min() <= 0:
        return None
    scale = np.sqrt(np.outer(C.diagonal(), C.diagonal()))
    C /= scale
    if C.min() <= -1:
        return None
    last = curr = C - 1/scale
    for i in range(200):
        U = np.minimum(C, curr + ((i-1)/(i+2))*(curr-last))
        v, q = np.linalg.eigh(U)
        if v[0] > 1e-7:
            a = P.sum(1)
            return 1 + (U-C)*scale - (a[:, None]+a[None, :])/2
        last, curr = curr, U + (q*np.maximum(1e-5-v, 0)) @ q.T
    return None


def joint(B, D, A):
    """Projected search on the full Schur complement when its diagonal is insufficient."""
    r = len(B)
    Zlast = Z = np.maximum(0, B + 1 - np.eye(r))
    scale = np.sqrt(1 + (D*D).sum(1)/r + (A*A).sum(1))
    A = A/scale[:, None]
    D = D/scale[:, None]
    Plast = P = np.zeros((r, len(A)))
    for step in range(400):
        rate = (step-1)/(step+2)
        U = np.maximum(0, P + rate*(P-Plast))
        V = np.maximum(0, Z + rate*(Z-Zlast))
        AP = U @ A
        R = U @ D
        v, q = np.linalg.eigh(B + 1 - (R+R.T)/2 - AP @ AP.T - V)
        if v[0] > 1e-6:
            weights = U/scale
            a = weights.sum(1)
            return weights, 1 - (a[:, None]+a[None, :])/2 - V
        H = (q * np.minimum(0, v-1e-3)) @ q.T
        Plast, P = P, np.maximum(0, U + .003*H @ (D.T + 2*AP @ A.T))
        Zlast, Z = Z, np.maximum(0, V + .003*H)
    raise cert.Unresolved("joint proposal")


def propose(M, Y, L, g, optimize_jointly):
    """Minimize M on Yx=y, then optimize each Schur diagonal on a simplex."""
    Q = np.linalg.qr(Y.T, mode="complete")[0][:, len(Y):]
    V = np.linalg.pinv(Y)
    H = Q.T @ M @ Q
    V -= Q @ np.linalg.solve(H, Q.T @ M @ V)
    B = V.T @ M @ V
    B = (B+B.T)/2
    D = 1 + g*L @ V
    A = (g/2)*L @ Q @ np.linalg.inv(np.linalg.cholesky(H).T)
    if optimize_jointly:
        return joint(B, D, A)
    P = np.zeros((len(B), len(L)))
    index = np.arange(len(B))
    for step in range(60):
        AP = P @ A
        grad = -(D.T + 2*AP @ A.T)
        best = np.argmax(grad, axis=1)
        score = grad[index, best]
        direction = A[best]*(score > 0)[:, None] - AP
        slope = np.maximum(score, 0) - (grad*P).sum(1)
        rate = np.clip(slope/(2*(direction**2).sum(1)+1e-20), 0, 1)
        P *= 1-rate[:, None]
        P[index, best] += rate*(score > 0)
        if step in (0, 1, 5, 10, 25, 59):
            W = complete(B, P, D, A)
            if W is not None:
                return P, W
    raise cert.Unresolved("matrix proposal")


def verify(M, Y, L, g, optimize_jointly):
    P, W = propose(midpoint(M), midpoint(Y), midpoint(L), float(g), optimize_jointly)
    # Dyadic lower rounding, followed by exact budget and positivity tests.
    unit = 2**36
    P = np.floor(P*unit).astype(np.int64).astype(object)
    W = np.floor((W+W.T)*unit/2).astype(np.int64).astype(object)
    a = P.sum(1)
    cert.need(P.min() >= 0 and a.max() <= unit, "inactive budget")
    cert.need(np.array_equal(W, W.T) and
              (2*W + a[:, None] + a[None, :] <= 2*unit).all(), "active budget")
    P, W = arb_mat(P.tolist())/unit, arb_mat(W.tolist())/unit
    cross = Y.transpose()*P*L
    cert.need(gap.strict_pd(M + Y.transpose()*W*Y - (cross+cross.transpose())*(g/2)),
              "quadratic inequality")


def check(seed, k, warm, targets):
    C = np.int64(2*cert.sample(seed, k, True))
    cost, skew, relative, p, Y, L = data(C, warm)
    out = [seed, k, gap.decimal_bound(cost), gap.decimal_bound(cost, True)]
    for m, target in zip((2, 1), targets):
        g = arb(target)/10000
        c = gap.threshold(g, p, m, arb.sqrt)
        verify((skew/c-relative*g)*(g/m), Y, L, g, seed == 127)
        out.append(gap.decimal_bound(cost+g))
    return out


if __name__ == "__main__":
    print("seed,k,nuclear_lower,nuclear_upper,rank6_lower,rank7_lower")
    for seed, k, targets in ((102, 1, (160, 104)), (110, 1, (98, 60)),
                             (127, 1, (96, 63)), (129, 4, (190, 125))):
        with np.load(Path(sys.argv[1])/f"{seed}.npz") as init:
            print(*check(seed, k, init[f"{k}N"], targets), sep=",", flush=True)
