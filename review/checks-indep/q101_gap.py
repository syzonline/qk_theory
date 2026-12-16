"""Rigorous low-rank nuclear costs for the 96 original pilot datasets.

Run from review/checks-indep with Python and python-flint, NumPy, SciPy:
    python -IB q101_gap.py /tmp/q101/warm > out/q101_gap.csv
Warm starts come from q101_limits.py --pilot. All accepted inequalities use
integers or Arb intervals. See ../q101/gap.md for the matrix inequality.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_certify as cert
from q101_limits import sample
import numpy as np
from flint import arb, arb_mat, ctx


ctx.prec = 120
UNIT = 10**12
N = 8
E = np.eye(N, dtype=int)
IDENTITY = arb_mat(E.tolist())
BASIS = np.eye(N*N, dtype=int).reshape(-1, N, N)
SYM = arb_mat(((BASIS + BASIS.transpose(0, 2, 1)).reshape(64, 64)).tolist()) / 2
SKEW = arb_mat(((BASIS - BASIS.transpose(0, 2, 1)).reshape(64, 64)).tolist()) / 2


def enclose(array, radius):
    return arb_mat([[arb((int(x), -49), (int(radius), -49)) for x in row] for row in array])


def enclosed_solution(C, warm, tol=2e-5):
    """Same certified root as q101_certify.verify, retaining the active rows and radius."""
    g = warm[:64].reshape(N, N)
    idx, mass = np.split(warm[64:], 2)
    weights = np.zeros(len(C))
    weights[idx.astype(int)] = mass / 2
    active = C @ g.ravel() - 2 < tol
    rows, rev = np.unique(C[active], axis=0, return_inverse=True)
    v = np.bincount(rev.ravel(), weights[active])
    use = cert.basis(rows)
    W = rows[use]
    fixed = cert.quantize(v, 8)
    fixed[use] = 0
    cert.need(min(fixed) >= 0 and int(max(fixed))*len(rows) < 2**60, "fixed dual")
    base = rows.T @ fixed
    _, s, b = np.linalg.svd(g)
    x, P, inv = cert.candidate(W, base / cert.D, v[use], (b.T * s) @ b)
    cert.certificate(W, base, x, P, inv, C[~active])
    x = cert.quantize(x, 8)
    P = cert.quantize((P + P.T) / 2, 8)
    y = np.r_[x, cert.pack(P)].astype(object)
    h, J, Q, P, _ = cert.equations(W, base.astype(object), y, cert.D)
    t = int(cert.radius(J, h, inv, True))
    # Each unknown changes by at most t/2^49; the polar matrix is linear in x.
    fixed[use] = x
    return active, rows, use, fixed, P, Q, t


def optimum(C, warm, tol=2e-5):
    _, rows, use, multiplier, P, Q, t = enclosed_solution(C, warm, tol)
    p = int(np.linalg.eigvalsh(P.astype(float))[0] * 0.999999)
    cert.need(p > 0 and cert.positive_definite(P - (p+N*t)*E), "singular value")
    multiplier[use] -= t
    cert.need(min(multiplier) >= 0, "dual lower bound")
    weighted = enclose(rows * multiplier[:, None], 0)
    return (enclose(P, t), enclose(Q, t * len(use)), arb((p, -49)),
            weighted.transpose() * weighted)


def kron(A, B):
    return arb_mat([[A[i, j] * B[k, l] for j in range(N) for l in range(N)]
                    for i in range(N) for k in range(N)])


def forms(P, Q):
    """Skew Sylvester energy and symmetric relative error, in row-major order."""
    rotation = kron(Q.transpose(), IDENTITY)
    sk = SKEW * rotation
    sy = SYM * rotation
    pinv = P.inv()
    skew = sk.transpose() * (kron(P, IDENTITY) + kron(IDENTITY, P)).solve(sk)
    relative = sy.transpose() * kron(pinv, pinv) * sy
    return skew, relative


def midpoint(A):
    return np.array(A.mid().tolist(), dtype=float)


def strict_pd(A):
    """Congruence with a floating preconditioner; certify by interval diagonal dominance."""
    L = np.linalg.cholesky(midpoint(A))
    R = arb_mat(np.linalg.inv(L).tolist())
    M = R * A * R.transpose()
    return all(row[i] > sum(abs(v) for j, v in enumerate(row) if j != i)
               for i, row in enumerate(M.tolist()))


def threshold(gap, p, m, root):
    b = 1 + gap/p
    return (b + root(b*b + m)) / (2*m)


def gap_bound(skew, relative, weighted, p, m):
    """Propose a gap by bisection, then prove the corresponding strict quadratic inequality."""
    A, T, R = map(midpoint, (skew, relative, weighted))
    low, high = 0., 1.
    for _ in range(28):
        g = (low+high)/2
        c = threshold(g, float(p), m, np.sqrt)
        try:
            np.linalg.cholesky(A/c + (m/g)*R - g*T)
            low = g
        except np.linalg.LinAlgError:
            high = g
    for inset in (1e-5, 1e-4, 1e-3, 1e-2):
        g = arb(int(low*(1-inset)*UNIT)) / UNIT
        c = threshold(g, p, m, arb.sqrt)
        if g > 0 and strict_pd(skew/c + weighted*(m/g) - relative*g):
            return g
    raise cert.Unresolved("rank gap")


def decimal_bound(x, upper=False):
    bound = x.upper() if upper else x.lower()
    integer = int((bound*UNIT).ceil().unique_fmpz() if upper else
                  (bound*UNIT).floor().unique_fmpz())
    return f"{integer//UNIT}.{integer%UNIT:012d}"


def check(seed, k, warm):
    C = np.int64(2 * sample(seed, k, True))
    P, Q, p, weighted = optimum(C, warm)
    cost = P.trace()
    A, T = forms(P, Q)
    gaps = [gap_bound(A, T, weighted, p, m) for m in (2, 1)]
    return (seed, k, decimal_bound(cost), decimal_bound(cost, True),
            *(decimal_bound(cost + gap) for gap in gaps))


if __name__ == "__main__":
    print("seed,k,nuclear_lower,nuclear_upper,rank6_lower,rank7_lower", flush=True)
    for seed in range(100, 132):
        with np.load(Path(sys.argv[1]) / f"{seed}.npz") as init:
            for k in (1, 2, 4):
                print(*check(seed, k, init[f"{k}N"]), sep=",", flush=True)
