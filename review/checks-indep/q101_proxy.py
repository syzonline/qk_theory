"""Exact symmetric-traceless penalty path and certified nuclear comparisons.

python -IB q101_proxy.py /tmp/q101/warm > out/q101_proxy.csv
Use q101_limits.py --pilot to get the nuclear warm starts. See ../q101/proxy.md.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import sample, solve, np
import q101_certify as cert
import q101_gap as gap
from flint import arb_mat, fmpz_mat, fmpq_mat

I = np.eye(8, dtype=int)
BASE = np.eye(64, dtype=int)
E = BASE.reshape(-1, 8, 8)
S8 = (4 * (E + E.transpose(0, 2, 1)) - I[None] * E.trace(axis1=1, axis2=2)[:, None, None]).reshape(64, 64)
GRID = (1, 2, 4, 10, 20, 0)
SIGNS = arb_mat(cert.S.tolist())


def quadratic(C, inv_weight):
    """A rational, nonsingular KKT system certifies existence, positivity and uniqueness."""
    denom = max(1, inv_weight)
    H = 8 * denom * BASE - (denom - int(inv_weight > 0)) * S8
    g, mass = solve(C / 2, False, metric=H / (8 * denom))
    slacks = C @ g - 2
    for tol in (2e-6, 2e-7, 1e-8, 2e-5, 1e-4):
        active = slacks < tol
        rows, ids = np.unique(C[active], axis=0, return_inverse=True)
        weights = np.bincount(ids.ravel(), mass[active]) * 4 * denom
        use = cert.basis(rows)
        W = rows[use]
        n = len(W)
        mat = fmpz_mat(np.block([[H, -W.T], [W, np.zeros((n, n), dtype=int)]]).tolist())
        weights[use] = 0
        scale = 2**36
        fixed = np.rint(weights * scale).astype(np.int64)
        cert.need(fixed.min() >= 0 and int(fixed.max()) * len(fixed) < 2**62, 'extra multipliers')
        rhs = fmpz_mat((64 + n), 1, (rows.T @ fixed).tolist() + [2 * scale] * n)
        try:
            column, den = mat.solve(rhs).numer_denom()
        except ZeroDivisionError:
            continue
        v = np.array([int(t) for t in column.entries()], dtype=object)
        den = int(den) * scale
        if den <= 0 or min(v[64:]) <= 0:
            continue
        z = v[:64]
        if min(C @ z) < 2 * den or not all(rows @ z == 2 * den):
            continue
        cert.need(all(H @ (scale * z) == W.T @ (scale * v[64:]) + (rows.T @ fixed).astype(object) * den),
                  'stationarity')
        # Exact solution of a square nonsingular saddle system; see proxy.md.
        G = z.reshape(8, 8)
        cert.need(cert.positive_definite(G + G.T), 'positive symmetric part')
        return arb_mat(fmpq_mat(fmpz_mat(G.tolist())) / den), ((cert.S @ G) * cert.S).ravel()
    raise ArithmeticError(('no quadratic certificate', inv_weight))


def nuclear(C, x):
    _, _, use, _, P, Q, t = gap.enclosed_solution(C, x)
    G = gap.enclose(Q, t * len(use)) * gap.enclose(P, t)
    cert.need(gap.strict_pd(G + G.transpose()), 'nuclear symmetric part')
    return G


def sym0(X):
    return (X + X.transpose()) / 2 - gap.IDENTITY * (X.trace() / 8)


def errors(G):
    gaps = (SIGNS * G).entries()
    cert.need(all(m > 0 or m < 0 for m in gaps), 'indeterminate mixed test')
    return sum((m > 0) != (i > 0) for m, i in zip(gaps, cert.S.ravel()))


def energy(X):
    return sum(z * z for z in X.entries())


def interval(x):
    lo, hi = [int(t.unique_fmpz()) for t in ((x.lower() * 10**6).floor(), (x.upper() * 10**6).ceil())]
    cert.need(0 < lo <= hi <= 10**6 and hi - lo <= 2, 'ratio enclosure')
    return lo, hi


def trial(seed, k, source):
    C = np.int64(2 * sample(seed, k, True))
    G = nuclear(C, source[f'{k}N'])
    path = [quadratic(C, j) for j in GRID]
    F, Z = path[0][0], path[-1][0]
    change = sym0(G - F)
    results = [int((a < 0).sum()) for _, a in path]
    ties = [int((a == 0).sum()) for _, a in path]
    share = energy(change) / energy(G - F)
    dist = (energy(G - Z) / energy(G)).sqrt()
    # Count strictly negative test sets by the signs in the original certificates.
    gt = [m * int(i) for m, i in zip((SIGNS * G).entries(), cert.S.ravel())]
    nerrors, nties = cert.check(C, source[f'{k}N'], True)[:2]
    cert.need(sum(x < 0 for x in gt) == nerrors and sum(x.contains(0) for x in gt) == nties,
              'nuclear sign count')
    fonly = sum(z < 0 and not x < 0 for z, x in zip(path[0][1], gt))
    zonly = sum(z < 0 and not x < 0 for z, x in zip(path[-1][1], gt))
    return (seed, k, *results, *ties, nerrors, nties, fonly, zonly, errors(F + change),
            errors(G - change), *interval(share), *interval(dist))


if __name__ == '__main__':
    columns = ['seed', 'k'] + [f'{kind}_{idx}' for kind in ('e', 't') for idx in GRID]
    print(*columns, 'N_errors', 'N_ties', 'F_only', 'zero_only', 'F_with_N_sym0', 'N_with_F_sym0',
          'share_lo', 'share_hi', 'distance_lo', 'distance_hi', sep=',', flush=True)
    for seed in range(100, 132):
        with np.load(Path(sys.argv[1]) / f'{seed}.npz') as inputs:
            for k in (1, 2, 4):
                print(*trial(seed, k, inputs), sep=',', flush=True)
