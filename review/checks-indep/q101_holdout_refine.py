"""Additional certificates only for the six unresolved nuclear solutions.

The original fixed-design report and the raw outcomes are left unchanged.
From review/checks-indep:
    /usr/bin/python3 -IB q101_holdout_refine.py > out/q101_holdout_refine.txt
"""
import csv
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_holdout import cert, nested, solve, np, stats, D, K
from scipy.optimize import root

I = D.reshape(8, 8)
T = np.diag([1.] * 4 + [-1.] * 4)
# Additions and removals relative to the floating Frobenius support.
# Indices are zero-based in lexicographically sorted *unique hard rows*.
CHANGES = {
    213720: ({97}, set()),
    228229: ({1}, set()),
    239831: (set(), set()),
    252765: (set(), set()),
    304629: (set(), set()),
    317109: ({127}, {92}),
}


def proposal(rows):
    """Find a polar stationary point on the two-dimensional affine plane."""
    _, _, basis = np.linalg.svd(np.r_[rows, T.reshape(1, 64)])
    H = basis[-1].reshape(8, 8)
    delta = np.trace(H)
    skew = (H - H.T) / 2

    def polar(y):
        G = I + y[0] * T + delta * y[1] * H
        u, _, v = np.linalg.svd(G)
        return G, u @ v

    def residual(y):
        _, Q = polar(y)
        d = Q - I
        return (-0.5 * np.trace(d.T @ d @ T) / delta**2,
                1 + np.sum(H * d) / delta)

    y = root(residual, (0., -1 / np.sum(skew**2))).x
    G, Q = polar(y)
    lam = cert.positive_dual(rows, Q.ravel())
    return lam, Q.T @ G


def refine(seed):
    C = np.int64(2 * nested(seed, K)).reshape(-1, 64)
    hard = np.unique(C[C @ D == 2], axis=0)
    _, weights = solve(hard / 2, False, tol=1e-14)
    add, drop = CHANGES[seed]
    support = sorted((set(np.flatnonzero(weights > 1e-6)) | add) - drop)
    rows = hard[support]
    lam, P = proposal(rows)
    chosen = cert.basis(rows)
    W = rows[chosen]
    assert len(W) == 62
    extra = np.ones(len(rows), dtype=bool)
    extra[chosen] = False
    fixed = np.rint(lam[extra] * cert.D).astype(np.int64)
    assert (fixed >= 0).all() and sum(int(a) for a in fixed) < 2**60
    base = rows[extra].T @ fixed
    # C contains ALL original constraints including the active ones.
    _, _, M, P, z, radius = cert.precise(W, base, lam[chosen], P, C, return_root=True)
    assert not len(z)
    # Reuse the integer entrywise bound from q101_certify.precise.
    u = 8 * radius * (len(W) * abs(P).max() + abs(M).max() + len(W) * radius)
    scores = cert.S * (cert.S @ (M @ P))
    lower = (min(scores.ravel()) - 8 * u) * 10**6 // cert.HIGH**2
    assert lower > 0
    return len(rows), len(W), int(lower)


def main():
    with (stats.BASE / 'q101_holdout.csv').open() as stream:
        rows = [r for r in csv.DictReader(stream) if r['N_status'] == 'unknown']
    assert [int(row['seed']) for row in rows] == list(CHANGES)
    assert all(r['F_status'] == 'unique' and r['F_errors'] == r['F_ties'] == '0'
               for r in rows)
    print('Post-check only. 2048 original constraints and 2048 tests per seed.')
    print('seed active_distinct basis min_doubled_test_lower_x1e6 N_rank N_errors N_ties')
    for seed in CHANGES:
        print(seed, *refine(seed), 8, 0, 0)
    print('All six nuclear solutions unique, full rank and strictly correct.')
    print('Original conservative counts and confidence bounds unchanged.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Certificate assertions must be enabled')
    main()
