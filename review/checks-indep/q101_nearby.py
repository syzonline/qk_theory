"""Sufficient indicators for the nearby reciprocal-coordinate model in Q101.

From review/checks-indep: python -IB q101_nearby.py --jobs 2 > out/q101_nearby.csv
See ../q101/design.md, ../q101/nearby.md. One row per complete training draw.
"""
from pathlib import Path
from multiprocessing import Pool
import sys
import argparse
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_certify as cert
import q101_sampling as hull
from q101_limits import nested, np, solve


def strengthened(A):
    """True only after checking the full or the specified 35-dimensional hull."""
    try:
        status = hull._certificate(A, True)
        if status == 'full':
            return True
        if status == 'projected':
            col = int(np.flatnonzero((hull.I == 0) & (hull.J == 4))[0])
            M = np.r_[A[:7], A[7:35] + A[35:], A[7 + col:8 + col]]
            return hull._certificate(M, True, sym=True) == 'projected'
    except (ArithmeticError, AssertionError, np.linalg.LinAlgError):
        return False
    return False


def decide(X, C, nuclear):
    try:
        g, w = solve(X, nuclear)
        idx = np.flatnonzero((X @ g - 1 < 1e-5) | (w > 1e-7))
        warm = np.r_[g, idx, w[idx]]
        if np.max(abs(g - cert.I.ravel())) < 1e-3 and cert.common_face(C, warm):
            return 'hull'
        errors, ties, status = cert.check(C, warm, nuclear)
        if status in ('unique', 'rank7') and min(errors, ties) >= 0:
            return 'negative' if errors else ('tie' if ties else 'positive')
    except (cert.Unresolved, ArithmeticError, np.linalg.LinAlgError):
        pass
    return 'unknown'


def trial(seed):
    Xs = nested(seed, 9)
    results = {}
    ok = False
    for k in range(3, 10):
        X = Xs[:, :k].reshape(-1, 64)
        C = np.int64(2 * X)
        if not ok and k >= 6:
            ok = strengthened(hull.from_X(X))
        if k <= 8:
            f = 'hull' if ok else decide(X, C, False)
            results[f'F{k}'] = f
            ok = ok or f == 'hull'
            if k >= 5:
                n = 'hull' if ok else decide(X, C, True)
                results[f'N{k}'] = n
                ok = ok or n == 'hull'
    return (seed, *(results[f'F{k}'] for k in range(3, 9)),
            *(results[f'N{k}'] for k in range(5, 9)), int(ok))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Integer hull checks must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--start', type=int, default=30000)
    parser.add_argument('--n', type=int, default=4096)
    args = parser.parse_args()
    print('seed,F3,F4,F5,F6,F7,F8,N5,N6,N7,N8,H9')
    with Pool(args.jobs) as pool:
        for v in pool.imap(trial, range(args.start, args.start + args.n)):
            print(*v, sep=',', flush=True)
