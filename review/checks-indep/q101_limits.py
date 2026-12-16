"""Candidate active sets for the Q101 hard-margin problems; certificate code is separate.

Usage from review/checks-indep: python -I q101_limits.py /tmp/q101 --jobs 3
The temporary directory holds warm starts, never accepted as certificates by themselves.
For each of 256 queries take a random prefix of the 225 eligible negatives.
"""
import os
for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[variable] = "1"

import argparse
from multiprocessing import Pool
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import cho_factor, cho_solve

sys.path.insert(0, str(Path(__file__).resolve().parent / "pilot"))
from q9_pilot_check import Z, ELIGIBLE
from q22_gd import pilot_draws, rows

ELIG = np.array(ELIGIBLE)
D = np.eye(8).ravel()
FULL = np.eye(64)
I, J = np.triu_indices(8, 1)


def nested(seed, k):
    """Shape (256, k, 64); only the last two axes will be flattened by the caller."""
    rng = np.random.default_rng(seed)
    a = rng.permuted(np.broadcast_to(np.arange(225), ELIG.shape), axis=1)
    neg = np.take_along_axis(ELIG, a[:, :k], axis=1)
    return (Z[:, None, :, None] * (Z[:, None, None, :] - Z[neg][:, :, None, :])).reshape(256, k, 64)


def sample(seed, k, pilot):
    if pilot:
        return rows(seed, k, pilot_draws(seed, 16)[1])
    return nested(seed, k).reshape(-1, 64)


def curvature(g):
    """Gradient and Hessian of the trace norm at a nonsingular matrix."""
    u, d, v = np.linalg.svd(g.reshape(8, 8))
    cross = (u[:, I].T[:, :, None] * v[J, None, :] - u[:, J].T[:, :, None] * v[I, None, :]).reshape(-1, 64)
    return (u @ v).ravel(), cross.T @ (cross / (d[I] + d[J])[:, None])


def step(v, delta):
    return -1 / min(-1., (delta / v).min())


def solve(X, nuc, tol=1e-10, damping=.997, metric=None):
    """Predictor-corrector using a 64-dimensional Schur complement.

    The smooth Newton model is only a heuristic for finding candidate active sets.
    The subsequent proof does not assume this iteration converges.
    """
    g = D * 1.1
    u = X @ g - 1
    w = np.full(len(X), 4. / len(X))
    for _ in range(55):
        if metric is None:
            grad, hess = curvature(g) if nuc else (g, FULL)
        else:
            grad, hess = metric @ g, metric
        dual = X.T @ w - grad
        gap = u @ w
        if gap < tol and np.linalg.norm(dual) < 1e-7:
            break
        try:
            factor = cho_factor((X.T * (w / u)) @ X + hess + FULL * 1e-8)
        except np.linalg.LinAlgError:
            break

        def direction(corr):
            r = w - corr / u
            dg = cho_solve(factor, dual - X.T @ r)
            du = X @ dg
            return dg, du, -r - (w / u) * du

        dg, du, dw = direction(0.)
        eta = (((u + step(u, du) * du) @ (w + step(w, dw) * dw)) / gap) ** 3
        dg, du, dw = direction(eta * gap / len(X) - du * dw)
        a = step(u, du) * damping
        g += a * dg
        u += a * du
        w += step(w, dw) * damping * dw
    return g, w


def warm(job):
    seed, directory, ks, pilot = job
    result = {}
    samples = None if pilot else nested(seed, max(ks))
    for k in ks:
        X = sample(seed, k, True) if pilot else samples[:, :k].reshape(-1, 64)
        for name in ('F', 'N'):
            g, w = solve(X, name == 'N')
            idx = np.flatnonzero((X @ g - 1 < 1e-5) | (w > 1e-7))
            result[f'{k}{name}'] = np.r_[g, idx, w[idx]]
    np.savez(directory / f'{seed}.npz', **result)
    return seed


def options():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('--start', type=int, default=20000)
    p.add_argument('--n', type=int, default=4096)
    p.add_argument('--pilot', action='store_true', help='use the original 32 datasets and k=1,2,4,16')
    p.add_argument('--ks', type=int, nargs='+', default=list(range(1, 9)))
    p.add_argument('--jobs', type=int, default=1)
    opts = p.parse_args()
    if opts.pilot:
        opts.start, opts.n, opts.ks = 100, 32, [1, 2, 4, 16]
    return opts


def jobs(opts):
    return [(seed, opts.directory, opts.ks, opts.pilot)
            for seed in range(opts.start, opts.start + opts.n)]


if __name__ == '__main__':
    args = options()
    args.directory.mkdir(parents=True, exist_ok=True)
    with Pool(args.jobs) as pool:
        for s in pool.imap(warm, jobs(args)):
            if (s - args.start + 1) % 128 == 0 or s == args.start + args.n - 1:
                print('processed through', s, flush=True)
