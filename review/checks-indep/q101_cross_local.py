"""Re-evaluate the polar factor, nuclear sandwich and the exact planar example."""
import json
from pathlib import Path
import subprocess

import numpy as np
from numpy.linalg import norm

I = np.eye(8)


def sym0(X):
    return (X + X.T) / 2 - I * np.trace(X)/8


def archive():
    for ks in ('1-6', '7-16'):
        path = f'ba755de:review/checks-indep/out/q101_solve_k{ks}.jsonl'
        raw = subprocess.check_output(['git', 'show', path], cwd=Path(__file__).resolve().parent)
        yield from map(json.loads, raw.splitlines())


def inspect(G):
    A = (G - G.T) / 2
    P = G - A
    p, V = np.linalg.eigh(P)
    c = p.mean()
    assert p.min() > 0
    K = V @ (2*(V.T @ A @ V) / (p[:, None]+p)) @ V.T
    q = np.sum(K*A) / 2
    U, s, Vt = np.linalg.svd(G)
    N = s.sum()
    extra = N - np.trace(G)
    upper = np.sum(A * np.linalg.solve(P, A))/2
    assert max(0, 1 - norm(K, 2)**2)*q - 1e-12 <= extra <= q+1e-12 <= upper+2e-12
    polar = U @ Vt
    return [p.min()/c, extra/N, norm(sym0(polar)), norm(sym0(polar - K @ K / 2))]


if __name__ == '__main__':
    print('k n min_p/c max_share max_norm_sym0 max_norm_sym0_after_quadratic')
    rows = list(archive())
    for k in sorted(set(r['k'] for r in rows)):
        vals = np.array([inspect(np.array(r['G_N'])) for r in rows if r['k'] == k])
        print(k, len(vals), *(f'{x:.9g}' for x in (vals[:, 0].min(), *vals[:, 1:].max(axis=0))))
    print('t norm_sym0/t^2 norm_sym0_after_quadratic/t^4')
    for t in (.1, .05, .025, .0125):
        G = I.copy()
        G[0, 1], G[1, 0] = t, -t
        _, _, a, b = inspect(G)
        assert abs(a - np.sqrt(1.5)*(1-1/np.sqrt(1+t*t))) < 1e-14
        print(t, f'{a/t**2:.9g}', f'{b/t**4:.9g}')
