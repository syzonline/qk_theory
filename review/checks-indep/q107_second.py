"""Replay the balanced Mac comparison in progress time, with the Gram terms.

Run in review/checks-indep with OPENBLAS_NUM_THREADS=1, see second-order.md.
Mac inputs are scalar summaries. Reconstruct the rows and integrate G itself.
"""
import json
from pathlib import Path
import subprocess
import sys

import numpy as np
from numpy.linalg import norm, solve
from scipy.integrate import solve_ivp
from scipy.linalg import null_space
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / 'pilot'))
from q22_gd import init

I = np.eye(8)
T = np.diag([1.] * 4 + [-1.] * 4)
W = null_space(np.array([I.ravel(), T.ravel()]))


def sym(Y):
    return (Y + Y.T) / 2


def proj(Y):
    return Y - np.trace(Y) / 8 * I - np.sum(T*Y) / 8 * T


def model(X):
    """Return Y*, a closure computing (e1, e2, truncated e2), inradius, min curvature."""
    Z = X[X[:, ::9].sum(axis=1) == 1] @ W
    # Newton on log sum exp, with duplicates as separate rows.
    y = np.zeros(62)
    for _ in range(80):
        v = -Z @ y
        p = np.exp(v - v.max())
        p /= p.sum()
        m = p @ Z
        A = Z - m
        C = A.T @ (p[:, None] * A)
        if norm(m) < 1e-14:
            break
        step = solve(C, m)
        t = 1.
        while norm(m) > 1e-8 and p @ np.exp(-t * (Z @ step)) > 1 - .25*t*(m @ step):
            t /= 2
        y += t * step
    else:
        raise ArithmeticError("hard-layer Newton iteration")
    Y = (W @ y).reshape(8, 8)
    # For ||z||<=r, weights p_i(1+(Z_i-m)C^{-1}z) represent m+z.
    eta = 1 / norm(solve(C, A.T), axis=0).max() - norm(m)
    assert eta > 0

    def inverse(K):
        return (W @ solve(8*C, W.T @ K.ravel())).reshape(8, 8)

    def coeff(b, R=None, delta=None):
        """Use R=lim U/sqrt(alpha) and delta=UU'−VV'. Omit both for balanced flow."""
        B = I + b*T
        h = (B.diagonal()[:, None] + B.diagonal()[None, :]) / 2
        D = sym(Y) / h
        e1 = inverse(D)
        q = 4 * W @ (A.T @ (p * (A @ (W.T @ e1.ravel()))**2))
        short = inverse((e1 + sym(e1)) / h + q.reshape(8, 8))
        if delta is None:
            R = np.sqrt(B)
            delta = np.zeros_like(B)
        L = (B @ Y.T + Y @ B + R.T @ delta @ R) / (2*h)
        K = 2*sym(Y) - L
        Z0 = (delta @ R + R @ (Y.T - L)) / B.diagonal()
        cross = (Z0.T @ Z0 - L @ D - D @ K) / 2
        if b == 0 and not delta.any():
            skew = Y - sym(Y)
            assert np.allclose(cross, -sym(Y) @ sym(Y) - skew @ skew / 2)
        return e1, short + inverse(cross / h), short

    return Y, coeff, eta, np.linalg.eigvalsh(8*C)[0]


def dynamics(X, joint):
    def rhs(alpha, g):
        F = (expit(-(X @ g)) @ X).reshape(8, 8)
        if joint:
            U, s, Vt = np.linalg.svd(g.reshape(8, 8))
            F = (U*s) @ U.T @ F + F @ (Vt.T*s) @ Vt
        assert np.trace(F) > 0
        return (F * (8 / np.trace(F))).ravel()

    sol = solve_ivp(rhs, (.5, 256.), (.5*I).ravel(), method='DOP853',
                    t_eval=[8, 16, 32, 64, 128, 256], rtol=2e-11, atol=1e-13)
    assert sol.success
    return dict(zip(sol.t, sol.y.T.reshape(-1, 8, 8)))


def entry(G, X, eta):
    """Maximum slack in F(2), using the balanced singular values."""
    s = np.linalg.svd(G, compute_uv=False)
    S = s.sum()
    loss = np.log1p(np.exp(-(X @ G.ravel()))).sum()
    theta = -np.log(np.expm1(loss)) / S
    g = 1/8 - theta
    C = np.sqrt(eta**-2 + 8)
    beta = np.sqrt(max(16, C) * g)
    return np.sqrt(s.min()/S) - beta - np.sqrt(2*g/theta) - C*g/beta


def replay(row):
    k, seed = row['k'], row['seed']
    X, _, _ = init(seed, 16, k)
    Y, coeff, eta, lam = model(X)
    first, _, short = coeff(0.)
    archive = [row['Ystar_norm'], row['Kc_eig'][0], row['pred_norm'], row['pred2_norm']]
    stat_diff = abs(np.array([norm(Y), lam, norm(first), norm(short)]) / archive - 1).max()
    direct = dynamics(X, False)
    joint = dynamics(X, True)
    deviations = []
    for t in direct:
        for key, G in [('direct', direct[t]), ('factored', joint[t])]:
            old = row['res'][key][str(float(t))]
            e = proj(G) - Y
            deviations += [abs(norm(e) - old['dev']),
                           abs(np.sum(G*T)/8 - old['T_coef']),
                           abs(norm(t*e - first - short/t)/norm(first) - old['rel_err_pred2'])]
    G = joint[256]
    b = np.sum(G*T) / (8*256)
    slack = entry(G, X, eta)
    e1, e2, truncated = coeff(b)
    aerr = 256 * (proj(G) - Y)
    metrics = [norm(first-e1)/norm(first), norm(aerr-first-short/256)/norm(first),
               norm(aerr-e1)/norm(first), norm(aerr-e1-truncated/256)/norm(first),
               norm(aerr-e1-e2/256)/norm(first)]
    return [lam, norm(Y), eta, slack, b, norm(proj(direct[256])-Y),
            *metrics, stat_diff, max(deviations)]


def main():
    print('k,seed,lambda_min,Ynorm,eta,F_slack,b,direct_dev,first_shift,mac_2,first_b,short_b,'
          'corrected_b,static_diff,replay_diff')
    for k in (8, 12, 16, 32):
        path = f'ba755de:review/checks-indep/out/q101_flows_k{k}.jsonl'
        rows = subprocess.check_output(['git', 'show', path], cwd=HERE).splitlines()
        for row in map(json.loads, rows):
            if row['regime'] == 'ii':
                print(k, row['seed'], *(['']*13), sep=',')
                continue
            values = replay(row)
            print(k, row['seed'], *(f'{x:.9g}' for x in values), sep=',', flush=True)


if __name__ == '__main__':
    main()
