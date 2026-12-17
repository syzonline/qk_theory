#!/usr/bin/env python3
"""Q101(c) follow-up: does Proposition C's 1/alpha term come from the explicit regularization path?

Report population (paper design, gamma = 0.2, lambda = 2 artanh gamma, dense rows from indep_flows.build_data).
Explicit regularization paths, parametrised by alpha = tr G / 8 (KKT solved by Newton / hybrid root finding):
  nuclear     min L(G) + mu ||G||_*      KKT  F(G) = mu polar(G)        (F = -grad L)
  Frobenius   min L(G) + mu/2 ||G||_F^2  KKT  F(G) = mu G
Late-phase prediction (q101-theory.md section 5, same quasi-static expansion as Theorem C): with Y_* = lambda E_15,
H_R = normalised Hessian of the regulariser at I (Frobenius: Id, nuclear: P_Skew),
  path:  alpha (G - alpha I - Y_*)_V -> -Kc^-1 H_R Y_*        flow:  -> Kc^-1 (Id - H_R) Y_*
On {15, 51}: Kc = (1/8)[[4, 1], [1, 4]] (eigenvalues 5/8 on E15+E51, 3/8 on E15-E51), so
  nuclear path    alpha (G15 - lambda) -> -4/3 lambda,   alpha G51 -> +4/3 lambda
  Frobenius path  alpha (G15 - lambda) -> -32/15 lambda, alpha G51 -> +8/15 lambda
  factored flow   both -> +4/5 lambda (C6);  direct flow  both -> 0 (exponentially small)
so flow - path = Kc^-1 Y_* / alpha for both parametrisations, and (factored - direct) = (nuclear path - Frobenius path).
Usage: python -I q101_paths.py   (JSON lines to stdout, table to stderr)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys

import numpy as np
from scipy.optimize import root

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from indep_flows import build_data  # noqa: E402

GAMMA = 0.2
LAM = 2 * np.arctanh(GAMMA)
I8 = np.eye(8)
I64 = I8.ravel()
X, P = build_data(4, 4, "paper", GAMMA)
i15, i51 = 0 * 8 + 4, 4 * 8 + 0          # G[0, 4] = query bit 1 -> key bit 5 (forward), G[4, 0] reverse


def force(g):
    z = X @ g
    return (P * np.exp(-np.logaddexp(0.0, z))) @ X


def polar(G):
    U, _, Vt = np.linalg.svd(G)
    return U @ Vt


def residual(g, alpha, kind):
    G = g.reshape(8, 8)
    F = force(g).reshape(8, 8)
    R = F / (np.trace(F) / 8)
    Q = polar(G) if kind == "nuclear" else G
    R = R - Q / (np.trace(Q) / 8)
    return (R + (np.trace(G) / 8 - alpha) * I8).ravel()


def solve(alpha, kind, g0):
    best = None
    for method in ("hybr", "lm"):
        r = root(residual, g0, args=(alpha, kind), method=method,
                 options=({"xtol": 1e-15, "maxfev": 200000} if method == "hybr" else {"xtol": 1e-15, "ftol": 1e-15,
                                                                                        "maxiter": 200000}))
        res = float(np.abs(residual(r.x, alpha, kind)).max())
        if best is None or res < best[1]:
            best = (r.x, res)
        if res < 1e-12:
            break
    return best


def main():
    pred = {"nuclear": (-4 / 3, 4 / 3), "frobenius": (-32 / 15, 8 / 15)}
    log = lambda *a: print(*a, file=sys.stderr, flush=True)
    log(f"report population gamma = {GAMMA}, lambda = {LAM:.6f}; columns: alpha, alpha (G15 - lambda) / lambda, "
        f"alpha G51 / lambda, KKT residual")
    for kind in ("nuclear", "frobenius"):
        a1, a2 = pred[kind]
        g = (8.0 * I8 + LAM * np.outer(I8[0], I8[4]) + (LAM / 8) * (a1 * np.outer(I8[0], I8[4]) +
                                                                     a2 * np.outer(I8[4], I8[0]))).ravel()
        log(f"[{kind} path]  prediction alpha->inf: {a1:+.4f}, {a2:+.4f}")
        prev = 8.0
        vals = {}
        for alpha in (8.0, 12.0, 16.0, 24.0, 32.0, 48.0):
            g = g + (alpha - prev) * I64                     # warm start: previous solution, diagonal shifted
            prev = alpha
            sol, res = solve(alpha, kind, g)
            G = sol.reshape(8, 8)
            s15, s51 = alpha * (G[0, 4] - LAM) / LAM, alpha * G[4, 0] / LAM
            off = G.copy()
            off[np.arange(8), np.arange(8)] = 0
            off[0, 4] = off[4, 0] = 0
            print(json.dumps(dict(kind=kind, alpha=alpha, scaled_fwd=s15, scaled_rev=s51, kkt_residual=res,
                                  pred_fwd=a1, pred_rev=a2, max_other_offdiag=float(np.abs(off).max()),
                                  T_coef=float(np.sum(G * np.diag([1.0] * 4 + [-1.0] * 4)) / 8))), flush=True)
            log(f"   alpha={alpha:5.1f}  {s15:+.5f}  {s51:+.5f}   residual {res:.1e}   other off-diag max "
                f"{np.abs(off).max():.1e}")

            vals[alpha] = (s15, s51)
            g = sol
        # Richardson: v(alpha) = v_inf + c / alpha  ->  v_inf = (a2 v2 - a1 v1) / (a2 - a1)
        for a_lo, a_hi in ((24.0, 48.0), (32.0, 48.0)):
            ext = [(a_hi * vals[a_hi][j] - a_lo * vals[a_lo][j]) / (a_hi - a_lo) for j in (0, 1)]
            print(json.dumps(dict(kind=kind, richardson=[a_lo, a_hi], fwd_inf=ext[0], rev_inf=ext[1], pred_fwd=a1,
                                  pred_rev=a2)), flush=True)
            log(f"   Richardson ({a_lo:g}, {a_hi:g}):  {ext[0]:+.4f}  {ext[1]:+.4f}   (prediction {a1:+.4f}  {a2:+.4f})")


if __name__ == "__main__":
    main()
