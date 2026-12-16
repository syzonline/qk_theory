#!/usr/bin/env python3
"""Why small initialization does not remove early single-bit errors in the FACTORED model.

Claim (reviewer, 04-verification.md §3.4): near G = 0 the population F is (almost) a scalar
matrix f*I, so U' = f V, V' = f U and U +- V evolve as exp(+-f t)(U0 +- V0).  Hence
G = U^T V ~ (1/4) exp(2 f t) P0^T P0 with P0 = U0 + V0: the random Gram (Wishart) structure of
the initialization is amplified, with off-diagonal/diagonal ~ 1/sqrt(H) independent of the init
scale.  The direct parameterization (G' = F from G0 = U0^T V0) has no such amplification.

Check: cosine similarity between the off-diagonal parts of G(step) and of P0^T P0, and the
off-diagonal/diagonal ratio, for GD (lr = 1) with sigma = 0.1, factored vs direct.
Usage: python -I wishart_check.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adam_probe import build_data, train, single_bit_errors  # noqa: E402

H, sigma = 16, 0.1
X, p = build_data(4, 4, "paper", 0.2)
off = ~np.eye(8, dtype=bool)


def cos(a, b):
    return float(a @ b / np.linalg.norm(a) / np.linalg.norm(b))


F0 = ((p * 0.5) @ X).reshape(8, 8)   # F at G = 0 (w(0) = 1/2)
print(f"F(0): diag mean {np.diag(F0).mean():.5f}, max |offdiag| {np.abs(F0[off]).max():.2e}  (scalar up to the gamma-tilt)")
print("seed  step  mode     cos(offdiag G, offdiag P0^T P0)  mean|offdiag|/mean diag  single-bit errors")
for seed in range(4):
    rng = np.random.default_rng(1000 + seed)            # same draws as adam_probe.train
    WQ = sigma * rng.normal(size=(H, 8)) / np.sqrt(H)
    WK = sigma * rng.normal(size=(H, 8)) / np.sqrt(H)
    W = (WQ + WK).T @ (WQ + WK)                          # P0^T P0
    for mode in ("gd", "gd_direct"):
        Gs = train(mode, 1.0, seed, [10, 25, 50], X, p, H=H, init_scale=sigma)
        for k, G in Gs.items():
            ratio = np.abs(G[off]).mean() / np.abs(np.diag(G)).mean()
            print(f"{seed:4d} {k:5d}  {mode:9s} {cos(G[off], W[off]):12.3f} {ratio:26.3f} {single_bit_errors(G):14d}")
print(f"reference: for Wishart(8, H={H}) the off/diag ratio is about sqrt(2/pi)/sqrt(H) = {np.sqrt(2/np.pi)/np.sqrt(H):.3f}")
