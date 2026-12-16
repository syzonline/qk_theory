#!/usr/bin/env python3
"""Exploratory probe (NOT a reproduction of the pilot; its hyperparameters are unknown).

Question: on the SAME population loss as the report (eq. (2), gamma=0.2), do
discrete optimizers (Adam, GD, SignGD) on the factors produce single-bit
retrieval errors and cross-group structure like the pilot metrics in
checks/pilot_cut_audit.csv?

Pilot metric reconstruction: 65,536 = 32 seeds x 8 bits x 256 sign patterns,
i.e. every single-bit comparison M_j(s) = 1/2 sum_i G_ij s_i s_j (report p.2).
  errors                   : #(seed, j, s) with M_j(s) < 0
  after_original_split     : same, after zeroing the designated blocks G_AB, G_BA
  zero_error_alternatives  : #(other 4|4 partitions, out of 34) whose cross-block
                             removal gives zero errors summed over ALL seeds  (pilot-style)
  zero_alt_per_seed_total  : sum over seeds of #(partitions giving zero errors for that seed)
  cross_energy_fraction    : sum_{cross} G_ij^2 / sum_{i!=j} G_ij^2 (random cut = 32/56)
The meaning of the pilot columns is OUR reading of their names.

Parameterization: U = W_Q E, V = W_K E with E = I (default) or a random 8x8
orthogonal E (--rotate).  GD is rotation-equivariant; Adam/SignGD are not.

OPT in {adam, gd, sign} trains the factors W_Q, W_K; OPT in {adam_direct, gd_direct, sign_direct}
trains G itself from the same initial G0 = U0^T V0 (the report's comparator; --rotate has no effect).

Usage: python -I adam_probe.py OPT LR INIT_SCALE [--rotate]   (prints JSON lines)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys
from itertools import combinations, product

import numpy as np
from scipy.special import expit

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from indep_flows import build_data  # noqa: E402

SIGNS = np.array(list(product((-1, 1), repeat=8)), dtype=float)          # 256 x 8
PARTS = [frozenset(c) for c in combinations(range(8), 4) if 0 in c]      # 35 partitions
ORIG = frozenset({0, 1, 2, 3})
ALTS = [P for P in PARTS if P != ORIG]                                   # 34 alternatives


def single_bit_errors(G):
    M = 0.5 * SIGNS * (SIGNS @ G)          # M[s, j] = 1/2 s_j sum_i G_ij s_i
    return int((M < 0).sum())


def zero_cross(G, part):
    inA = np.array([k in part for k in range(8)])
    return G * (inA[:, None] == inA[None, :])


def cross_fraction(G, part=ORIG):
    inA = np.array([k in part for k in range(8)])
    off = ~np.eye(8, dtype=bool)
    cross = inA[:, None] != inA[None, :]
    tot = (G[off] ** 2).sum()
    return float((G[cross] ** 2).sum() / tot) if tot > 0 else float("nan")


def train(opt, lr, seed, steps_record, X, p, H=16, init_scale=1.0, rotate=False):
    rng = np.random.default_rng(1000 + seed)
    WQ = init_scale * rng.normal(size=(H, 8)) / np.sqrt(H)
    WK = init_scale * rng.normal(size=(H, 8)) / np.sqrt(H)
    E = np.linalg.qr(np.random.default_rng(77).normal(size=(8, 8)))[0] if rotate else np.eye(8)
    mQ = np.zeros_like(WQ); vQ = np.zeros_like(WQ); mK = np.zeros_like(WK); vK = np.zeros_like(WK)
    b1, b2, eps = 0.9, 0.999, 1e-8
    out = {}
    if opt.endswith("_direct"):
        # Control: same initial G0 = U0^T V0, same optimizer, but G is the parameter (comparator of the report).
        base = opt[:-len("_direct")]
        G = (WQ @ E).T @ (WK @ E)
        m = np.zeros_like(G); v = np.zeros_like(G)
        for k in range(1, max(steps_record) + 1):
            z = X @ G.ravel()
            g = -((p * expit(-z)) @ X).reshape(8, 8)       # grad_G L = -F
            if base == "adam":
                m = b1 * m + (1 - b1) * g; v = b2 * v + (1 - b2) * g ** 2
                G = G - lr * (m / (1 - b1 ** k)) / (np.sqrt(v / (1 - b2 ** k)) + eps)
            elif base == "gd":
                G = G - lr * g
            elif base == "sign":
                G = G - lr * np.sign(g)
            else:
                raise ValueError(opt)
            if k in steps_record:
                out[k] = G.copy()
        return out
    for k in range(1, max(steps_record) + 1):
        U, V = WQ @ E, WK @ E
        G = U.T @ V
        z = X @ G.ravel()
        F = ((p * expit(-z)) @ X).reshape(8, 8)            # F = -grad_G L
        gQ, gK = (-V @ F.T) @ E.T, (-U @ F) @ E.T          # chain rule through U = W_Q E
        if opt == "adam":
            mQ = b1 * mQ + (1 - b1) * gQ; vQ = b2 * vQ + (1 - b2) * gQ ** 2
            mK = b1 * mK + (1 - b1) * gK; vK = b2 * vK + (1 - b2) * gK ** 2
            c1, c2 = 1 - b1 ** k, 1 - b2 ** k
            WQ = WQ - lr * (mQ / c1) / (np.sqrt(vQ / c2) + eps)
            WK = WK - lr * (mK / c1) / (np.sqrt(vK / c2) + eps)
        elif opt == "gd":
            WQ, WK = WQ - lr * gQ, WK - lr * gK
        elif opt == "sign":
            WQ, WK = WQ - lr * np.sign(gQ), WK - lr * np.sign(gK)
        else:
            raise ValueError(opt)
        if k in steps_record:
            U, V = WQ @ E, WK @ E
            out[k] = U.T @ V
    return out


def main():
    opt, lr, init_scale = sys.argv[1], float(sys.argv[2]), float(sys.argv[3])
    rotate = "--rotate" in sys.argv
    gamma, seeds, steps = 0.2, range(32), [25, 50, 100, 200, 400, 2000]
    X, p = build_data(4, 4, "paper", gamma)
    Gs = {k: [] for k in steps}
    for seed in seeds:
        for k, G in train(opt, lr, seed, steps, X, p, init_scale=init_scale, rotate=rotate).items():
            Gs[k].append(G)
    for k in steps:
        L = Gs[k]
        err = [single_bit_errors(G) for G in L]
        zero_alt_pilot = sum(sum(single_bit_errors(zero_cross(G, P)) for G in L) == 0 for P in ALTS)
        zero_alt_seed = sum(sum(single_bit_errors(zero_cross(G, P)) == 0 for P in ALTS) for G in L)
        G51 = np.array([G[4, 0] for G in L]); G15 = np.array([G[0, 4] for G in L])
        alpha = np.array([np.trace(G) / 8 for G in L])
        offabs = np.array([np.abs(G[~np.eye(8, dtype=bool)]).mean() for G in L])
        print(json.dumps(dict(
            opt=opt, lr=lr, init_scale=init_scale, rotate=rotate, H=16, seeds=len(L), step=k,
            errors=int(sum(err)), of=len(L) * 2048, seeds_with_errors=int(sum(e > 0 for e in err)),
            after_original_split=int(sum(single_bit_errors(zero_cross(G, ORIG)) for G in L)),
            zero_error_alternatives=int(zero_alt_pilot), zero_alt_per_seed_total=int(zero_alt_seed),
            mean_cross_energy_fraction=float(np.mean([cross_fraction(G) for G in L])),
            mean_alpha=float(alpha.mean()), mean_offdiag_abs=float(offabs.mean()),
            mean_G15=float(G15.mean()), mean_G51=float(G51.mean()), sd_G51=float(G51.std()),
            lam=float(2 * np.arctanh(gamma)))), flush=True)


if __name__ == "__main__":
    main()
