#!/usr/bin/env python3
"""Independent verification of the QK reverse-coupling report (Proposition C).

Written from the formulas in the report, NOT from checks/*.py.  Differences from
the authors' pipeline, on purpose:
  * data are built directly from eq. (2), the extended design (p.12), or a plain
    hard-stratum tilt ("hardtilt", any group sizes nA, nB);
  * both flows are integrated in log physical time tau = log(1+t)
    (the authors integrate in the progress variable alpha);
  * readouts are taken where alpha crosses target values (solve_ivp events);
  * dense data (all comparisons) by default; grouped data only where the
    initial state is symmetric, and cross-checked against dense.

Coordinates are zero-based: query bit 1 -> index 0, key bit nA+1 -> index nA.
"forward" = G[0, nA] (target lambda), "reverse" = G[nA, 0].

Usage:  python indep_flows.py EXPERIMENT     (prints one JSON object per line)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
           "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys
import time
from itertools import product

import numpy as np
from scipy.integrate import solve_ivp


# ----------------------------------------------------------------------------
# data
# ----------------------------------------------------------------------------
def nonempty_masks(n):
    return np.array([m for m in product((0, 1), repeat=n) if any(m)], dtype=np.int64)


def build_data(nA=4, nB=4, design="paper", gamma=0.2, grouped=False):
    """Return (X, p): X has shape (N, d*d) (row-major d x d), p sums to 1."""
    d = nA + nB
    MA, MB = nonempty_masks(nA), nonempty_masks(nB)
    masks = np.array([np.r_[a, b] for a in MA for b in MB])
    mA, mB = masks[:, :nA], masks[:, nA:]
    kA, kB = mA.sum(1), mB.sum(1)
    first_B_only = (kB == 1) & (mB[:, 0] == 1)          # m_B = e_5
    if design == "paper":                                # eq. (2)
        assert nA == nB == 4
        n = np.array([1, 1, 0, 0])
        dual = np.all(mA == n, 1) | np.all(mA == 1 - n, 1)
        c = first_B_only * (np.isin(kA, (1, 3)) * 1.0 - 4.0 * dual)
    elif design == "extended":                           # page 12
        assert nA == nB == 4
        f = lambda k: (k == 1) * 1.0 - (2.0 / 3.0) * (k == 2)
        first_two_B = (kB == 2) & (mB[:, 0] == 1) & (mB[:, 1] == 1)
        c = first_B_only * f(kA) + first_two_B * f(nA - kA)
    elif design == "hardtilt":                           # tilt hard stratum only
        c = (first_B_only & (kA == 1)) * 1.0
    else:
        raise ValueError(design)
    i, j = 0, nA
    nsig = 2 ** d
    N = nsig * len(masks)
    if not grouped:
        s = np.array(list(product((-1, 1), repeat=d)), dtype=np.int64)
        S = np.repeat(s, len(masks), axis=0)
        Mk = np.tile(masks, (nsig, 1))
        X = 0.5 * S[:, :, None] * (S * Mk)[:, None, :]
        sig = S[:, i] * S[:, j]
        p = (1.0 + gamma * sig * np.tile(c, nsig)) / N
    else:  # exact only on the sign-symmetric invariant subspace
        Xs, ps = [], []
        for sg in (-1, 1):
            Xg = np.zeros((len(masks), d, d))
            Xg[:, np.arange(d), np.arange(d)] = 0.5 * masks
            Xg[:, i, j] = 0.5 * sg * masks[:, j]
            Xg[:, j, i] = 0.5 * sg * masks[:, i]
            Xs.append(Xg)
            ps.append((nsig / 2) * (1.0 + gamma * sg * c) / N)
        X, p = np.concatenate(Xs), np.concatenate(ps)
    assert p.min() >= -1e-15 and abs(p.sum() - 1.0) < 1e-12
    return X.reshape(len(X), d * d), p


def predicted_coef(nA, nB, design):
    """Reverse coefficient c in alpha*G_51 -> c*lambda (joint flow).
    Paper: 4/5 for nA=nB=4.  Equal groups of n (hard stratum |mA|=|mB|=1,
    uniform tilted weights): forcing lambda/2, decay 2*(1/4 + 1/(4n)) -> n/(n+1).
    The n/(n+1) formula is OUR extrapolation of the paper's argument."""
    if nA == nB:
        return nA / (nA + 1.0)
    return float("nan")


# ----------------------------------------------------------------------------
# flows in tau = log(1+t):  dy/dtau = e^tau * dy/dt
# ----------------------------------------------------------------------------
class Run:
    def __init__(self, X, p, nA, nB, mode, U0=None, V0=None, G0=None):
        self.X, self.p, self.nA, self.nB, self.mode = X, p, nA, nB, mode
        self.d = d = nA + nB
        self.T = np.diag([1.0] * nA + [-1.0] * nB)
        if mode == "joint":
            self.H = U0.shape[0]
            self.y0 = np.concatenate([U0.ravel(), V0.ravel()])
        else:
            self.y0 = (U0.T @ V0 if G0 is None else G0).ravel().copy()
        self.nfev = 0

    def G_of(self, y):
        if self.mode == "joint":
            n = self.H * self.d
            U = y[:n].reshape(self.H, self.d)
            V = y[n:].reshape(self.H, self.d)
            return U.T @ V
        return y.reshape(self.d, self.d)

    def alpha(self, y):
        return np.trace(self.G_of(y)) / self.d

    def rhs(self, tau, y):
        self.nfev += 1
        d = self.d
        if self.mode == "joint":
            n = self.H * d
            U = y[:n].reshape(self.H, d)
            V = y[n:].reshape(self.H, d)
            G = U.T @ V
        else:
            G = y.reshape(d, d)
        z = self.X @ G.ravel()
        wt = self.p * np.exp(tau - np.logaddexp(0.0, z))   # e^tau * p * w(z)
        F = (wt @ self.X).reshape(d, d)
        if self.mode == "joint":
            return np.concatenate([(V @ F.T).ravel(), (U @ F).ravel()])
        return F.ravel()

    def readout(self, y, lam):
        G = self.G_of(y)
        d, i, j = self.d, 0, self.nA
        a = np.trace(G) / d
        beta = np.sum(self.T * G) / d
        off = G.copy()
        off[np.arange(d), np.arange(d)] = 0.0
        off[i, j] = off[j, i] = 0.0
        min_single = 0.5 * np.min(2 * np.diag(G) - np.abs(G).sum(0))
        return dict(alpha=a, forward=G[i, j], reverse=G[j, i],
                    scaled_fwd=a * (G[i, j] - lam), scaled_rev=a * G[j, i],
                    b=beta / a if a != 0 else float("nan"),
                    off_subspace=float(np.abs(off).max()), min_single=min_single)

    def integrate(self, alpha_targets, lam, rtol=1e-10, atol=1e-12, tau_max=2000.0,
                  t_phys=()):
        targets = sorted(alpha_targets)
        evs = []
        for a_t in targets:
            ev = (lambda tt, yy, a_t=a_t: self.alpha(yy) - a_t)
            ev.direction = 1.0
            ev.terminal = False
            evs.append(ev)
        stop = (lambda tt, yy: self.alpha(yy) - targets[-1] - 1e-9)
        stop.direction, stop.terminal = 1.0, True
        evs.append(stop)
        t_eval = sorted(np.log1p(np.array(t_phys, dtype=float))) if t_phys else None
        sol = solve_ivp(self.rhs, (0.0, tau_max), self.y0, method="DOP853",
                        rtol=rtol, atol=atol, events=evs, t_eval=t_eval)
        assert sol.status in (0, 1), sol.message
        out = {}
        for a_t, te, ye in zip(targets, sol.t_events[:-1], sol.y_events[:-1]):
            if len(te):        # last upward crossing
                r = self.readout(ye[-1], lam)
                r["tau"] = float(te[-1])
                out[a_t] = r
        phys = []
        if t_eval is not None:
            for tt, yy in zip(sol.t, sol.y.T):
                r = self.readout(yy, lam)
                r["t"] = float(np.expm1(tt))
                phys.append(r)
        return out, phys, sol


def canonical(d, H=None):
    H = 2 * d if H is None else H
    U = np.zeros((H, d)); V = np.zeros((H, d))
    U[:d, :] = np.eye(d); V[d:2 * d, :] = np.eye(d)
    return U, V


def emit(**kw):
    print(json.dumps(kw, default=float), flush=True)


# ----------------------------------------------------------------------------
# experiments
# ----------------------------------------------------------------------------
def exp_table1():
    """Re-derive Table 1 (paper design, gamma=0.2, canonical init, dense)."""
    g = 0.2; lam = 2 * np.arctanh(g)
    X, p = build_data(4, 4, "paper", g)
    for mode in ("joint", "direct"):
        U0, V0 = canonical(8)
        r = Run(X, p, 4, 4, mode, U0, V0)
        t0 = time.time()
        out, _, _ = r.integrate([2, 10, 40, 80], lam)
        for a, row in out.items():
            emit(exp="table1", mode=mode, gamma=g, pred=0.8 * lam if mode == "joint" else 0.0,
                 **row, secs=time.time() - t0, nfev=r.nfev)


def exp_controls():
    """Sign flip, zero perturbation, endpoint, extended design (dense, alpha<=80)."""
    for design, g in (("paper", -0.2), ("paper", 0.0), ("paper", 0.25), ("extended", 0.8)):
        lam = 2 * np.arctanh(g)
        X, p = build_data(4, 4, design, g)
        U0, V0 = canonical(8)
        r = Run(X, p, 4, 4, "joint", U0, V0)
        out, _, _ = r.integrate([40, 80], lam)
        for a, row in out.items():
            emit(exp="controls", design=design, gamma=g, pred=0.8 * lam, **row)


def exp_early():
    """Early expansion (12): G51 ~ -g a^2/480, G15 ~ g a^3/10800, both flows."""
    g = 0.2
    X, p = build_data(4, 4, "paper", g)
    for mode in ("joint", "direct"):
        U0, V0 = canonical(8)
        r = Run(X, p, 4, 4, mode, U0, V0)
        out, _, _ = r.integrate([0.0025, 0.005, 0.01, 0.02], 2 * np.arctanh(g),
                                rtol=1e-13, atol=1e-18)
        for a, row in out.items():
            emit(exp="early", mode=mode, a=a,
                 ratio_rev=row["reverse"] / (-g * a * a / 480),
                 ratio_fwd=row["forward"] / (g * a ** 3 / 10800))


def exp_signchange():
    """Locate the zero crossing of G51 (paper: joint 3.149, direct 4.032)."""
    g = 0.2; lam = 2 * np.arctanh(g)
    X, p = build_data(4, 4, "paper", g)
    grid = list(np.round(np.arange(2.5, 4.6, 0.05), 4))
    for mode in ("joint", "direct"):
        U0, V0 = canonical(8)
        out, _, _ = Run(X, p, 4, 4, mode, U0, V0).integrate(grid, lam, rtol=1e-12, atol=1e-14)
        a = np.array(sorted(out)); rv = np.array([out[k]["reverse"] for k in a])
        k = np.flatnonzero((rv[:-1] < 0) & (rv[1:] >= 0))
        roots = [float(a[q] - rv[q] * (a[q + 1] - a[q]) / (rv[q + 1] - rv[q])) for q in k]
        emit(exp="signchange", mode=mode, crossings=roots,
             n_negative_to_positive=len(roots))


def exp_perturb():
    """Symmetry-breaking and generic random initializations (dense, joint flow).
    The report proves only a neighbourhood of the symmetric start (p.12) and
    never tests it numerically."""
    g = 0.2; lam = 2 * np.arctanh(g)
    X, p = build_data(4, 4, "paper", g)
    cases = []
    for eps, seed in ((0.01, 31), (0.1, 1), (0.3, 2)):
        U, V = canonical(8)
        rng = np.random.default_rng(seed)
        cases.append((f"canonical+N(0,{eps}^2)", U + eps * rng.normal(size=U.shape),
                      V + eps * rng.normal(size=V.shape)))
    for H, sd, seed in ((16, 1.0, 3), (16, 1.0, 4), (64, 1.0, 5), (16, 0.5, 6)):
        rng = np.random.default_rng(seed)
        cases.append((f"random H={H} entries N(0,{sd}^2/H)",
                      sd * rng.normal(size=(H, 8)) / np.sqrt(H),
                      sd * rng.normal(size=(H, 8)) / np.sqrt(H)))
    for name, U0, V0 in cases:
        r = Run(X, p, 4, 4, "joint", U0, V0)
        t0 = time.time()
        out, _, _ = r.integrate([10, 20, 40, 80], lam)
        for a, row in out.items():
            emit(exp="perturb", init=name, pred=0.8 * lam, **row,
                 secs=round(time.time() - t0, 1))


def exp_general_n():
    """Our extrapolation: equal groups of n bits, hard-stratum tilt only.
    Prediction alpha*G51 -> n/(n+1) * lambda.  n=4 must give 4/5."""
    g = 0.2; lam = 2 * np.arctanh(g)
    for n in (2, 3, 4, 5, 6):
        for grouped in ((False, True) if n <= 3 else (True,)):
            X, p = build_data(n, n, "hardtilt", g, grouped=grouped)
            U0, V0 = canonical(2 * n)
            for mode in ("joint", "direct"):
                r = Run(X, p, n, n, mode, U0, V0)
                out, _, _ = r.integrate([40, 160, 320], lam)
                for a, row in out.items():
                    emit(exp="general_n", n=n, grouped=grouped, mode=mode,
                         pred=predicted_coef(n, n, "hardtilt") * lam if mode == "joint" else 0.0,
                         **row)


def exp_unequal():
    """Exploratory: unequal group sizes (no prediction in the report).
    Does alpha*G51 converge, and does its limit depend on the initialization?"""
    g = 0.2; lam = 2 * np.arctanh(g)
    for nA, nB in ((3, 5), (5, 3)):
        X, p = build_data(nA, nB, "hardtilt", g)
        d = nA + nB
        inits = [("canonical",) + canonical(d)]
        for seed in (7, 8):
            rng = np.random.default_rng(seed)
            U, V = canonical(d)
            inits.append((f"canonical+N(0,0.3^2) seed{seed}",
                          U + 0.3 * rng.normal(size=U.shape), V + 0.3 * rng.normal(size=V.shape)))
        for name, U0, V0 in inits:
            for mode in ("joint", "direct"):
                out, _, _ = Run(X, p, nA, nB, mode, U0, V0).integrate([10, 40, 80], lam)
                for a, row in out.items():
                    emit(exp="unequal", nA=nA, nB=nB, init=name, mode=mode, **row)


def exp_physical():
    """Physical-time view (canonical init, paper design): what alpha and G51
    are reached at a given flow time t, for both parameterizations."""
    g = 0.2; lam = 2 * np.arctanh(g)
    X, p = build_data(4, 4, "paper", g)
    ts = (1, 10, 1e2, 1e3, 1e4, 1e6, 1e9)
    for mode in ("joint", "direct"):
        U0, V0 = canonical(8)
        _, phys, _ = Run(X, p, 4, 4, mode, U0, V0).integrate([60], lam, t_phys=ts)
        for row in phys:
            emit(exp="physical", mode=mode, **row)




def exp_unequal_long():
    """Canonical (symmetric) init, grouped data is exact: track the group
    imbalance b and the per-group diagonal far out (joint vs direct)."""
    g = 0.2; lam = 2 * np.arctanh(g)
    for nA, nB in ((3, 5), (2, 4), (4, 4)):
        X, p = build_data(nA, nB, "hardtilt", g, grouped=True)
        d = nA + nB
        for mode in ("joint", "direct"):
            U0, V0 = canonical(d)
            r = Run(X, p, nA, nB, mode, U0, V0)
            out, _, _ = r.integrate([20, 80, 160, 320, 640], lam)
            for a, row in out.items():
                diagA = row["alpha"] * (1 + row["b"]); diagB = row["alpha"] * (1 - row["b"])
                emit(exp="unequal_long", nA=nA, nB=nB, mode=mode, **row,
                     mean_diag_A=diagA, mean_diag_B=diagB, one_minus_b_times_alpha=(1 - row["b"]) * row["alpha"])


def exp_perturb_long():
    """Do generic random inits reach the SAME limit 4*lam/5?  (dense, alpha<=320)"""
    g = 0.2; lam = 2 * np.arctanh(g)
    X, p = build_data(4, 4, "paper", g)
    for H, seed in ((16, 3), (64, 5)):
        rng = np.random.default_rng(seed)
        U0 = rng.normal(size=(H, 8)) / np.sqrt(H); V0 = rng.normal(size=(H, 8)) / np.sqrt(H)
        out, _, _ = Run(X, p, 4, 4, "joint", U0, V0).integrate([80, 160, 320], lam)
        for a, row in out.items():
            emit(exp="perturb_long", H=H, seed=seed, pred=0.8 * lam, **row,
                 c_est=(row["scaled_rev"] - 0.8 * lam) * row["alpha"])


EXPS = {k[4:]: v for k, v in globals().items() if k.startswith("exp_")}

if __name__ == "__main__":
    names = sys.argv[1:] or list(EXPS)
    for nm in names:
        t0 = time.time()
        EXPS[nm]()
        emit(exp=nm, done=True, secs=round(time.time() - t0, 1))
