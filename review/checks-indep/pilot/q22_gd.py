#!/usr/bin/env python3
"""Q22: factored (W_Q, W_K) vs direct (G) parameterization under plain gradient descent, on the pilot's task.

Same task, seeds (100-131), encoder and initialization as the pilot (q9_pilot_check.setup). Only the optimizer
changes: Adam -> gradient descent. Because E has orthonormal columns, GD on W is exactly GD on P = W E, and
in report scaling U = P_Q / H^(1/4), V = P_K / H^(1/4), G = U^T V, the step-size limit of GD is the report's
joint flow  U' = V F^T, V' = U F  (factored)  versus the direct flow  G' = F,  with F = mean_i w(z_i) X_i.

Parts
  flow  gradient flow (GD in the small-step limit), integrated in tau = log(1+t) with DOP853.
        Errors on the 2,048 x 32 untrained single-bit tests are read when alpha = tr G / 8 first crosses each
        target, so the two parameterizations are compared at matched progress.
        Negatives per query k: 1 = the pilot's own sample; k > 1 adds k-1 further distinct eligible negatives
        (nested samples); 225 = every eligible negative (the population loss of the pilot task, gamma = 0).
  gd    literal constant-step GD (k = 1, H = 16) at two step sizes per parameterization, read at the same
        alpha targets, to check that the flow results are not a discretization artefact.
Usage:  python -I q22_gd.py flow H k [k ...]      e.g.  flow 16 1 2 4 16
        python -I q22_gd.py gd
        python -I q22_gd.py diag H k            (why factored errors persist: init memory vs sample geometry)
JSON lines go to stdout, a summary table to stderr.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from q9_pilot_check import D, ELIGIBLE, OFF, ORIG, SEEDS, Z, ids, n_err, setup, zero_cross  # noqa: E402

TARGETS = [0.5, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def pilot_draws(seed, h):
    """Replicates the pilot's draw order and also returns the sampled negative of each query."""
    rng = np.random.default_rng(seed)
    E = np.linalg.qr(rng.standard_normal((D, 8)), mode="reduced")[0]
    neg = np.array([rng.choice(ELIGIBLE[i]) for i in ids])
    W = rng.standard_normal((2, h, D)) / np.sqrt(D)
    return E, neg, W


def rows(seed, k, base_neg):
    if k == 1:
        negs = [np.array([b]) for b in base_neg]
    elif k == 225:
        negs = ELIGIBLE
    else:
        rng = np.random.default_rng([seed, k])
        negs = [np.concatenate([[base_neg[i]], rng.choice(np.setdiff1d(ELIGIBLE[i], [base_neg[i]]), k - 1,
                                                          replace=False)]) for i in ids]
    q = np.concatenate([np.full(len(n), i) for i, n in enumerate(negs)])
    n = np.concatenate(negs)
    return np.einsum("ni,nj->nij", Z[q], Z[q] - Z[n]).reshape(len(q), 64).copy()


def init(seed, h, k):
    E, base_neg, W = pilot_draws(seed, h)
    if k == 1:   # guard: identical training set to the pilot
        assert np.array_equal(rows(seed, 1, base_neg), setup(seed, h)[1])
    U0 = (W[0] @ E) / h ** 0.25
    V0 = (W[1] @ E) / h ** 0.25
    return rows(seed, k, base_neg), U0, V0


def readout(G):
    return dict(errors=n_err(G), after_orig=n_err(zero_cross(G, ORIG)), alpha=float(np.trace(G) / 8),
                offdiag_abs=float(np.abs(G[OFF]).mean()))


def flow(X, U0, V0, param, tau_max=80.0):
    h, n = U0.shape[0], len(X)
    m = h * 8

    def Gof(y):
        if param == "factored":
            return y[:m].reshape(h, 8).T @ y[m:].reshape(h, 8)
        return y.reshape(8, 8)

    def rhs(tau, y):
        G = Gof(y)
        z = X @ G.ravel()
        F = (np.exp(tau - np.logaddexp(0.0, z)) @ X).reshape(8, 8) / n   # (1+t) * mean w(z) X
        if param == "factored":
            U, V = y[:m].reshape(h, 8), y[m:].reshape(h, 8)
            return np.concatenate([(V @ F.T).ravel(), (U @ F).ravel()])
        return F.ravel()

    events = []
    for j, a in enumerate(TARGETS):
        ev = (lambda tau, y, a=a: np.trace(Gof(y)) / 8 - a)
        ev.direction = 1.0
        ev.terminal = (j == len(TARGETS) - 1)
        events.append(ev)
    y0 = np.concatenate([U0.ravel(), V0.ravel()]) if param == "factored" else (U0.T @ V0).ravel()
    sol = solve_ivp(rhs, (0.0, tau_max), y0, method="DOP853", rtol=1e-9, atol=1e-11, events=events)
    out = {}
    for a, ye in zip(TARGETS, sol.y_events):
        if len(ye):
            out[a] = Gof(ye[0])
    return out, sol.nfev


def part_flow(h, ks):
    for k in ks:
        acc = {p: {a: [] for a in TARGETS} for p in ("factored", "direct")}
        nfev = 0
        for s in SEEDS:
            X, U0, V0 = init(s, h, k)
            for p in ("factored", "direct"):
                res, nf = flow(X, U0, V0, p)
                nfev += nf
                for a, G in res.items():
                    r = readout(G)
                    acc[p][a].append(r)
                    print(json.dumps(dict(part="flow", H=h, k=k, param=p, seed=s, alpha_target=a, **r)), flush=True)
        log(f"[flow] H={h} k={k} (rows/seed={len(X)}, nfev total={nfev})  errors summed over 32 seeds "
            f"(seeds with errors) at alpha = " + ", ".join(f"{a:g}" for a in TARGETS))
        for p in ("factored", "direct"):
            cells = []
            for a in TARGETS:
                L = acc[p][a]
                cells.append(f"{sum(r['errors'] for r in L)}({sum(r['errors'] > 0 for r in L)})"
                             + ("" if len(L) == 32 else f"[n={len(L)}]"))
            log(f"   {p:8s}: " + "  ".join(cells))


def part_gd():
    """Literal constant-step GD, k = 1, H = 16; step sizes in U/V (resp. G) units."""
    h, k, max_steps = 16, 1, 400000
    for p, lrs in (("factored", (1.0, 0.5)), ("direct", (2.0, 1.0))):
        for lr in lrs:
            tot = {a: [] for a in TARGETS}
            worst_rise = 0.0
            for s in SEEDS:
                X, U0, V0 = init(s, h, k)
                U, V = U0.copy(), V0.copy()
                G = U.T @ V
                j, prev_loss = 0, np.inf
                for step in range(1, max_steps + 1):
                    z = X @ G.ravel()
                    loss = float(np.logaddexp(0.0, -z).mean())
                    worst_rise = max(worst_rise, loss - prev_loss)
                    prev_loss = loss
                    F = (np.exp(-np.logaddexp(0.0, z)) @ X).reshape(8, 8) / len(X)
                    if p == "factored":
                        U, V = U + lr * V @ F.T, V + lr * U @ F
                        G = U.T @ V
                    else:
                        G = G + lr * F
                    while j < len(TARGETS) and np.trace(G) / 8 >= TARGETS[j]:
                        tot[TARGETS[j]].append((n_err(G), step))
                        j += 1
                    if j == len(TARGETS):
                        break
            for a in TARGETS:
                L = tot[a]
                print(json.dumps(dict(part="gd", param=p, lr=lr, alpha_target=a, n=len(L),
                                      errors=int(sum(e for e, _ in L)), seeds_with_errors=int(sum(e > 0 for e, _ in L)),
                                      median_step=float(np.median([st for _, st in L])) if L else None,
                                      worst_loss_rise=worst_rise)), flush=True)
            log(f"[gd] {p:8s} lr={lr:g}: errors(seeds) at alpha " + "  ".join(
                f"{a:g}:{sum(e for e, _ in tot[a])}({sum(e > 0 for e, _ in tot[a])})"
                + ("" if len(tot[a]) == 32 else f"[n={len(tot[a])}]") for a in TARGETS)
                + f" | worst loss rise {worst_rise:.1e}")


def cos(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def part_diag(h=16, k=1):
    """Why do factored-flow errors persist at k = 1?  (a) memory of the init Gram B0 = (U0+V0)^T(U0+V0):
    cosine of offdiag G with offdiag B0 along the flow, mismatched-seed null; (b) interventions on the init
    (whitened U0+V0 / symmetric U0 = V0, same construction as q9_pilot_check.init_variant, done in P space);
    (c) does the factored flow forget the init at all? cosine between flows from the pilot init and the
    whitened init on the same sample."""
    from q9_pilot_check import init_variant
    B0s, res = {}, {}
    for s in SEEDS:
        E, base_neg, W = pilot_draws(s, h)
        X = rows(s, k, base_neg)
        S0E = (W[0] + W[1]) @ E
        B0s[s] = S0E.T @ S0E
        for v in ("pilot", "whiten_sum", "symmetric"):
            Wv = init_variant(W, E, v)
            out, _ = flow(X, (Wv[0] @ E) / h ** 0.25, (Wv[1] @ E) / h ** 0.25, "factored")
            res[(s, v)] = out
    log(f"[diag] H={h} k={k}, factored flow. columns: alpha | errors pilot / whitened / symmetric init | "
        f"cos(offdiag G, offdiag B0) mean (null mean±sd) | cos(pilot-init G, whitened-init G)")
    for a in TARGETS:
        e = {v: sum(n_err(res[(s, v)][a]) for s in SEEDS if a in res[(s, v)]) for v in ("pilot", "whiten_sum", "symmetric")}
        cb = [cos(res[(s, "pilot")][a][OFF], B0s[s][OFF]) for s in SEEDS]
        null = [cos(res[(s, "pilot")][a][OFF], B0s[s2][OFF]) for s in SEEDS for s2 in SEEDS if s2 != s]
        cw = [cos(res[(s, "pilot")][a][OFF], res[(s, "whiten_sum")][a][OFF]) for s in SEEDS]
        rec = dict(part="diag", H=h, k=k, alpha_target=a, errors_pilot=e["pilot"], errors_whiten=e["whiten_sum"],
                   errors_symmetric=e["symmetric"], cos_B0=float(np.mean(cb)), null_mean=float(np.mean(null)),
                   null_sd=float(np.std(null)), cos_pilot_vs_whiten=float(np.mean(cw)))
        print(json.dumps(rec), flush=True)
        log(f"   {a:3g} | {e['pilot']:5d} / {e['whiten_sum']:5d} / {e['symmetric']:5d} | {np.mean(cb):.3f} "
            f"({np.mean(null):+.3f}±{np.std(null):.3f}) | {np.mean(cw):.3f}")


if __name__ == "__main__":
    if sys.argv[1] == "diag":
        part_diag(*(int(x) for x in sys.argv[2:4]))
    elif sys.argv[1] == "flow":
        part_flow(int(sys.argv[2]), [int(x) for x in sys.argv[3:]])
    elif sys.argv[1] == "gd":
        part_gd()
    else:
        raise SystemExit(__doc__)
