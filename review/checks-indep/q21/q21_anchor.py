#!/usr/bin/env python3
"""Q21 anchors: the facts the formal statement in review/q21/proposal.md rests on.

Setting (pilot population, gamma = 0): codes z in {+-1/2}^8, groups A = bits 1-4, B = bits 5-8; each query q is compared
with all 225 codes that differ from it in both groups; X = z_q (z_q - z_n)^T, margin m = <X, G>, population logistic
loss L(G); F = -grad L.  Factored flow G = U^T V with U' = V F^T, V' = U F; direct flow G' = F.  Random init: U0, V0 with
i.i.d. N(0, sigma^2/H) entries (the pilot is sigma = 0.354, H = 16).  Progress alpha = tr G / 8.  N_err(G) = number of
the 2,048 single-bit comparisons with margin < -1e-10 (pilot definition, q9_pilot_check.n_err).

Parts (JSON lines to stdout, tables to stderr)
  colformula     N_err(G) = 2 sum_j #{t in {+-1}^7 : G_jj + sum_{k != j} t_k G_kj < 0}  vs the pilot's count
  phase1         E N_err(W) for W = P^T P, P an H x 8 standard Gaussian: closed form 2048 I_{x*}(H/2, H/2),
                 x* = 1/2 - sqrt(2)/8, vs the chi-integral 2048 E Phi(-chi_H / sqrt 7) and Monte Carlo
  rates          Hessian of L at alpha I: check that it acts as a scalar h_c(alpha) on each of the 7 isotypic blocks
                 (I, T, D6, SW, KW, SC, KC); f(alpha) = F(alpha I)_11; kappa_c = h_c / f; K_c = int_0^alpha kappa_c
                 (the same grid is rebuilt in-process by the linear-response predictor, class Linear)
  flows P H S [N] population flow (P = factored | direct, H, sigma S, N seeds, default 32) with events for the
                 column-dominance function phi(G) = min_j (G_jj - sum_{k != j} |G_kj|)  (N_err > 0  <=>  phi < 0);
                 alongside, the linear-response prediction around alpha I:
                   factored  E(alpha) = sum_c exp(-K_c(alpha)) P_c E(0)       (symmetric blocks, E(0) = 8 W0 / tr W0 - I)
                             + sum_c exp(-K_c(alpha)) P_c Skew(G0) / alpha    (antisymmetric blocks)
                   direct    Delta(alpha) = sum_c exp(-(K_c(alpha) - K_c(alpha0))) P_c (G0 - alpha0 I),  E = Delta / alpha
  universality   small-init limit: the same unit draws scaled by sigma in {1e-2, 1e-3, 1e-4}; relative distance of
                 G at fixed alpha
  summary        one table over all out/q21_<P>_<H>_<S>.jsonl runs (alpha_clear, linear prediction, ratios)
Usage: python -I q21_anchor.py {colformula | phase1 | rates | flows P H S [N] | universality | summary}
Batch used for review/q21/proposal.md: colformula, phase1, rates, universality, then flows for
  factored H in {8,12,16,24,32,48,64} sigma 1e-3;  factored H=16 sigma in {0.1, 0.354, 1};  direct H=16 sigma in {0.1, 0.354, 1}
(each flows config about 2-5 min single-threaded; run four at a time), then summary.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys
from itertools import product

import numpy as np
from scipy import integrate, special, stats
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "out")
sys.path.insert(0, os.path.join(HERE, "..", "pilot"))
from q9_pilot_check import ELIGIBLE, Z, n_err  # noqa: E402
from q22_gd import pilot_draws, rows  # noqa: E402

TARGETS = [0.02, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0]
SIGNS7 = np.array(list(product((-1.0, 1.0), repeat=7)))
XSTAR = 0.5 - np.sqrt(2.0) / 8.0

QS = np.concatenate([np.full(len(e), i) for i, e in enumerate(ELIGIBLE)])
NS = np.concatenate(ELIGIBLE)
X = np.einsum("ni,nj->nij", Z[QS], Z[QS] - Z[NS]).reshape(-1, 64).copy()
DCOUNT = np.array([bin(int(a) ^ int(b)).count("1") for a, b in zip(QS, NS)])

GROUP = np.array([0] * 4 + [1] * 4)
SAME = GROUP[:, None] == GROUP[None, :]
TMAT = np.diag([1.0] * 4 + [-1.0] * 4)
COMPS = ("I", "T", "D6", "SW", "KW", "SC", "KC")
SYM, SKEW = ("T", "D6", "SW", "SC"), ("KW", "KC")


def unit(i, j):
    M = np.zeros((8, 8))
    M[i, j] = 1.0
    return M


REP = dict(I=np.eye(8), T=TMAT, D6=unit(0, 0) - unit(1, 1), SW=unit(0, 1) + unit(1, 0), KW=unit(0, 1) - unit(1, 0),
           SC=unit(0, 4) + unit(4, 0), KC=unit(0, 4) - unit(4, 0))


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def emit(**rec):
    print(json.dumps(rec), flush=True)


def proj(M):
    d = np.diag(np.diag(M))
    PI = np.trace(M) / 8 * np.eye(8)
    PT = (np.diag(M) @ np.diag(TMAT)) / 8 * TMAT
    off = M - d
    S, K = (off + off.T) / 2, (off - off.T) / 2
    return dict(I=PI, T=PT, D6=d - PI - PT, SW=S * SAME, KW=K * SAME, SC=S * ~SAME, KC=K * ~SAME)


def phi(G):
    """min_j (G_jj - sum_{k != j} |G_kj|): N_err(G) > 0 iff phi(G) < 0 (up to ties)."""
    d = np.diag(G)
    return float(np.min(2 * d - np.abs(G).sum(axis=0)))


def n_err_columns(G):
    tot = 0
    for j in range(8):
        g = np.delete(G[:, j], j)
        tot += 2 * int((G[j, j] + SIGNS7 @ g < -2e-10).sum())
    return tot


# ----------------------------------------------------------------------------------------------------- colformula
def part_colformula():
    assert np.array_equal(X, rows(100, 225, pilot_draws(100, 16)[1])), "population rows differ from q22_gd.rows"
    rng = np.random.default_rng(7)
    worst, worst_phi = 0, 0
    for _ in range(2000):
        G = rng.standard_normal((8, 8)) * rng.uniform(0.05, 1.0) + np.eye(8) * rng.uniform(0, 2.5)
        e = n_err(G)
        worst = max(worst, abs(e - n_err_columns(G)))
        worst_phi += (e > 0) != (phi(G) < 0)
    log(f"[colformula] population rows identical to q22_gd.rows(., 225, .): yes ({len(X)} rows)")
    log(f"[colformula] 2000 random G: max |pilot count - column formula| = {worst}; "
        f"#(N_err>0 xor phi<0) = {worst_phi}")
    emit(part="colformula", trials=2000, max_abs_diff=worst, phi_mismatch=int(worst_phi), rows=len(X))


# --------------------------------------------------------------------------------------------------------- phase1
def law_beta(H):
    return float(special.betainc(H / 2, H / 2, XSTAR))


def law_chi(H):
    f = lambda r: stats.norm.cdf(-r / np.sqrt(7.0)) * stats.chi.pdf(r, H)
    return integrate.quad(f, 0, np.inf, epsabs=1e-14, epsrel=1e-12)[0]


def part_phase1(n_mc=20000):
    rng = np.random.default_rng(11)
    log(f"[phase1] x* = 1/2 - sqrt(2)/8 = {XSTAR:.6f}; 4x*(1-x*) = {4 * XSTAR * (1 - XSTAR):.6f} (= 7/8)")
    for H in (4, 8, 12, 16, 24, 32, 48, 64):
        pb, pc = law_beta(H), law_chi(H)
        errs = np.empty(n_mc)
        rho = np.empty(n_mc)
        for i in range(n_mc):
            P = rng.standard_normal((H, 8))
            W = P.T @ P
            errs[i] = n_err(W)
            rho[i] = np.max((np.abs(W).sum(axis=0) - np.diag(W)) / np.diag(W))
        rate = -np.log(pb) / H
        emit(part="phase1", H=H, beta_closed_form=2048 * pb, chi_integral=2048 * pc, mc_mean=float(errs.mean()),
             mc_se=float(errs.std() / np.sqrt(n_mc)), mc_sd=float(errs.std()), p_zero=float((errs == 0).mean()),
             rho0_median=float(np.median(rho)), rate=rate, rate_limit=-0.5 * np.log(7 / 8))
        log(f"[phase1] H={H:3d}: E N_err  Beta form {2048 * pb:9.4f} | chi-integral {2048 * pc:9.4f} | Monte Carlo "
            f"{errs.mean():9.4f} +- {errs.std() / np.sqrt(n_mc):.4f} (sd {errs.std():6.1f}) | P(N_err=0) "
            f"{(errs == 0).mean():.3f} | median rho0 {np.median(rho):.3f} | -log(p)/H {rate:.4f} "
            f"(limit {-0.5 * np.log(7 / 8):.4f})")


# ---------------------------------------------------------------------------------------------------------- rates
def class_moments():
    p, C, mu = {}, {}, {}
    for d in range(2, 9):
        sel = DCOUNT == d
        p[d] = float(sel.mean())
        C[d] = X[sel].T @ X[sel] / sel.sum()
        mu[d] = X[sel].mean(axis=0)
    return p, C, mu


def sig(x):
    return special.expit(x)


def hessian(alpha, mom):
    p, C, _ = mom
    return sum(p[d] * sig(alpha * d / 2) * sig(-alpha * d / 2) * C[d] for d in p)


def force(alpha, mom):
    p, _, mu = mom
    return sum(p[d] * sig(-alpha * d / 2) * mu[d] for d in p).reshape(8, 8)


def rates_grid(mom, lo=-0.2, hi=14.0, n=28401):
    grid = np.linspace(lo, hi, n)
    p, C, mu = mom
    reps = {c: REP[c].ravel() / np.linalg.norm(REP[c]) for c in COMPS}
    cdc = {c: {d: float(reps[c] @ C[d] @ reps[c]) for d in p} for c in COMPS}
    f = sum(p[d] * sig(-grid * d / 2) * mu[d][0] for d in p)
    h = {c: sum(p[d] * sig(grid * d / 2) * sig(-grid * d / 2) * cdc[c][d] for d in p) for c in COMPS}
    i0 = int(np.argmin(np.abs(grid)))
    K = {}
    for c in COMPS:
        k = integrate.cumulative_trapezoid(h[c] / f, grid, initial=0.0)
        K[c] = k - k[i0]
    return grid, f, h, K, cdc


def part_rates():
    mom = class_moments()
    p, C, mu = mom
    rng = np.random.default_rng(3)
    log("[rates] class weights p_d (d = number of differing bits): "
        + ", ".join(f"d={d}: {p[d] * 225:.0f}/225" for d in p))
    worst = 0.0
    for a in (0.0, 0.5, 1.0, 2.0, 4.0, 8.0):
        Hs = hessian(a, mom)
        f0 = force(a, mom)
        assert np.allclose(f0, f0[0, 0] * np.eye(8), atol=1e-14), "F(alpha I) is not scalar"
        for _ in range(5):
            M = rng.standard_normal((8, 8))
            PM = proj(M)
            for c in COMPS:
                v = PM[c].ravel()
                hv = Hs @ v
                hc = float(REP[c].ravel() @ Hs @ REP[c].ravel() / (REP[c].ravel() @ REP[c].ravel()))
                worst = max(worst, float(np.linalg.norm(hv - hc * v) / max(np.linalg.norm(hv), 1e-300)))
    log(f"[rates] Hessian(alpha I) acts as a scalar on each block, alpha in {{0,.5,1,2,4,8}}: "
        f"max relative residual {worst:.1e}")
    dims = {c: int(round(sum(np.linalg.norm(proj(unit(i, j))[c]) ** 2 for i in range(8) for j in range(8)))) for c in COMPS}
    log("[rates] block dimensions: " + ", ".join(f"{c}={dims[c]}" for c in COMPS))
    grid, f, h, K, cdc = rates_grid(mom)
    emit(part="rates", max_block_residual=worst, dims=dims, p={str(d): p[d] for d in p},
         c_dc={c: {str(d): cdc[c][d] for d in p} for c in COMPS}, mu11={str(d): float(mu[d][0]) for d in p})
    log("[rates] per-class constants c_{d,c} = <B_c, C_d B_c>/|B_c|^2 (B_c unit representative), and mu_d[11]:")
    log("        d:   " + "  ".join(f"{d:>9d}" for d in p))
    for c in COMPS:
        log(f"        {c:3s}  " + "  ".join(f"{cdc[c][d]:9.5f}" for d in p))
    log("        mu11 " + "  ".join(f"{mu[d][0]:9.5f}" for d in p))
    i0 = int(np.argmin(np.abs(grid)))
    log(f"[rates] f(0) = {f[i0]:.6f} (2/15 = {2 / 15:.6f})")
    log("[rates] kappa_c(alpha) = h_c/f and K_c(alpha) = int_0^alpha kappa_c:")
    log("        alpha   " + "  ".join(f"{'k_' + c:>8s}" for c in COMPS) + "  |  " + "  ".join(f"{'K_' + c:>8s}" for c in COMPS))
    for a in (0.0, 0.5, 1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0):
        i = int(np.argmin(np.abs(grid - a)))
        log(f"        {a:5.1f}  " + "  ".join(f"{h[c][i] / f[i]:8.4f}" for c in COMPS) + "  |  "
            + "  ".join(f"{K[c][i]:8.4f}" for c in COMPS))
    lim = {c: cdc[c][2] / (mu[2][0]) for c in COMPS}
    log("[rates] alpha -> infinity (d = 2 class only): kappa_c -> " + ", ".join(f"{c}: {lim[c]:.4f}" for c in COMPS))


# ---------------------------------------------------------------------------------------------------------- flows
def init(seed, H, sigma):
    rng = np.random.default_rng([2112, seed, H])
    return sigma * rng.standard_normal((H, 8)) / np.sqrt(H), sigma * rng.standard_normal((H, 8)) / np.sqrt(H)


def flow_track(U0, V0, param, targets, alpha_max, rtol=1e-10):
    h, n = U0.shape[0], len(X)
    m = h * 8

    def Gof(y):
        if param == "factored":
            return y[:m].reshape(h, 8).T @ y[m:].reshape(h, 8)
        return y.reshape(8, 8)

    def rhs(tau, y):                                   # time change dt = e^tau dtau
        G = Gof(y)
        z = X @ G.ravel()
        F = (np.exp(tau - np.logaddexp(0.0, z)) @ X).reshape(8, 8) / n
        if param == "factored":
            U, V = y[:m].reshape(h, 8), y[m:].reshape(h, 8)
            return np.concatenate([(V @ F.T).ravel(), (U @ F).ravel()])
        return F.ravel()

    events = []
    for j, a in enumerate(list(targets) + [alpha_max]):
        ev = (lambda tau, y, a=a: np.trace(Gof(y)) / 8 - a)
        ev.direction, ev.terminal = 1.0, j == len(targets)
        events.append(ev)
    up = lambda tau, y: phi(Gof(y))
    up.direction, up.terminal = 1.0, False
    down = lambda tau, y: phi(Gof(y))
    down.direction, down.terminal = -1.0, False
    events += [up, down]
    y0 = np.concatenate([U0.ravel(), V0.ravel()]) if param == "factored" else (U0.T @ V0).ravel()
    sol = solve_ivp(rhs, (0.0, 80.0), y0, method="DOP853", rtol=rtol, atol=1e-14, events=events)
    nt = len(targets)
    snap = {a: Gof(sol.y_events[j][0]) for j, a in enumerate(targets) if len(sol.y_events[j])}
    ups = [float(np.trace(Gof(y)) / 8) for y in sol.y_events[nt + 1]]
    downs = [float(np.trace(Gof(y)) / 8) for y in sol.y_events[nt + 2]]
    Gend = Gof(sol.y[:, -1])
    return dict(snap=snap, ups=ups, downs=downs, reached=bool(np.trace(Gend) / 8 >= alpha_max - 1e-9), phi_end=phi(Gend),
                alpha_end=float(np.trace(Gend) / 8), nfev=int(sol.nfev))


def clear_alpha(G0, ups, downs, reached, phi_end):
    """Smallest alpha* with phi > 0 on [alpha*, alpha_max]: 0 if phi > 0 throughout, inf if not cleared by alpha_max."""
    if not reached or phi_end <= 0:
        return float("inf")
    if ups:
        return float(max(ups))
    return 0.0 if phi(G0) > 0 else float("nan")


class Linear:
    def __init__(self):
        self.grid, _, _, self.K, _ = rates_grid(class_moments())   # deterministic, < 1 s

    def k(self, c, a):
        return np.interp(a, self.grid, self.K[c])

    def factored(self, W0, G0, a):
        E0 = proj(8 * W0 / np.trace(W0) - np.eye(8))
        S0 = proj((G0 - G0.T) / 2)
        E = sum(np.exp(-self.k(c, a)) * E0[c] for c in SYM) + sum(np.exp(-self.k(c, a)) * S0[c] / a for c in SKEW)
        return np.eye(8) + E

    def direct(self, G0, a):
        a0 = np.trace(G0) / 8
        D0 = proj(G0 - a0 * np.eye(8))
        return a * np.eye(8) + sum(np.exp(-(self.k(c, a) - self.k(c, a0))) * D0[c] for c in COMPS if c != "I")

    def clear(self, fn, amax, n=4000):
        grid = np.geomspace(1e-4, amax, n)
        bad = [a for a in grid if phi(fn(a)) < 0]
        return float(max(bad)) if bad else 0.0


def cos(a, b):
    a, b = np.ravel(a), np.ravel(b)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def part_flows(param, H, sigma, nseeds=32, alpha_max=12.0):
    lin = Linear()
    off = ~np.eye(8, dtype=bool)
    acc = {a: [] for a in TARGETS}
    clears, pclears = [], []
    for seed in range(nseeds):
        U0, V0 = init(seed, H, sigma)
        G0, W0 = U0.T @ V0, (U0 + V0).T @ (U0 + V0)
        r = flow_track(U0, V0, param, TARGETS, alpha_max)
        ac = clear_alpha(G0, r["ups"], r["downs"], r["reached"], r["phi_end"])
        if param == "factored":
            pred = lambda a: lin.factored(W0, G0, a)
        else:
            pred = lambda a: lin.direct(G0, a)
        pc = lin.clear(pred, alpha_max)
        clears.append(ac)
        pclears.append(pc)
        for a, G in r["snap"].items():
            E = G / (np.trace(G) / 8) - np.eye(8)
            Gp = pred(a)
            Ep = Gp / (np.trace(Gp) / 8) - np.eye(8)
            PE, PP = proj(E), proj(Ep)
            rec = dict(errors=n_err(G), pred_errors=n_err(Gp), phi=phi(G) / (np.trace(G) / 8),
                       cos_W0=cos(G[off], W0[off]),
                       comp={c: float(np.linalg.norm(PE[c])) for c in COMPS if c != "I"},
                       pred_comp={c: float(np.linalg.norm(PP[c])) for c in COMPS if c != "I"},
                       rel_dev_off=float(np.linalg.norm((E - Ep)[off]) / max(np.linalg.norm(E[off]), 1e-300)),
                       rel_dev_diag=float(np.linalg.norm(np.diag(E - Ep)) / max(np.linalg.norm(np.diag(E)), 1e-300)))
            acc[a].append(rec)
            emit(part="flows", param=param, H=H, sigma=sigma, seed=seed, alpha=a, **rec)
        emit(part="flows_run", param=param, H=H, sigma=sigma, seed=seed, alpha0=float(np.trace(G0) / 8),
             W0_errors=n_err(W0), G0_errors=n_err(G0), rho0=float(np.max((np.abs(W0).sum(0) - np.diag(W0)) / np.diag(W0))),
             ups=r["ups"], downs=r["downs"], alpha_clear=ac, pred_alpha_clear=pc, reached=r["reached"],
             alpha_end=r["alpha_end"], nfev=r["nfev"])
    tag = f"{param:8s} H={H:2d} sigma={sigma:<6g}"
    log(f"[flows] {tag} errors (seeds with errors) by alpha; [linear prediction]")
    log("        " + "  ".join(f"{a:g}:{sum(x['errors'] for x in acc[a])}({sum(x['errors'] > 0 for x in acc[a])})"
                              f"[{sum(x['pred_errors'] for x in acc[a])}]" for a in TARGETS if acc[a]))
    fin, pf = np.array(clears), np.array(pclears)
    ok = np.isfinite(fin)
    q = lambda v, t: float(np.quantile(v, t)) if len(v) else float("nan")
    log(f"        alpha_clear (sim): median {q(fin[ok], .5):.3f}, q90 {q(fin[ok], .9):.3f}, max {q(fin[ok], 1):.3f}, "
        f"#never-erred {int((fin == 0).sum())}, #not-cleared-by-alpha_max {int((~ok).sum())} | linear prediction: "
        f"median {q(pf, .5):.3f}, q90 {q(pf, .9):.3f}, max {q(pf, 1):.3f}; median ratio sim/pred over seeds with "
        f"errors {np.median(fin[ok & (pf > 0)] / pf[ok & (pf > 0)]) if np.any(ok & (pf > 0)) else float('nan'):.3f}")
    for c in ("T", "D6", "SW", "SC", "KW", "KC"):
        log(f"        |E_{c:2s}| mean sim/pred: " + "  ".join(
            f"{a:g}:{np.mean([x['comp'][c] for x in acc[a]]):.3g}/{np.mean([x['pred_comp'][c] for x in acc[a]]):.3g}"
            for a in (0.1, 0.5, 1.0, 2.0, 4.0, 8.0, 12.0) if acc[a]))
    for key, name in (("rel_dev_off", "offdiag"), ("rel_dev_diag", "diag")):
        log(f"        rel. deviation from prediction, {name} part |E - E_pred|/|E| (median over seeds): " + "  ".join(
            f"{a:g}:{np.median([x[key] for x in acc[a]]):.3f}" for a in TARGETS if acc[a]))
    log("        cos(offdiag G, offdiag W0): " + "  ".join(
        f"{a:g}:{np.mean([x['cos_W0'] for x in acc[a]]):.2f}" for a in TARGETS if acc[a]))


# --------------------------------------------------------------------------------------------------- universality
def part_universality():
    checks = [0.1, 0.5, 1.0, 2.0, 4.0]
    out = []
    for seed in range(8):
        traj = {}
        for s in (1e-2, 1e-3, 1e-4):
            U0, V0 = init(seed, 16, s)
            traj[s] = flow_track(U0, V0, "factored", checks, 4.5)["snap"]
        for a in checks:
            G2, G3, G4 = traj[1e-2][a], traj[1e-3][a], traj[1e-4][a]
            out.append(dict(seed=seed, alpha=a, d_2_4=float(np.linalg.norm(G2 - G4) / np.linalg.norm(G4)),
                            d_3_4=float(np.linalg.norm(G3 - G4) / np.linalg.norm(G4)),
                            errors=[n_err(G2), n_err(G3), n_err(G4)]))
    for a in checks:
        L = [o for o in out if o["alpha"] == a]
        log(f"[universality] alpha={a:<4g} mean rel. distance to sigma=1e-4: sigma=1e-2 {np.mean([o['d_2_4'] for o in L]):.2e}, "
            f"sigma=1e-3 {np.mean([o['d_3_4'] for o in L]):.2e} | errors (8 seeds) sigma 1e-2/1e-3/1e-4: "
            f"{sum(o['errors'][0] for o in L)}/{sum(o['errors'][1] for o in L)}/{sum(o['errors'][2] for o in L)}")
    emit(part="universality", rows=out)


# -------------------------------------------------------------------------------------------------------- summary
def part_summary():
    """Aggregate the flows_run records of every out/q21_<param>_<H>_<sigma>.jsonl into one table."""
    import glob
    runs = {}
    for path in sorted(glob.glob(os.path.join(OUT, "q21_*_*_*.jsonl"))):
        for line in open(path):
            r = json.loads(line)
            if r.get("part") == "flows_run":
                runs.setdefault((r["param"], r["H"], r["sigma"]), []).append(r)
    log("[summary] alpha_clear = smallest alpha* with phi(G) > 0 on [alpha*, 12]; 'W0>0' = seeds whose amplified Gram "
        "W0 = (U0+V0)^T(U0+V0) already misselects (Phase-1); 'lin' = linear-response prediction")
    log(f"  {'flow':8s} {'H':>3s} {'sigma':>6s} {'seeds':>5s} {'W0>0':>5s} {'clear med':>9s} {'q90':>6s} {'max':>6s} "
        f"{'#>12':>4s} | {'lin med':>7s} {'lin max':>7s} | {'sim/lin med':>11s} {'[q10, q90]':>14s} | {'clear/s^2 med':>13s}")
    fits = []
    for key in sorted(runs, key=lambda k: (k[0] != "factored", k[2] if k[0] == "direct" else 0, k[1], k[2])):
        param, H, s = key
        R = runs[key]
        if param == "factored" and s < 0.05:          # small-init limit: seeds whose W0 is error-free clear at alpha -> 0
            sel = [r for r in R if r["W0_errors"] > 0]
        else:
            sel = R
        a = np.array([r["alpha_clear"] for r in sel], dtype=float)
        p = np.array([r["pred_alpha_clear"] for r in sel], dtype=float)
        fin = np.isfinite(a)
        ratio = a[fin & (p > 0)] / p[fin & (p > 0)]
        q = lambda v, t: float(np.quantile(v, t)) if len(v) else float("nan")
        rec = dict(part="summary", param=param, H=H, sigma=s, seeds=len(R), W0_err_seeds=sum(r["W0_errors"] > 0 for r in R),
                   used=len(sel), clear_median=q(a[fin], .5), clear_q90=q(a[fin], .9), clear_max=q(a[fin], 1),
                   not_cleared=int((~fin).sum()), lin_median=q(p, .5), lin_max=q(p, 1), ratio_median=q(ratio, .5),
                   ratio_q10=q(ratio, .1), ratio_q90=q(ratio, .9), clear_over_s2_median=q(a[fin], .5) / s ** 2)
        if param == "factored" and s < 0.05:          # empirical law alpha_clear ~ c log(rho0), rho0 = W0's worst column ratio
            fit = [r for r in sel if np.isfinite(r["alpha_clear"]) and r["rho0"] > 1]
            y = np.array([r["alpha_clear"] for r in fit])
            yl = np.array([r["pred_alpha_clear"] for r in fit])
            x = np.log([r["rho0"] for r in fit])
            rec.update(logrho_n=len(fit), logrho_spearman=float(stats.spearmanr(y, x)[0]), logrho_c=float(y @ x / (x @ x)),
                       logrho_resid_median=float(np.median(np.abs(y - (y @ x / (x @ x)) * x) / y)),
                       logrho_c_linear=float(yl @ x / (x @ x)), logrho_spearman_linear=float(stats.spearmanr(yl, x)[0]))
        emit(**rec)
        log(f"  {param:8s} {H:3d} {s:6g} {len(R):5d} {rec['W0_err_seeds']:5d} {rec['clear_median']:9.3f} "
            f"{rec['clear_q90']:6.3f} {rec['clear_max']:6.3f} {rec['not_cleared']:4d} | {rec['lin_median']:7.3f} "
            f"{rec['lin_max']:7.3f} | {rec['ratio_median']:11.3f} [{rec['ratio_q10']:5.3f}, {rec['ratio_q90']:5.3f}] | "
            + (f"{rec['clear_over_s2_median']:13.2f}" if param == "direct" else f"{'':13s}"))
        if "logrho_c" in rec:
            fits.append(rec)
    log("[summary] empirical law alpha_clear ~ c * log(rho0), rho0 = max_j sum_{k!=j}|W0_kj| / W0_jj "
        "(factored, small init, seeds with rho0 > 1); the law is an observation, not a derived result")
    log("  H    n  spearman  c (least squares through 0)  median |resid|/alpha_clear  |  linear prediction: spearman, c")
    for r in fits:
        log(f"  {r['H']:2d} {r['logrho_n']:4d}  {r['logrho_spearman']:8.3f}  {r['logrho_c']:27.3f}  {r['logrho_resid_median']:26.3f}  |  "
            f"{r['logrho_spearman_linear']:.3f}, {r['logrho_c_linear']:.3f}")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "colformula":
        part_colformula()
    elif cmd == "phase1":
        part_phase1()
    elif cmd == "rates":
        part_rates()
    elif cmd == "flows":
        part_flows(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]) if len(sys.argv) > 5 else 32)
    elif cmd == "universality":
        part_universality()
    elif cmd == "summary":
        part_summary()
    else:
        raise SystemExit(__doc__)
