#!/usr/bin/env python3
"""Q101: make L3-L4 a theorem.  Finite-sample max-margin limits of the pilot task (gamma = 0), the k threshold,
and the link to Proposition C.

Notation (as in X101): training row X = z_q (z_q - z_n)^T with z in {-1/2, 1/2}^8, so <X, I> = d/2 where
d = |q xor n| >= 2 (n differs from q in both groups).  "Hardest layer" = rows with d = 2 (one bit flipped in each
group); I has margin exactly 1 on them and margin d/2 > 1 on every other row.  K = cone{X_i : d_i = 2, sampled}.

Claims checked here (derivations in review/q101/q101-theory.md):
  Thm A  (exact sandwich)   for P = Sym G > 0, A = Skew G:
             tr G <= ||G||_* <= tr G + 1/2 tr(A^T P^-1 A),
         second-order coefficient sum_{i<j} 2 At_ij^2 / (p_i + p_j) (At: A in the eigenbasis of P), and
         polar(G) = I + Omega + O(A^2), Omega_ij = 2 At_ij / (p_i + p_j).
  Thm B  (threshold)        G_F = I  <=>  I in K  <=>  min ||G||_* = 8 (I is a nuclear max-margin point).
         If I in relint K and K spans the 63-dim complement of T, the nuclear optimal set is the segment I + bT,
         |b| <= 1 (the population result C13; erratum E2), whatever the sample.
  Thm B1 (Frobenius below threshold)  if P_K(I) satisfies the d >= 3 constraints, G_F = P_K(I); always
         ||G_F - I||_F^2 <= 8 - ||G_F||_F^2  (margin-normalised G_F).  No such bound holds for G_*.
  Wendel  P(I in relint K) ~ P(Bin(N - 1, 1/2) >= D'), D' = 62 (affine dimension of the hardest layer).
  Thm C  (regime (i) residual, generalised Proposition C)  if I in relint K, the hardest-layer residual
         Y_* = argmin_{Y in V} sum_{i: d_i = 2} exp(-<X_i, Y>) exists (V = span(K) minus I, T); the direct flow
         has P_V(G - alpha I) -> Y_* exponentially fast, the balanced factored flow has
             alpha * (P_V(G - alpha I) - Y_*) -> Kc^-1 P_V Sym(Y_*),   Kc = 8 Cov_w(X) on V, w_i ~ exp(-<X_i, Y_*>).
         With the report's population (gamma > 0) the 15/51 entries of Y_* are lambda E_15 and this is C6's 4 lambda / (5 alpha)
         (full Y_* = Pi[lambda E_15 + log(1 - gamma^2) E_55], erratum E7; the e2 computed in part flows omits
         -Pi(S^2 + A^2/2), erratum E5 -- see q101_crosscheck.py second).

Parts
  bounds            Thm A on random matrices (exact sandwich, second-order coefficient, polar first order)
  cone              P(I in relint K): i.i.d. draws of N hardest rows, and the pilot sampling for k = 1..24
                    (seeds 100-299), against Wendel
  solve k [k ...]   seeds 100-131: G_F, G_* (certified solvers of q22_maxmargin), P_K(I), Thm B / B1 checks, errors,
                    displacement anatomy, tight constraints per layer
  flows k [seeds]   Thm C: Y_*, Kc, and direct / factored flows from alpha_0 I (balanced, isotropic) to alpha = 64
  summary           tables from out/q101_solve_k*.jsonl and out/q101_flows_k*.jsonl
Usage: python -I q101_threshold.py PART [args]   (JSON lines to stdout, tables to stderr)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import linprog, nnls
from scipy.stats import binom

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "out")
sys.path.insert(0, os.path.join(HERE, "..", "pilot"))
from q9_pilot_check import OFF, margins, n_err  # noqa: E402
from q22_gd import pilot_draws, rows  # noqa: E402
from q22_maxmargin import solve_seed  # noqa: E402

I8 = np.eye(8)
I64 = I8.ravel()
T8 = np.diag([1.0] * 4 + [-1.0] * 4)
SEEDS = list(range(100, 132))
DPRIME = 62


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def emit(**kw):
    print(json.dumps(kw, default=float), flush=True)


def layer(X):
    return np.rint(2 * X[:, ::9].sum(1)).astype(int)        # d = 2 <X, I>


def sym(M):
    return (M + M.T) / 2


def skew(M):
    return (M - M.T) / 2


def nuc(M):
    return float(np.linalg.svd(M, compute_uv=False).sum())


def wendel(N, D=DPRIME):
    return float(binom.sf(D - 1, N - 1, 0.5)) if N >= 1 else 0.0


def proj_cone(X2):
    """P_K(I) by NNLS and the distance from I to K."""
    lam, res = nnls(X2.T, I64, maxiter=50 * len(X2))
    return (X2.T @ lam).reshape(8, 8), float(res), lam


def relint_margin(X2):
    """max t s.t. sum lam_i X_i = I, lam_i >= t, t <= 1  (> 0 iff I in relint K; -inf if I not in K)."""
    n = len(X2)
    c = np.zeros(n + 1)
    c[-1] = -1.0
    A_eq = np.hstack([X2.T, np.zeros((64, 1))])
    A_ub = np.hstack([-np.eye(n), np.ones((n, 1))])
    r = None
    for m in ("highs", "highs-ipm", "highs-ds"):
        r = linprog(c, A_ub=A_ub, b_ub=np.zeros(n), A_eq=A_eq, b_eq=I64,
                    bounds=[(0, None)] * n + [(None, 1.0)], method=m)
        if r.status == 2:
            return -np.inf
        if r.status == 0:
            return float(-r.fun)
    raise RuntimeError(r.message)


def anatomy(G):
    """G margin-normalised.  c = tr/8; relative sizes of the symmetric traceless S (split diagonal / off) and A."""
    c = np.trace(G) / 8
    S = sym(G) - c * I8
    A = skew(G)
    bT = np.sum(S * T8) / 8
    Sd = np.diag(np.diag(S)) - bT * T8
    So = S - np.diag(np.diag(S))
    col = (np.abs(G) * OFF).sum(0) / np.diag(G)
    return dict(c=c, S_rel=np.linalg.norm(S) / (np.sqrt(8) * c), A_rel=np.linalg.norm(A) / (np.sqrt(8) * c),
                T_coef=bT / c, Sdiag_rel=np.linalg.norm(Sd) / (np.sqrt(8) * c),
                Soff_rel=np.linalg.norm(So) / (np.sqrt(8) * c), disp_rel=np.linalg.norm(G / c - I8) / np.sqrt(8),
                col_ratio_max=float(col.max()), errors=n_err(G))


# ----------------------------------------------------------------------------------------------- bounds (Thm A)
def part_bounds():
    rng = np.random.default_rng(101)
    worst_lo = worst_hi = np.inf
    ratios, pol = [], []
    for trial in range(4000):
        Q = np.linalg.qr(rng.standard_normal((8, 8)))[0]
        p = np.exp(rng.uniform(-1.5, 1.5, 8))
        P = Q @ np.diag(p) @ Q.T
        B = rng.standard_normal((8, 8))
        A = skew(B) * 10 ** rng.uniform(-3, 0.5)
        G = P + A
        n_, lo = nuc(G), np.trace(P)
        hi = lo + 0.5 * np.trace(A.T @ np.linalg.solve(P, A))
        worst_lo = min(worst_lo, n_ - lo)
        worst_hi = min(worst_hi, hi - n_)
        At = Q.T @ A @ Q
        q2 = sum(2 * At[i, j] ** 2 / (p[i] + p[j]) for i in range(8) for j in range(i + 1, 8))
        a = np.linalg.norm(A, 2) / p.min()
        if a < 0.05:
            ratios.append(((n_ - lo) - q2) / (a ** 4 * p.min()))
            Uu, _, Vt = np.linalg.svd(G)
            Om = Q @ (np.array([[2 * At[i, j] / (p[i] + p[j]) for j in range(8)] for i in range(8)])) @ Q.T
            pol.append(np.linalg.norm(Uu @ Vt - I8 - Om) / a ** 2)
    # symmetric PSD: exactly the trace, whatever S
    S = sym(rng.standard_normal((8, 8)))
    S -= np.trace(S) / 8 * I8
    S *= 0.9 / abs(np.linalg.eigvalsh(S).min())
    flat = abs(nuc(I8 + S) - 8.0)
    emit(part="bounds", trials=4000, min_nuc_minus_trace=worst_lo, min_upper_minus_nuc=worst_hi,
         second_order_remainder_over_a4=[float(np.min(ratios)), float(np.max(ratios))], n_small=len(ratios),
         polar_remainder_over_a2_max=float(np.max(pol)), flat_S_check=flat)
    log(f"[bounds] 4000 random (P > 0, A skew): min(||G||_* - trG) = {worst_lo:.2e} (>= 0), "
        f"min(upper - ||G||_*) = {worst_hi:.2e} (>= 0)")
    log(f"[bounds] small A (|A|/p_min < 0.05, n = {len(ratios)}): (||G||_* - trG - q2) / (a^4 p_min) in "
        f"[{np.min(ratios):.3f}, {np.max(ratios):.3f}];  |polar - I - Omega| / a^2 <= {np.max(pol):.3f}")
    log(f"[bounds] ||I + S||_* - 8 = {flat:.1e} for a traceless S with lambda_min(I + S) = 0.1")


# ------------------------------------------------------------------------------------------------- cone (Wendel)
def part_cone():
    allX = rows(0, 225, None)
    pop2 = allX[layer(allX) == 2]
    dist = np.unique(pop2, axis=0)
    Dp = int(np.linalg.matrix_rank(dist - dist[0]))
    null = np.linalg.svd(dist)[2][np.linalg.matrix_rank(dist):]
    emit(part="cone_span", distinct=len(dist), rank=int(np.linalg.matrix_rank(dist)), affine_dim=Dp,
         null_is_T=bool(len(null) == 1 and abs(abs(null[0] @ T8.ravel()) / np.sqrt(8) - 1) < 1e-12),
         mean_is_I=bool(np.allclose(pop2.mean(0), I64 / 8)))
    log(f"[cone] hardest layer: {len(pop2)} rows, {len(dist)} distinct, rank {np.linalg.matrix_rank(dist)}, "
        f"affine dim D' = {Dp}; null space = T; mean = I/8")
    for n in (2, 3, 4, 5):               # extrapolation check: hardest layer of two groups of n bits spans T^perp
        from itertools import product as _p
        zs = np.array(list(_p((-0.5, 0.5), repeat=2 * n)))
        Xn = []
        for z in zs:
            for a in range(n):
                for b in range(n, 2 * n):
                    zn = z.copy()
                    zn[[a, b]] *= -1
                    Xn.append(np.outer(z, z - zn).ravel())
        Xn = np.unique(np.array(Xn), axis=0)
        Tn = np.diag([1.0] * n + [-1.0] * n).ravel()
        r = int(np.linalg.matrix_rank(Xn))
        kc = 2 * (4 * n * n - 2) * (2 ** n - 1) ** 2 / (4 ** n * n * n)
        emit(part="cone_span_n", n=n, rank=r, expected=4 * n * n - 1, T_orth=bool(abs(Xn @ Tn).max() < 1e-12),
             k_c_wendel=kc)
        log(f"[cone] n = {n}: hardest-layer rank {r} (4n^2 - 1 = {4 * n * n - 1}), all rows orthogonal to T: "
            f"{abs(Xn @ Tn).max() < 1e-12};  Wendel k_c = 2 D' (2^n - 1)^2 / (4^n n^2) = {kc:.2f}")
    rng = np.random.default_rng(7)
    log("[cone] i.i.d. hardest rows: N, P(I in relint K), Wendel(N), Wendel(N distinct)")
    for N in (90, 100, 110, 115, 120, 124, 128, 132, 140, 150, 160, 180, 200):
        hit, nd = [], []
        for _ in range(400):
            Xs = pop2[rng.integers(0, len(pop2), N)]
            u = np.unique(Xs, axis=0)
            nd.append(len(u))
            hit.append(relint_margin(u) > 1e-9)
        pw_d = np.mean([wendel(n) for n in nd])
        emit(part="cone_iid", N=N, trials=400, p_cone=float(np.mean(hit)), wendel=wendel(N), wendel_distinct=pw_d,
             mean_distinct=float(np.mean(nd)))
        log(f"   N={N:4d}  P={np.mean(hit):.3f}  Wendel={wendel(N):.3f}  Wendel(distinct, mean {np.mean(nd):.1f})"
            f"={pw_d:.3f}")
    log("[cone] pilot sampling, seeds 100-299: k, N2 (mean), P(I in relint K), Wendel avg (distinct rows)")
    for k in (1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 16, 24):
        N2, nd, hit, dists = [], [], [], []
        for s in range(100, 300):
            _, base_neg, _ = pilot_draws(s, 16)
            X = rows(s, k, base_neg)
            X2 = X[layer(X) == 2]
            u = np.unique(X2, axis=0)
            N2.append(len(X2))
            nd.append(len(u))
            hit.append(relint_margin(u) > 1e-9)
            dists.append(proj_cone(u)[1])
        rec = dict(part="cone_pilot", k=k, seeds=200, N2_mean=float(np.mean(N2)), N2_min=int(np.min(N2)),
                   N2_max=int(np.max(N2)), distinct_mean=float(np.mean(nd)), p_cone=float(np.mean(hit)),
                   wendel_distinct=float(np.mean([wendel(n) for n in nd])),
                   dist_I_K_median=float(np.median(dists)), dist_I_K_q90=float(np.quantile(dists, 0.9)))
        emit(**rec)
        log(f"   k={k:3d}  N2 {rec['N2_mean']:6.1f} [{rec['N2_min']},{rec['N2_max']}]  P={rec['p_cone']:.3f}  "
            f"Wendel={rec['wendel_distinct']:.3f}  dist(I,K) median {rec['dist_I_K_median']:.3f}")


# ------------------------------------------------------------------------------------------------ solve (Thm B)
def part_solve(ks):
    for k in ks:
        for s in SEEDS:
            _, base_neg, _ = pilot_draws(s, 16)
            X = rows(s, k, base_neg)
            L = layer(X)
            X2 = np.unique(X[L == 2], axis=0)
            PK, dIK, _ = proj_cone(X2)
            rel_t = relint_margin(X2)
            pk_feas = float((X @ PK.ravel()).min())
            nm, fm, uq = solve_seed(X, polish=True)
            Gf = fm["G"] / (X @ fm["G"].ravel()).min()
            Gs = nm["G"] / (X @ nm["G"].ravel()).min()
            mf, ms = X @ Gf.ravel(), X @ Gs.ravel()
            P, A = sym(Gs), skew(Gs)
            lmin = float(np.linalg.eigvalsh(P).min())
            upper = np.trace(Gs) + 0.5 * np.trace(A.T @ np.linalg.solve(P, A)) if lmin > 0 else float("nan")
            rec = dict(part="solve", k=k, seed=s, n_rows=len(X), N2=int((L == 2).sum()), N2_distinct=len(X2),
                       dist_I_K=dIK, relint_t=rel_t, cone=bool(dIK < 1e-9), PK_min_margin=pk_feas,
                       PK_feasible=bool(pk_feas > 1 - 1e-9), dist_GF_PK=float(np.linalg.norm(Gf - PK)),
                       dist_GF_I=float(np.linalg.norm(Gf - I8)), fro2_GF=float(np.sum(Gf ** 2)),
                       B1_slack=float(8 - np.sum(Gf ** 2) - np.sum((Gf - I8) ** 2)),
                       nuc_value=nuc(Gs), nuc_gap=float(8 - nuc(Gs)), nuc_cert_gap=nm["rel_gap"],
                       fro_cert_gap=fm["rel_gap"], nuc_unique=bool(uq["unique"]),
                       dist_Gs_I=float(np.linalg.norm(Gs - I8)), dist_Gs_GF=float(np.linalg.norm(Gs - Gf)),
                       sym_lmin_rel=lmin / (np.trace(Gs) / 8), trace_Gs=float(np.trace(Gs)), upper_Gs=float(upper),
                       tight_F={int(d): int(((np.abs(mf - 1) < 1e-6) & (L == d)).sum()) for d in range(2, 9)},
                       tight_N={int(d): int(((np.abs(ms - 1) < 1e-5) & (L == d)).sum()) for d in range(2, 9)},
                       F=anatomy(Gf), N=anatomy(Gs), PK=anatomy(PK) if pk_feas > 0 else None,
                       G_F=Gf.round(10).tolist(), G_N=Gs.round(10).tolist())
            emit(**rec)
            log(f"  k={k:2d} seed {s}: N2 {rec['N2']:3d} cone {int(rec['cone'])} dist(I,K) {dIK:.3f} | G_F err "
                f"{rec['F']['errors']:3d} |G_F-I| {rec['dist_GF_I']:.3f} |G_F-P_K| {rec['dist_GF_PK']:.1e} "
                f"(P_K feas {int(rec['PK_feasible'])}) B1 slack {rec['B1_slack']:.2e} | G_* err {rec['N']['errors']:3d} "
                f"|G_*-I| {rec['dist_Gs_I']:.3f} 8-||G_*|| {rec['nuc_gap']:.2e} uniq {int(rec['nuc_unique'])}")


# ------------------------------------------------------------------------------------------------ flows (Thm C)
def residual(X2, cnt):
    """Y_* on V = span(X2) minus {I, T}: Newton on sum_i cnt_i exp(-<X_i, Y>) over the distinct hardest rows X2
    with their multiplicities cnt in the sample (z and -z give the same row); returns Y_*, basis B, Kc (on V)."""
    Pm = X2 - np.outer(X2 @ I64 / 8, I64)               # remove the I component (<X, I> = 1)
    U, sv, Vt = np.linalg.svd(Pm, full_matrices=False)
    B = Vt[sv > 1e-9 * sv[0]].T                           # 64 x dim V, orthonormal
    assert abs(B.T @ T8.ravel()).max() < 1e-9 and abs(B.T @ I64).max() < 1e-9
    Xb = X2 @ B
    y = np.zeros(B.shape[1])
    for it in range(200):
        w = cnt * np.exp(-(Xb @ y))
        g = -(w @ Xb)
        H = Xb.T @ (w[:, None] * Xb)
        step = np.linalg.solve(H, -g)
        dec = float(-g @ step)
        f0 = w.sum()
        t = 1.0
        while (cnt * np.exp(-(Xb @ (y + t * step)))).sum() > f0 - 0.25 * t * dec:
            t *= 0.5
        y = y + t * step
        if dec < 1e-26 * max(f0, 1.0):
            break
    w = cnt * np.exp(-(Xb @ y))
    wb = w / w.sum()
    m = wb @ Xb
    Kc = 8 * (Xb.T @ (wb[:, None] * Xb) - np.outer(m, m))
    stat = float(np.linalg.norm(8 * (wb @ X2) - I64))

    def quad(hv):   # second-order data term: F/f(Y_* + h) = I - Kc h + Q(h, h) + O(h^3),  Q = 4 kappa_3 (on V)
        u = Xb @ hv
        u = u - wb @ u
        return 4 * ((wb * u * u) @ (Xb - m))
    return (B @ y).reshape(8, 8), B, Kc, stat, it, quad


def part_flows(k, seeds):
    targets = [8.0, 16.0, 32.0, 64.0, 128.0, 256.0]
    a0, h = 0.5, 16
    for s in seeds:
        _, base_neg, _ = pilot_draws(s, 16)
        X = rows(s, k, base_neg)
        X2, cnt = np.unique(X[layer(X) == 2], axis=0, return_counts=True)
        t_rel = relint_margin(X2)
        if not t_rel > 1e-9:
            log(f"  seed {s}: I not in relint K -> regime (ii), skipped")
            emit(part="flows", k=k, seed=s, regime="ii", relint_t=t_rel)
            continue
        Ys, B, Kc, stat, nit, quad = residual(X2, cnt.astype(float))
        pred = (B @ np.linalg.solve(Kc, B.T @ sym(Ys).ravel())).reshape(8, 8)            # e1
        # e2 (e ~ e1/a + e2/a^2): Kc e2 = e1 + P_V Sym(e1) + Q(e1, e1)
        qv = quad(B.T @ pred.ravel())
        pred2 = (B @ np.linalg.solve(Kc, B.T @ (pred + sym(pred)).ravel() + qv)).reshape(8, 8)
        q_share = float(np.linalg.norm(np.linalg.solve(Kc, qv)) / np.linalg.norm(pred2))
        kc_eig = np.linalg.eigvalsh(Kc)
        U0 = np.zeros((h, 8))
        U0[:8] = np.sqrt(a0) * I8
        res = {}
        for param in ("direct", "factored"):
            out = flow_to_alpha(X, U0, U0.copy(), param, targets)
            for a, G in out.items():
                D = G - a * I8
                PV = (B @ (B.T @ D.ravel())).reshape(8, 8)
                e = PV - Ys
                qs = (B @ np.linalg.solve(Kc, B.T @ sym(D - np.trace(D) / 8 * I8).ravel())).reshape(8, 8) / a
                res.setdefault(param, {})[a] = dict(
                    dev=float(np.linalg.norm(e)), scaled_dev=float(a * np.linalg.norm(e)),
                    rel_err_pred=float(np.linalg.norm(a * e - pred) / np.linalg.norm(pred)),
                    rel_err_pred2=float(np.linalg.norm(a * e - pred - pred2 / a) / np.linalg.norm(pred)),
                    rel_err_qs=float(np.linalg.norm(e - qs) / np.linalg.norm(qs)),
                    cos_pred=float(np.sum(e * pred) / (np.linalg.norm(e) * np.linalg.norm(pred))),
                    T_coef=float(np.sum(D * T8) / 8), errors=n_err(G), Ystar_dist=float(np.linalg.norm(PV - Ys)))
        emit(part="flows", k=k, seed=s, regime="i", relint_t=t_rel, Ystar_norm=float(np.linalg.norm(Ys)),
             Ystar_sym_norm=float(np.linalg.norm(sym(Ys))), Ystar_stationarity=stat, newton_its=nit,
             pred_norm=float(np.linalg.norm(pred)), pred2_norm=float(np.linalg.norm(pred2)), quad_share_e2=q_share,
             Kc_eig=[float(kc_eig.min()), float(kc_eig.max())],
             dimV=int(B.shape[1]), res=res)
        log(f"  k={k} seed {s}: t={t_rel:.2e} |Y*|={np.linalg.norm(Ys):.3f} |Sym Y*|={np.linalg.norm(sym(Ys)):.3f} "
            f"|pred|={np.linalg.norm(pred):.3f} Kc in [{kc_eig.min():.3f},{kc_eig.max():.3f}] dimV {B.shape[1]}")
        for param in ("direct", "factored"):
            log("     " + param.ljust(9) + "  ".join(
                f"a={a:g}: |e| {r['dev']:.1e} rel {r['rel_err_pred']:.3f}/{r['rel_err_pred2']:.4f} "
                f"cos {r['cos_pred']:+.4f}" for a, r in res[param].items() if a >= 32))


def flow_to_alpha(X, U0, V0, param, targets):
    """Gradient flow of the mean logistic loss (as q22_maxmargin.flow_to) in tau = log(1 + t); exact
    alpha-crossing readouts (alpha = tr G / 8)."""
    h, n = U0.shape[0], len(X)
    m = h * 8

    def Gof(y):
        if param == "factored":
            return y[:m].reshape(h, 8).T @ y[m:].reshape(h, 8)
        return y.reshape(8, 8)

    def rhs(tau, y):
        G = Gof(y)
        z = X @ G.ravel()
        F = (np.exp(tau - np.logaddexp(0.0, z)) @ X).reshape(8, 8) / n
        if param == "factored":
            U, V = y[:m].reshape(h, 8), y[m:].reshape(h, 8)
            return np.concatenate([(V @ F.T).ravel(), (U @ F).ravel()])
        return F.ravel()

    events = []
    for j, a in enumerate(targets):
        ev = (lambda tau, y, a=a: np.trace(Gof(y)) / 8 - a)
        ev.direction = 1.0
        ev.terminal = (j == len(targets) - 1)
        events.append(ev)
    y0 = np.concatenate([U0.ravel(), V0.ravel()]) if param == "factored" else (U0.T @ V0).ravel()
    sol = solve_ivp(rhs, (0.0, 4000.0), y0, method="DOP853", rtol=1e-11, atol=1e-13, events=events)
    assert sol.status in (0, 1), sol.message
    return {a: Gof(ye[0]) for a, ye in zip(targets, sol.y_events) if len(ye)}


# ------------------------------------------------------------------------------------------------------ summary
def part_summary():
    recs = [json.loads(l) for f in sorted(glob.glob(os.path.join(OUT, "q101_solve_k*.jsonl"))) for l in open(f)]
    recs = [r for r in recs if r.get("part") == "solve"]
    ks = sorted({r["k"] for r in recs})
    log("[summary] Thm B / B1 checks and errors per k (32 seeds each)")
    log("   k  N2   cone  GF=I|cone  nucval=8|cone  GF=PK|PKfeas  B1min      | errors F (seeds)  errors N (seeds)"
        "  |G_F-I| med  |G_*-I| med  |G_*-G_F| med  colratio F/N med")
    for k in ks:
        R = [r for r in recs if r["k"] == k]
        cone = [r for r in R if r["cone"]]
        thmB_F = all((r["dist_GF_I"] < 1e-6) == r["cone"] for r in R)
        thmB_N = all((abs(r["nuc_gap"]) < 1e-4) == r["cone"] for r in R)
        pkf = [r for r in R if r["PK_feasible"]]
        b1 = all(r["dist_GF_PK"] < 1e-5 for r in pkf)
        rec = dict(part="summary", k=k, seeds=len(R), N2_mean=np.mean([r["N2"] for r in R]), n_cone=len(cone),
                   thmB_frobenius=thmB_F, thmB_nuclear=thmB_N, n_PK_feasible=len(pkf), B1_GF_equals_PK=b1,
                   B1_min_slack=min(r["B1_slack"] for r in R),
                   err_F=sum(r["F"]["errors"] for r in R), seeds_err_F=sum(r["F"]["errors"] > 0 for r in R),
                   err_N=sum(r["N"]["errors"] for r in R), seeds_err_N=sum(r["N"]["errors"] > 0 for r in R),
                   dGF_I=float(np.median([r["dist_GF_I"] for r in R])),
                   dGs_I=float(np.median([r["dist_Gs_I"] for r in R])),
                   dGs_GF=float(np.median([r["dist_Gs_GF"] for r in R])),
                   colF=float(np.median([r["F"]["col_ratio_max"] for r in R])),
                   colN=float(np.median([r["N"]["col_ratio_max"] for r in R])),
                   SoffF=float(np.median([r["F"]["Soff_rel"] for r in R])),
                   SoffN=float(np.median([r["N"]["Soff_rel"] for r in R])),
                   AF=float(np.median([r["F"]["A_rel"] for r in R])),
                   AN=float(np.median([r["N"]["A_rel"] for r in R])),
                   nucgap=float(np.median([r["nuc_gap"] for r in R])),
                   frogap=float(np.median([8 - r["fro2_GF"] for r in R])),
                   tightN=float(np.mean([sum(v for d, v in r["tight_N"].items() if int(d) >= 3) for r in R])),
                   tightF=float(np.mean([sum(v for d, v in r["tight_F"].items() if int(d) >= 3) for r in R])),
                   sym_pd_all=all(r["sym_lmin_rel"] > 0 for r in R),
                   sym_lmin_rel_min=min(r["sym_lmin_rel"] for r in R),
                   sandwich_ok=all(r["trace_Gs"] <= r["nuc_value"] + 1e-9 <= r["upper_Gs"] + 2e-9 for r in R),
                   A_term_share_max=max((r["nuc_value"] - r["trace_Gs"]) / r["nuc_value"] for r in R),
                   bound_tightness_min=min(((r["nuc_value"] - r["trace_Gs"]) / (r["upper_Gs"] - r["trace_Gs"]))
                                           if r["upper_Gs"] - r["trace_Gs"] > 1e-9 else 1.0 for r in R),
                   dGs_I_noncone=float(np.median([r["dist_Gs_I"] for r in R if not r["cone"]] or [np.nan])),
                   dGF_I_noncone=float(np.median([r["dist_GF_I"] for r in R if not r["cone"]] or [np.nan])),
                   Gs_on_segment_cone=all(abs(r["N"]["Soff_rel"]) + abs(r["N"]["A_rel"]) +
                                          abs(r["N"]["Sdiag_rel"]) < 1e-6 for r in R if r["cone"]))
        emit(**rec)
        log(f"  {k:2d} {rec['N2_mean']:5.1f} {len(cone):3d}/32  {str(thmB_F):5s}     {str(thmB_N):5s}        "
            f"{str(b1):5s} ({len(pkf):2d})  {rec['B1_min_slack']:.1e} | {rec['err_F']:5d} ({rec['seeds_err_F']:2d})"
            f"        {rec['err_N']:5d} ({rec['seeds_err_N']:2d})       {rec['dGF_I']:.3f}        {rec['dGs_I']:.3f}"
            f"        {rec['dGs_GF']:.3f}        {rec['colF']:.2f}/{rec['colN']:.2f}")
    log("   k  Thm A at G_*: Sym G_* > 0 (min lmin/c) | sandwich holds | A-term share of ||G_*||_* (max) | "
        "(nuc - tr)/(upper - tr) min | non-cone medians |G_F-I|, |G_*-I| | cone seeds: G_* in I + bT")
    for k in ks:
        R = [y for y in recs if y["k"] == k]
        log(f"  {k:2d}  {str(all(x['sym_lmin_rel'] > 0 for x in R)):5s} ({min(x['sym_lmin_rel'] for x in R):.3f})"
            f"            {str(all(x['trace_Gs'] <= x['nuc_value'] + 1e-9 <= x['upper_Gs'] + 2e-9 for x in R)):5s}"
            f"          {max((x['nuc_value'] - x['trace_Gs']) / x['nuc_value'] for x in R):.4f}"
            f"                          {min(((x['nuc_value'] - x['trace_Gs']) / (x['upper_Gs'] - x['trace_Gs'])) if x['upper_Gs'] - x['trace_Gs'] > 1e-9 else 1.0 for x in R):.3f}"
            f"                     {np.median([x['dist_GF_I'] for x in R if not x['cone']] or [np.nan]):.3f}, "
            f"{np.median([x['dist_Gs_I'] for x in R if not x['cone']] or [np.nan]):.3f}"
            f"          {all(abs(x['N']['Soff_rel']) + abs(x['N']['A_rel']) + abs(x['N']['Sdiag_rel']) < 1e-6 for x in R if x['cone'])}")
    log("   k  value gap: 8-|G_F|_F^2  8-|G_*|_*  | S_off rel F/N   A rel F/N   | tight d>=3 rows F/N")
    for k in ks:
        R = [r for r in recs if r["k"] == k]
        log(f"  {k:2d}       {np.median([8 - r['fro2_GF'] for r in R]):.3e}   {np.median([r['nuc_gap'] for r in R]):.3e}"
            f"  |  {np.median([r['F']['Soff_rel'] for r in R]):.3f}/{np.median([r['N']['Soff_rel'] for r in R]):.3f}"
            f"    {np.median([r['F']['A_rel'] for r in R]):.3f}/{np.median([r['N']['A_rel'] for r in R]):.3f}"
            f"    |  {np.mean([sum(v for d, v in r['tight_F'].items() if int(d) >= 3) for r in R]):.1f}/"
            f"{np.mean([sum(v for d, v in r['tight_N'].items() if int(d) >= 3) for r in R]):.1f}")
    fl = [json.loads(l) for f in sorted(glob.glob(os.path.join(OUT, "q101_flows_k*.jsonl"))) for l in open(f)]
    fl = [r for r in fl if r.get("part") == "flows"]
    if not fl:
        return
    log("[summary] Thm C per k (regime (i) seeds only).  direct: |P_V D - Y*|;  factored: relative error of "
        "alpha (P_V D - Y*) against e1 (1 term) and e1 + e2/alpha (2 terms), e1 = Kc^-1 P_V Sym Y*")
    for k in sorted({r["k"] for r in fl}):
        R = [r for r in fl if r["k"] == k and r["regime"] == "i"]
        n2 = sum(r["k"] == k and r["regime"] == "ii" for r in fl)
        yn = [r["Ystar_norm"] for r in R]
        km = [r["Kc_eig"][0] for r in R]
        log(f"  k={k:2d}: regime (i) {len(R)}/{len(R) + n2} seeds;  |Y*| median {np.median(yn):.2f} max "
            f"{np.max(yn):.1f};  lambda_min(Kc) median {np.median(km):.3f} min {np.min(km):.4f}")
        for a in ("32.0", "64.0", "128.0", "256.0"):
            g = lambda p, key: np.array([r["res"][p][a][key] for r in R])
            dd, f1, f2, cc = g("direct", "dev"), g("factored", "rel_err_pred"), g("factored", "rel_err_pred2"), \
                g("factored", "cos_pred")
            emit(part="summary_flows", k=k, alpha=float(a), seeds=len(R), Ystar_median=float(np.median(yn)),
                 Kc_min_median=float(np.median(km)), direct_dev_median=float(np.median(dd)),
                 direct_dev_max=float(np.max(dd)), rel1_median=float(np.median(f1)), rel1_max=float(np.max(f1)),
                 rel2_median=float(np.median(f2)), rel2_max=float(np.max(f2)), cos_min=float(np.min(cc)))
            log(f"     alpha={float(a):5.0f}  direct median {np.median(dd):.1e} max {np.max(dd):.1e}  |  factored 1-term "
                f"median {np.median(f1):.3f} max {np.max(f1):.3f};  2-term median {np.median(f2):.4f} max "
                f"{np.max(f2):.3f};  cos min {np.min(cc):+.4f}")
        corr = np.corrcoef(np.log(yn), np.log(km))[0, 1] if len(R) > 2 else float("nan")
        emit(part="summary_flows_k", k=k, corr_log_Ystar_log_Kcmin=float(corr))
        log(f"     corr(log |Y*|, log lambda_min(Kc)) = {corr:+.3f}")


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "bounds"
    if part == "bounds":
        part_bounds()
    elif part == "cone":
        part_cone()
    elif part == "solve":
        part_solve([int(a) for a in sys.argv[2:]] or [1])
    elif part == "flows":
        part_flows(int(sys.argv[2]), [int(a) for a in sys.argv[3:]] or SEEDS[:8])
    elif part == "summary":
        part_summary()
    else:
        raise SystemExit(__doc__)
