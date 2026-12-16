#!/usr/bin/env python3
"""Q22 / X101: is the persistent, init-independent part of the factored-flow misselections the generalization
deficit of the finite-sample nuclear-norm max-margin solution?

Background. On separable data the direct flow G' = F converges in direction to the Frobenius max-margin solution
    G_F = argmin ||G||_F  s.t.  <G, X_i> >= 1 for every training comparison i          (Soudry et al. 2018)
and the factored flow (G = U^T V, U' = V F^T, V' = U F) converges in direction to a KKT point of
min ||U||^2 + ||V||^2 s.t. margins >= 1 (Lyu & Li 2020; Ji & Telgarsky 2020), a stationary point of
    G_* = argmin ||G||_*  s.t.  <G, X_i> >= 1.
Conjecture (04 §3.6, Q22): the factored misselections that persist and grow with alpha are those of G_*, and G_*
generalizes worse than G_F on the untrained single-bit tests.

Solvers (numpy only; every solution comes with a certificate):
  nuclear    dual barrier path following on  max 1'lam  s.t. ||M(lam)||_op <= 1, lam >= 0,  M(lam) = sum lam_i X_i,
             barrier log det [[I, -M], [-M^T, I]] + sum log lam_i, damped Newton (self-concordant), Hessian
             X Phi X^T + diag(1/lam^2) solved by Woodbury (Phi is 64 x 64).  Primal from the central path:
             G = 2 R12 / t with R = S^-1.  Certificate: G / (min margin) is feasible -> upper bound ||.||_*;
             lam / ||M(lam)||_op is dual feasible -> lower bound.  Forming (I - M^T M)^-1 loses ~eps*t relative
             accuracy, so the path stops at the last well-centred t (~1e7, relative gap ~1e-5); the primal point is then
             polished by Burer-Monteiro SLSQP (U, V 8x8) and re-certified with the same dual bound (gap ~2e-6).
             Uniqueness: optimal G must be P_r W Q_r^T with W >= 0 (P_r, Q_r: the sigma = 1 singular spaces of the
             optimal dual M); G_* is unique if the tight constraints pin W.
  frobenius  the same path following on  max 1'lam - |X^T lam|^2 / 2,  then an exact active-set polish (gap ~1e-11).
Parts
  selftest       derivative / Phi checks and small random problems against scipy SLSQP
  solve k [...]  per seed 100-131: G_F and G_* of the pilot's training set with k negatives per query (k = 1 is
                 the pilot's sample, nested samples as in q22_gd.py); single-bit test errors, certificates,
                 uniqueness, structure.  k = 225 (all eligible negatives, solved once) is slow and is not needed: it is
                 the report's gamma = 0 population, where C5 gives G_F = I and the nuclear set I + bT (no errors).
  flow [k]       k = 1 by default: factored flow (H = 16: pilot / whitened / symmetric init; H = 32: symmetric init) and the
                 direct flow, pushed to alpha = 128; errors, distance and off-diagonal cosine to G_F and G_*
  anatomy        k = 1 (reads out/q22_mm_solve_k1.jsonl): which parts of G_* / G_F carry the errors; share of
                 G_* - G_F in each block; weighted Frobenius max margin with weight w on the symmetric traceless part
                 (w = 1 is G_F; the second-order expansion says the nuclear norm is the w -> 0 end near G = cI)
Usage: python -I q22_maxmargin.py {selftest | solve k [k ...] | flow [k] | anatomy}   (JSON lines to stdout, tables to
stderr).  Outputs used in the write-up (review/agents/mac-claude.md, X101): out/q22_mm_selftest.txt,
out/q22_mm_solve_k1.jsonl, out/q22_mm_solve_k2k4.jsonl, out/q22_mm_solve_k16.jsonl, out/q22_mm_flow.jsonl (k = 1),
out/q22_mm_flow_k2.jsonl, out/q22_mm_flow_k4.jsonl, out/q22_mm_anatomy.jsonl, and the matching *.txt summaries.
Runtime: selftest ~1 min, solve 1 ~1 min, solve 16 ~3 min, flow ~5 min per k, anatomy < 1 min.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import json
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize, nnls

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from q9_pilot_check import OFF, SEEDS, init_variant, margins, n_err  # noqa: E402
from q22_gd import pilot_draws, rows  # noqa: E402

I8 = np.eye(8)
FLOW_TARGETS = [8.0, 16.0, 32.0, 64.0, 128.0]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def nucnorm(G):
    return float(np.linalg.svd(G, compute_uv=False).sum())


def cos(a, b):
    a, b = np.ravel(a), np.ravel(b)
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


# ----------------------------------------------------------------------------- nuclear-norm max margin
def _resolvent(M):
    """R = S^-1 for S = [[I, -M], [-M^T, I]]; raises LinAlgError unless ||M|| < 1."""
    c = cho_factor(I8 - M.T @ M)
    R22 = cho_solve(c, I8)
    R12 = M @ R22
    R11 = I8 + R12 @ M.T                      # (I - M M^T)^-1 = I + M (I - M^T M)^-1 M^T
    logdet = 2.0 * np.log(np.diag(c[0])).sum()
    return R11, R12, R22, logdet


def _phi(R11, R12, R22):
    """Phi[(a,b),(c,d)] = tr(R B_ab R B_cd), B_ab = [[0, e_a e_b^T], [e_b e_a^T, 0]] (row-major index 8a+b)."""
    return (2 * np.einsum("ac,bd->abcd", R11, R22) + 2 * np.einsum("ad,cb->abcd", R12, R12)).reshape(64, 64)


def _feasible_nuc(lam, X):
    if not np.all(lam > 0):
        return False
    try:
        _resolvent((lam @ X).reshape(8, 8))
        return True
    except np.linalg.LinAlgError:
        return False


def _newton_solve(Y, d, g):
    """(Y Y^T + diag(1/d)) x = g  by Woodbury."""
    dg = d * g
    A = np.eye(Y.shape[1]) + Y.T @ (d[:, None] * Y)
    return dg - d * (Y @ np.linalg.solve(A, Y.T @ dg))


def nuclear_mm(X, rel_gap=1e-8, mu=10.0, t_cap=1e9):
    """Path following until the barrier gap (n+16)/t < rel_gap * objective, or until centering stops converging
    (forming (I - M^T M)^-1 loses ~eps*t relative accuracy, so very large t is not usable). The returned solution is
    the last well-centred point; the certificate below is valid regardless."""
    n = len(X)
    lam = np.full(n, 0.5 / np.linalg.norm((np.ones(n) @ X).reshape(8, 8), 2))
    t = (n + 16) / lam.sum()
    steps, path = 0, []
    while True:
        ok = False
        lam_try = lam.copy()
        for _ in range(1000 if path else 5000):         # the first centring starts far from the path
            R11, R12, R22, _ = _resolvent((lam_try @ X).reshape(8, 8))
            g = t - 2.0 * (X @ R12.ravel()) + 1.0 / lam_try
            Y = X @ np.linalg.cholesky(_phi(R11, R12, R22))
            delta = _newton_solve(Y, lam_try ** 2, g)
            dec2 = float(g @ delta)
            steps += 1
            if dec2 < 0:                          # Hessian solve no longer accurate: stop at the previous t
                break
            if dec2 < 1e-9:
                ok = True
                break
            s = 1.0 if dec2 < 0.0625 else 1.0 / (1.0 + np.sqrt(dec2))
            while not _feasible_nuc(lam_try + s * delta, X):
                s *= 0.5
            lam_try = lam_try + s * delta
        if not ok:
            break
        lam = lam_try
        R11, R12, R22, _ = _resolvent((lam @ X).reshape(8, 8))
        G = 2.0 * R12 / t
        path.append((t, G / (X @ G.ravel()).min()))
        if (n + 16) / t < rel_gap * lam.sum() or t * mu > t_cap:
            break
        t *= mu
    t, G = path[-1]
    M = (lam @ X).reshape(8, 8)
    smax = np.linalg.norm(M, 2)
    ub, lb = nucnorm(G), lam.sum() / smax
    return dict(G=G, lam=lam / smax, ub=ub, lb=lb, rel_gap=(ub - lb) / ub, t=t, newton_steps=steps,
                path_errors=[(float(tt), n_err(GG)) for tt, GG in path if tt >= 1e3],
                path_shift=float(np.linalg.norm(path[-1][1] - path[-2][1]) / np.linalg.norm(G)) if len(path) > 1 else None)


def polish_nuclear(G, X, lb):
    """Burer-Monteiro SLSQP (min (|U|^2+|V|^2)/2 s.t. margins >= 1, U, V 8x8) warm-started from the barrier point;
    the barrier's dual bound lb certifies the result."""
    P, sv, Qt = np.linalg.svd(G)
    x0 = np.concatenate([(np.sqrt(sv)[:, None] * P.T).ravel(), (np.sqrt(sv)[:, None] * Qt).ravel()])
    act = np.flatnonzero(X @ G.ravel() < 1.5)
    Xa = X[act]
    Xa3 = Xa.reshape(-1, 8, 8)

    def con(p):
        return Xa @ (p[:64].reshape(8, 8).T @ p[64:].reshape(8, 8)).ravel() - 1.0

    def jac(p):
        U, V = p[:64].reshape(8, 8), p[64:].reshape(8, 8)
        return np.hstack([np.einsum("kb,iab->ika", V, Xa3).reshape(len(Xa), 64),
                          np.einsum("ka,iab->ikb", U, Xa3).reshape(len(Xa), 64)])

    r = minimize(lambda p: 0.5 * p @ p, x0, jac=lambda p: p, constraints=[dict(type="ineq", fun=con, jac=jac)],
                 method="SLSQP", options=dict(maxiter=2000, ftol=1e-15))
    Gp = r.x[:64].reshape(8, 8).T @ r.x[64:].reshape(8, 8)
    mmin = (X @ Gp.ravel()).min()
    if not mmin > 0.5:                          # polish failed; keep the barrier point
        return G, np.inf, np.inf, False, int(r.nit)
    Gp = Gp / mmin
    ub = nucnorm(Gp)
    return Gp, ub, (ub - lb) / ub, bool(r.success), int(r.nit)


def nuclear_uniqueness(G, lam, X, tight_tol=1e-6):
    """If G is optimal and has full rank, any dual certificate must be M = P Q^T (the polar factor of G), so the optimal
    set is {P W Q^T : W >= 0 symmetric, <P W Q^T, X_i> = 1 where lam_i > 0, >= 1 elsewhere}.  G is the unique optimum
    if the linear forms W -> <W, sym(P^T X_i Q)> of the tight constraints span Sym(8) (36 dims) and the tight
    constraints carry positive multipliers (strict complementarity).  Reports the spectrum gap of the form matrix
    (sigma_36 / sigma_1) and the smallest multiplier on the tight set relative to the largest."""
    P, sv, Qt = np.linalg.svd(G)
    full_rank = bool(sv.min() > 1e-6 * sv.max())
    m = X @ G.ravel()
    tight = np.flatnonzero(m - 1 < tight_tol)
    iu = np.triu_indices(8)
    A = np.array([(((B + B.T) / 2) * (2 - np.eye(8)))[iu] for B in (P.T @ X[i].reshape(8, 8) @ Qt.T for i in tight)])
    s = np.linalg.svd(A, compute_uv=False) if len(tight) else np.zeros(1)
    s36 = float(s[35] / s[0]) if len(s) >= 36 else 0.0
    rank = int((s > 1e-9 * s[0]).sum())
    lt = lam[tight] / lam.max() if len(tight) else np.zeros(1)
    return dict(full_rank=full_rank, sv_ratio_G=float(sv.min() / sv.max()), n_tight=int(len(tight)), span_rank=rank,
                span_full=36, sigma36_rel=s36, min_tight_mult_rel=float(lt.min()),
                unique=bool(full_rank and rank == 36 and s36 > 1e-6 and lt.min() > 1e-6))


# ----------------------------------------------------------------------------- Frobenius max margin
def frobenius_mm(X, rel_gap=1e-10, mu=20.0):
    n = len(X)
    K1 = X @ (np.ones(n) @ X)
    lam = np.full(n, 1.0 / max(K1.max(), 1.0))
    t = n / lam.sum()
    first = True
    while True:
        for _ in range(5000 if first else 200):
            g = t * (1.0 - X @ (lam @ X)) + 1.0 / lam
            delta = _newton_solve(np.sqrt(t) * X, lam ** 2, g)
            dec2 = float(g @ delta)
            if 0 <= dec2 < 1e-10:
                break
            s = 1.0 if dec2 < 0.0625 else 1.0 / (1.0 + np.sqrt(dec2))
            while not np.all(lam + s * delta > 0):
                s *= 0.5
            lam = lam + s * delta
        first = False
        if n / t < rel_gap * lam.sum():
            break
        t *= mu
    # exact active-set polish
    S = np.flatnonzero(lam > 1e-6 * lam.max())
    g = np.linalg.lstsq(X[S], np.ones(len(S)), rcond=None)[0]
    nu, kkt_res = nnls(X[S].T, g)
    m = X @ g
    polished = bool(m.min() > 1 - 1e-9 and kkt_res < 1e-8 * np.linalg.norm(g))
    if not polished:                                         # fall back to the barrier point
        g = lam @ X
        g = g / (X @ g).min()
    G = g.reshape(8, 8)
    lb_lam = lam * (lam.sum() / np.sum((lam @ X) ** 2))     # best rescaling of the barrier multipliers
    lb = float(lb_lam.sum() - 0.5 * np.sum((lb_lam @ X) ** 2))
    ub = 0.5 * float(np.sum(G ** 2))
    return dict(G=G, polished=polished, n_support=int(len(S)), ub=ub, lb=lb, rel_gap=(ub - lb) / ub)


# ----------------------------------------------------------------------------- diagnostics
def describe(G):
    Gn = G / np.abs(np.diag(G)).mean()
    sym, asym = (G + G.T) / 2, (G - G.T) / 2
    col_dom = np.abs(Gn * OFF).sum(axis=0) / np.diag(Gn)
    tm = margins(G / np.linalg.norm(G))
    return dict(errors=n_err(G), seeds_err=int(n_err(G) > 0), min_test_margin=float(tm.min()),
                near_ties=int((np.abs(tm) < 1e-6).sum()), near_ties_1e4=int((np.abs(tm) < 1e-4).sum()), off_energy=float(np.sum((G * OFF) ** 2) / np.sum(G ** 2)),
                asym_frac=float(np.linalg.norm(asym) / np.linalg.norm(G)),
                sym_min_eig_rel=float(np.linalg.eigvalsh(sym).min() / np.linalg.eigvalsh(sym).max()),
                nuc_over_trace=float(nucnorm(G) / np.trace(G)), max_col_offsum=float(col_dom.max()),
                mean_col_offsum=float(col_dom.mean()))


# ----------------------------------------------------------------------------- self test
def part_selftest():
    rng = np.random.default_rng(0)
    n = 12
    X = rng.standard_normal((n, 64))
    M = rng.standard_normal((8, 8))
    M *= 0.7 / np.linalg.norm(M, 2)
    R11, R12, R22, logdet = _resolvent(M)
    S = np.block([[I8, -M], [-M.T, I8]])
    R = np.linalg.inv(S)
    e1 = max(np.abs(R[:8, :8] - R11).max(), np.abs(R[:8, 8:] - R12).max(), np.abs(R[8:, 8:] - R22).max(),
             abs(np.linalg.slogdet(S)[1] - logdet))
    B = [np.block([[np.zeros((8, 8)), x.reshape(8, 8)], [x.reshape(8, 8).T, np.zeros((8, 8))]]) for x in X]
    Hd = np.array([[np.trace(R @ Bi @ R @ Bj) for Bj in B] for Bi in B])
    e2 = np.abs(X @ _phi(R11, R12, R22) @ X.T - Hd).max() / np.abs(Hd).max()
    gd = np.array([np.trace(R @ Bi) for Bi in B])
    e3 = np.abs(2 * X @ R12.ravel() - gd).max()
    log(f"[selftest] resolvent {e1:.1e}  Phi (rel) {e2:.1e}  gradient {e3:.1e}")
    out = dict(part="selftest", resolvent_err=e1, phi_rel_err=float(e2), grad_err=float(e3), problems=[], expansion=[])
    # second-order expansion used in the write-up: for P = cI + S > 0 (S symmetric traceless) and A antisymmetric,
    # ||cI + S||_* = 8c exactly and ||P + A||_* = tr P + sum_{i<j} 2 At_ij^2 / (p_i + p_j) + O(|A|^4)
    for trial in range(3):
        S = rng.standard_normal((8, 8))
        S = (S + S.T) / 2
        S -= np.trace(S) / 8 * I8
        S *= 0.35 / np.linalg.norm(S, 2)
        p, Qm = np.linalg.eigh(I8 + S)
        A0 = rng.standard_normal((8, 8))
        A0 = (A0 - A0.T) / 2
        for eps in (1e-2, 1e-3):
            At = Qm.T @ (eps * A0) @ Qm
            exact = nucnorm(I8 + S + eps * A0) - 8.0
            pred = sum(2 * At[i, j] ** 2 / (p[i] + p[j]) for i in range(8) for j in range(i + 1, 8))
            out["expansion"].append(dict(trial=trial, eps=eps, flat_S=nucnorm(I8 + S) - 8.0, ratio=float(exact / pred)))
    log("[selftest] ||I+S||_* - 8 (should be 0): " + ", ".join(f"{e['flat_S']:.1e}" for e in out["expansion"][::2])
        + " | second-order antisymmetric term, exact/formula: "
        + ", ".join(f"{e['ratio']:.6f}" for e in out["expansion"]))
    for trial in range(4):
        n = [20, 40, 60, 90][trial]
        X = rng.standard_normal((n, 8, 8))
        X = X.reshape(n, 64) + 1.5 * np.eye(8).ravel()            # G = I stays feasible; many constraints active
        nm, fm = nuclear_mm(X), frobenius_mm(X)
        cons = [{"type": "ineq", "fun": (lambda p, x=x: x @ (p[:64].reshape(8, 8).T @ p[64:].reshape(8, 8)).ravel() - 1)}
                for x in X]
        best = np.inf
        for start in range(6):
            p0 = rng.standard_normal(128) * 0.5
            p0[:64] += np.eye(8).ravel()
            p0[64:] += np.eye(8).ravel()
            r = minimize(lambda p: 0.5 * p @ p, p0, jac=lambda p: p, constraints=cons, method="SLSQP",
                         options=dict(maxiter=2000, ftol=1e-12))
            if r.success and min(c["fun"](r.x) for c in cons) > -1e-7:
                best = min(best, r.fun)
        consF = {"type": "ineq", "fun": lambda g: X @ g - 1, "jac": lambda g: X}
        rF = minimize(lambda g: 0.5 * g @ g, np.eye(8).ravel(), jac=lambda g: g, constraints=[consF], method="SLSQP",
                      options=dict(maxiter=2000, ftol=1e-14))
        rec = dict(n=n, nuc_ub=nm["ub"], nuc_lb=nm["lb"], nuc_slsqp_bm=best, frob_ub=fm["ub"], frob_lb=fm["lb"],
                   frob_slsqp=float(rF.fun), frob_cos=cos(fm["G"], rF.x), polished=fm["polished"])
        out["problems"].append(rec)
        log(f"[selftest] n={n:3d}  nuclear: barrier [{nm['lb']:.9f}, {nm['ub']:.9f}]  BM-SLSQP {best:.9f} | "
            f"Frobenius: barrier [{fm['lb']:.9f}, {fm['ub']:.9f}]  SLSQP {rF.fun:.9f}  cos {rec['frob_cos']:.9f}")
    print(json.dumps(out), flush=True)


# ----------------------------------------------------------------------------- solve
def solve_seed(X, polish=True):
    nm, fm = nuclear_mm(X), frobenius_mm(X)
    nm["G_barrier"], nm["rel_gap_barrier"] = nm["G"], nm["rel_gap"]
    nm["polished"] = False
    if polish:
        Gp, ub, gap, ok, nit = polish_nuclear(nm["G"], X, nm["lb"])
        nm["polish_nit"] = nit
        if ub < nm["ub"]:
            nm.update(G=Gp, ub=ub, rel_gap=gap, polished=ok)
    uq = nuclear_uniqueness(nm["G"], nm["lam"], X)
    return nm, fm, uq


def part_solve(ks):
    for k in ks:
        seeds = SEEDS if k != 225 else SEEDS[:1]
        tot = {"F": [], "N": []}
        uniq = []
        for s in seeds:
            _, base_neg, _ = pilot_draws(s, 16)
            X = rows(s, k, base_neg)
            nm, fm, uq = solve_seed(X, polish=(k != 225))
            dF, dN = describe(fm["G"]), describe(nm["G"])
            uniq.append(uq)
            tot["F"].append(dF)
            tot["N"].append(dN)
            rec = dict(part="solve", k=k, seed=s, n_rows=len(X),
                       frob=dict(cert_rel_gap=fm["rel_gap"], polished=fm["polished"], n_support=fm["n_support"],
                                 fro=float(np.linalg.norm(fm["G"])), nuc=nucnorm(fm["G"]), **dF),
                       nuc=dict(cert_rel_gap=nm["rel_gap"], cert_rel_gap_barrier=nm["rel_gap_barrier"],
                                polished=nm["polished"], errors_barrier_point=n_err(nm["G_barrier"]),
                                dist_barrier_polished=float(np.linalg.norm(nm["G_barrier"] - nm["G"]) / np.linalg.norm(nm["G"])),
                                newton_steps=nm["newton_steps"], t_final=nm["t"],
                                path_errors=nm["path_errors"], path_shift=nm["path_shift"],
                                fro=float(np.linalg.norm(nm["G"])), nuc=nm["ub"], **dN, **uq),
                       cos_FN=cos(fm["G"], nm["G"]), cos_off_FN=cos(fm["G"][OFF], nm["G"][OFF]),
                       G_F=fm["G"].round(10).tolist(), G_N=nm["G"].round(10).tolist())
            print(json.dumps(rec), flush=True)
            if k == 1:
                log(f"  seed {s}: errors F/N {dF['errors']:4d}/{dN['errors']:4d}  gap F/N {fm['rel_gap']:.0e}/"
                    f"{nm['rel_gap']:.0e} (barrier pt {nm['rel_gap_barrier']:.0e}, err {n_err(nm['G_barrier'])})  unique {uq['unique']} (rank {uq['span_rank']}/36,"
                    f" s36/s1 {uq['sigma36_rel']:.1e}, tight {uq['n_tight']}, min mult {uq['min_tight_mult_rel']:.1e})  nuc/tr {dN['nuc_over_trace']:.4f}  off-energy F/N "
                    f"{dF['off_energy']:.3f}/{dN['off_energy']:.3f}")
        log(f"[solve] k={k:3d} G_* unique for {sum(json.loads(json.dumps(u))['unique'] for u in uniq)}/{len(uniq)} seeds; "
            f"min sigma36/sigma1 {min(u['sigma36_rel'] for u in uniq):.1e}; min tight multiplier (rel) "
            f"{min(u['min_tight_mult_rel'] for u in uniq):.1e}; tight constraints {min(u['n_tight'] for u in uniq)}-"
            f"{max(u['n_tight'] for u in uniq)}")
        mult = len(SEEDS) if k == 225 else 1
        for key, name in (("F", "Frobenius G_F"), ("N", "nuclear   G_*")):
            L = tot[key]
            log(f"[solve] k={k:3d} {name}: errors {mult * sum(d['errors'] for d in L):5d} "
                f"({mult * sum(d['seeds_err'] for d in L)} seeds)  near-ties {sum(d['near_ties'] for d in L)}  "
                f"off-energy {np.mean([d['off_energy'] for d in L]):.3f}  asym {np.mean([d['asym_frac'] for d in L]):.3f}  "
                f"max col offsum/diag {np.mean([d['max_col_offsum'] for d in L]):.2f}")


# ----------------------------------------------------------------------------- anatomy (k = 1)
def _basis():
    """Orthonormal basis of R^{8x8} (row-major vec) split into trace / diagonal-traceless / symmetric off-diagonal /
    antisymmetric blocks.  Near G = cI:  ||G||_F^2 = 8c^2 + |S|^2 + |A|^2,  ||G||_* = 8c + |A|^2/(2c) + ...,
    with S = diagonal-traceless + symmetric off-diagonal part, A = antisymmetric part."""
    tr = [np.eye(8).ravel() / np.sqrt(8)]
    dt = []
    for j in range(7):                                  # Helmert-type traceless diagonal basis
        v = np.zeros(8)
        v[:j + 1] = 1.0
        v[j + 1] = -(j + 1)
        dt.append(np.diag(v / np.linalg.norm(v)).ravel())
    so, asy = [], []
    for a in range(8):
        for b in range(a + 1, 8):
            E = np.zeros((8, 8))
            E[a, b] = E[b, a] = 1 / np.sqrt(2)
            so.append(E.ravel())
            E = np.zeros((8, 8))
            E[a, b], E[b, a] = 1 / np.sqrt(2), -1 / np.sqrt(2)
            asy.append(E.ravel())
    return {k: np.array(v) for k, v in (("tr", tr), ("dt", dt), ("so", so), ("as", asy))}


def part_anatomy(path):
    B = _basis()
    recs = [json.loads(line) for line in open(path)]
    W_LIST = [1.0, 0.5, 0.25, 0.1, 0.05]
    acc = {"F": [], "N": []}
    interp = {w: [] for w in W_LIST}
    dshare = []
    for r in recs:
        X = rows(r["seed"], 1, pilot_draws(r["seed"], 16)[1])
        GF, GN = np.array(r["G_F"]), np.array(r["G_N"])
        for key, G in (("F", GF), ("N", GN)):
            dm = np.diag(G).mean()
            S = (G + G.T) / 2 - np.diag(np.diag(G))
            A = (G - G.T) / 2
            Dt = np.diag(np.diag(G)) - dm * I8
            acc[key].append(dict(errors=n_err(G), err_flat_diag=n_err(G - Dt), err_no_symoff=n_err(G - S),
                                 err_no_asym=n_err(G - A),
                                 diag_cv=float(np.diag(G).std() / dm),
                                 symoff_rel=float(np.linalg.norm(S) / (dm * np.sqrt(8))),
                                 asym_rel=float(np.linalg.norm(A) / (dm * np.sqrt(8)))))
        d = (GN - GF).ravel()
        dshare.append({k: float(np.sum((B[k] @ d) ** 2) / np.sum(d ** 2)) for k in B})
        for w in W_LIST:                                   # weighted Frobenius max margin, weight w on S
            Qih = (B["tr"].T @ B["tr"] + B["as"].T @ B["as"] + (B["dt"].T @ B["dt"] + B["so"].T @ B["so"]) / np.sqrt(w))
            h = frobenius_mm(X @ Qih)["G"].ravel()
            Gw = (Qih @ h).reshape(8, 8)
            interp[w].append(dict(errors=n_err(Gw), dist_N=float(np.linalg.norm(Gw - GN) / np.linalg.norm(GN)),
                                  nuc_excess=float(nucnorm(Gw) / nucnorm(GN) - 1)))
    out = dict(part="anatomy", k=1,
               limits={k: {c: float(np.sum([x[c] for x in v])) if c.startswith("err") else float(np.mean([x[c] for x in v]))
                           for c in v[0]} for k, v in acc.items()},
               diff_share={k: float(np.mean([x[k] for x in dshare])) for k in B},
               interpolation=[dict(w=w, errors=int(sum(x["errors"] for x in interp[w])),
                                   seeds_err=int(sum(x["errors"] > 0 for x in interp[w])),
                                   dist_to_GN=float(np.mean([x["dist_N"] for x in interp[w]])),
                                   nuc_excess=float(np.mean([x["nuc_excess"] for x in interp[w]]))) for w in W_LIST])
    print(json.dumps(out), flush=True)
    for k, name in (("F", "Frobenius G_F"), ("N", "nuclear   G_*")):
        L = out["limits"][k]
        log(f"[anatomy] {name}: errors {L['errors']:.0f} | flatten diagonal {L['err_flat_diag']:.0f}, drop symmetric "
            f"off-diag {L['err_no_symoff']:.0f}, drop antisymmetric {L['err_no_asym']:.0f} | diag CV {L['diag_cv']:.3f}, "
            f"|S_off|/|cI| {L['symoff_rel']:.3f}, |A|/|cI| {L['asym_rel']:.3f}")
    log("[anatomy] share of |G_* - G_F|^2: " + ", ".join(f"{k} {v:.3f}" for k, v in out["diff_share"].items())
        + "   (tr = trace, dt = diagonal traceless, so = symmetric off-diagonal, as = antisymmetric)")
    for it in out["interpolation"]:
        log(f"[anatomy] weighted Frobenius MM, weight {it['w']:<4g} on the symmetric traceless part: errors "
            f"{it['errors']:5d} ({it['seeds_err']} seeds) | rel. distance to G_* {it['dist_to_GN']:.3f} | "
            f"nuclear-norm excess over G_* {it['nuc_excess']:.2e}")


# ----------------------------------------------------------------------------- flows to large alpha
def flow_to(X, U0, V0, param, targets, tau_max=4000.0):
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
    sol = solve_ivp(rhs, (0.0, tau_max), y0, method="DOP853", rtol=1e-10, atol=1e-12, events=events)
    return {a: (Gof(ye[0]), float(te[0])) for a, ye, te in zip(targets, sol.y_events, sol.t_events) if len(ye)}


def part_flow(k=1):
    runs = [("factored", 16, "pilot"), ("factored", 16, "whiten_sum"), ("factored", 16, "symmetric"),
            ("factored", 32, "symmetric"), ("direct", 16, "pilot")]
    acc = {r: {a: [] for a in FLOW_TARGETS} for r in runs}
    lim = {"N": 0, "F": 0, "Nseeds": 0, "Fseeds": 0}
    for s in SEEDS:
        E, base_neg, _ = pilot_draws(s, 16)
        X = rows(s, k, base_neg)
        nm, fm, _ = solve_seed(X)
        GN, GF = nm["G"], fm["G"]
        pN, pF = nm["ub"], float(np.linalg.norm(GF))
        eN, eF = n_err(GN), n_err(GF)
        lim["N"] += eN
        lim["F"] += eF
        lim["Nseeds"] += eN > 0
        lim["Fseeds"] += eF > 0
        for run in runs:
            param, h, variant = run
            _, _, W = pilot_draws(s, h)
            Wv = init_variant(W, E, variant)
            U0, V0 = (Wv[0] @ E) / h ** 0.25, (Wv[1] @ E) / h ** 0.25
            res = flow_to(X, U0, V0, param, FLOW_TARGETS)
            for a, (G, tau) in res.items():
                Gm = G / (X @ G.ravel()).min()                  # unit min training margin
                r = dict(errors=n_err(G), tau=tau,
                         dist_N=float(np.linalg.norm(Gm - GN) / np.linalg.norm(GN)),
                         dist_F=float(np.linalg.norm(Gm - GF) / np.linalg.norm(GF)),
                         cos_off_N=cos(G[OFF], GN[OFF]), cos_off_F=cos(G[OFF], GF[OFF]),
                         nuc_margin_ratio=float(pN / nucnorm(Gm)), fro_margin_ratio=float(pF / np.linalg.norm(Gm)))
                acc[run][a].append(r)
                print(json.dumps(dict(part="flow", k=k, param=param, H=h, init=variant, seed=s, alpha_target=a,
                                      limit_errors_N=eN, limit_errors_F=eF, **r)), flush=True)
    log(f"[flow] k={k}. Limits summed over 32 seeds: nuclear G_* {lim['N']} errors ({lim['Nseeds']} seeds), "
        f"Frobenius G_F {lim['F']} errors ({lim['Fseeds']} seeds)")
    log("       per run and alpha: errors(seeds) | mean rel. distance to G_* / G_F (unit min margin) | "
        "mean offdiag cosine with G_* / G_F | mean normalized-margin ratio (nuclear for factored, Frobenius for direct)")
    for run in runs:
        param, h, variant = run
        log(f"   {param:8s} H={h} init={variant}")
        for a in FLOW_TARGETS:
            L = acc[run][a]
            if not L:
                continue
            ratio = "nuc_margin_ratio" if param == "factored" else "fro_margin_ratio"
            log(f"     alpha {a:5g}: {sum(r['errors'] for r in L):4d}({sum(r['errors'] > 0 for r in L):2d})"
                + ("" if len(L) == 32 else f"[n={len(L)}]")
                + f" | dist {np.mean([r['dist_N'] for r in L]):.3f} / {np.mean([r['dist_F'] for r in L]):.3f}"
                f" | cos_off {np.mean([r['cos_off_N'] for r in L]):.3f} / {np.mean([r['cos_off_F'] for r in L]):.3f}"
                f" | margin ratio {np.mean([r[ratio] for r in L]):.4f}")


if __name__ == "__main__":
    if sys.argv[1] == "selftest":
        part_selftest()
    elif sys.argv[1] == "solve":
        part_solve([int(x) for x in sys.argv[2:]])
    elif sys.argv[1] == "flow":
        part_flow(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
    elif sys.argv[1] == "anatomy":
        part_anatomy(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "out", "q22_mm_solve_k1.jsonl"))
    else:
        raise SystemExit(__doc__)
