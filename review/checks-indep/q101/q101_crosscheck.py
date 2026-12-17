#!/usr/bin/env python3
"""Cross-check of agent/yinnet-codex@152a585 against Mac X105-X107 (mac-claude side, independent code).

yinnet's review (review/q101/cross-review.md on that branch) refutes three Mac statements and corrects a fourth.
This script re-derives the decisive numbers from Mac's own archive and Mac's own flow integrator:

  archive   D203 / X232-X233: from out/q101_solve_k*.jsonl (seeds 100-131) count
              - P_K(I) feasibility under *all* training rows (Mac's q101-theory sec. 3 said "k >= 6: G_F = P_K(I)
                exactly"; yinnet: 138/352 infeasible, incl. k=6 seeds 100, 118, 126 and k=7 seed 108),
              - the events C0 (I in K), C2 (I in relint K, strict LP margin > 1e-9),
              - for the nuclear solution G_N = cI + beta T + Y (Y in W = {I, T}^perp): distance to I and distance
                to the population optimal segment L = {I + bT : |b| <= 1}, d_L^2 = 8(1-c)^2 + 8(|beta|-1)_+^2
                + |Y|^2 (Mac's "G_* displacement stays O(1), 0.54 at k=8" mixes in the free T direction).
  second k [seeds]
            D204 / X234: second-order residual of the balanced factored flow, alpha e = e1 + e2 / alpha + O(a^-2),
            e = Pi_W G - Y_*.  Compares, at the instantaneous b = <T, G> / (8 alpha), B = I + bT,
              e1   = K^-1 S_B^-1 Sym Y_*                                  (both sides agree)
              old  e2 = K^-1 S_B^-1 [e1 + Sym e1 + Q(e1, e1)]                 (Mac ba755de sec. 5)
              new  e2 = K^-1 S_B^-1 [e1 + Sym e1 + S_B Q(e1, e1) + Pi C],    (yinnet second-order.md eq. (1))
                   C  = (Z0^T Z0 - L0 D - D K0) / 2,  D = S_B^-1 Sym Y_*,  L0 = P_B^-1 (B Y_*^T + Y_* B),
                   K0 = P_B^-1 (B Y_* + Y_*^T B),  Z0 = B^1/2 (Y_*^T - L0) B^-1   (balanced: Delta = 0),
                   which at b = 0 is  e2 = K^-1 [e1 + Sym e1 + Q(e1, e1) - Pi (S^2 + A^2 / 2)].
            S_B H = (BH + HB) / 2, K = 8 Cov_w(X) on W with w ~ exp(-<X, Y_*>) over the sampled hardest rows.
            Reported: relative errors |alpha e - e1 - e2/alpha| / |e1| for old and new e2 at alpha = 64 ... 2048.
            If a formula is right the error falls like 1/alpha^2 (relative to e1: O(alpha^-2)); a wrong e2 leaves
            an O(1/alpha) floor |e2_true - e2| / (alpha |e1|).

Usage (from review/checks-indep/q101):
  python -I q101_crosscheck.py archive          > ../out/q101_crosscheck_archive.jsonl  2> ../out/q101_crosscheck_archive.txt
  python -I q101_crosscheck.py second 16 100 101 > ../out/q101_crosscheck_second_k16.jsonl 2> ...txt
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import json
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from q101_threshold import (OUT, I8, T8, SEEDS, emit, log, layer, sym, skew,  # noqa: E402
                            relint_margin, residual, flow_to_alpha, pilot_draws, rows)


# ------------------------------------------------------------------------------------------------------ archive
def part_archive():
    recs = [json.loads(l) for f in sorted(glob.glob(os.path.join(OUT, "q101_solve_k*.jsonl"))) for l in open(f)]
    by_k = defaultdict(list)
    for r in recs:
        by_k[r["k"]].append(r)
    log("D203 / X232-X233 recount from Mac's own archive (seeds 100-131, 32 per k)")
    log(" k | P_K(I) feasible | C0: I in K | C2: relint | infeasible seeds (k>=5) | non-cone medians: |G_N-I|  "
        "dist(G_N, L)  |Y|_W")
    tot_infeasible = 0
    for k in sorted(by_k):
        rs = sorted(by_k[k], key=lambda r: r["seed"])
        feas = [r for r in rs if r["PK_feasible"]]
        c0 = [r for r in rs if r["cone"]]
        c2 = [r for r in rs if r["relint_t"] > 1e-9]
        bad = [r["seed"] for r in rs if not r["PK_feasible"]]
        tot_infeasible += len(bad)
        dI, dL, dW, rows_out = [], [], [], []
        for r in rs:
            G = np.array(r["G_N"])
            c = np.trace(G) / 8
            beta = float(np.sum(G * T8) / 8)
            Y = G - c * I8 - beta * T8
            di = float(np.linalg.norm(G - I8))
            dl = float(np.sqrt(8 * (1 - c) ** 2 + 8 * max(abs(beta) - 1, 0.0) ** 2 + np.linalg.norm(Y) ** 2))
            dw = float(np.linalg.norm(Y))
            rows_out.append(dict(seed=r["seed"], c=float(c), beta=beta, d_I=di, d_L=dl, d_W=dw,
                                 PK_feasible=r["PK_feasible"], PK_min_margin=r["PK_min_margin"],
                                 C0=r["cone"], C2=bool(r["relint_t"] > 1e-9),
                                 err_F=r["F"]["errors"],
                                 err_N=r["N"]["errors"]))
            if not r["cone"]:
                dI.append(di)
                dL.append(dl)
                dW.append(dw)
        md = (lambda v: f"{np.median(v):.3f}" if v else "  -  ")
        log(f"{k:2d} | {len(feas):2d}/32 | {len(c0):2d}/32 | {len(c2):2d}/32 | "
            f"{(bad if 5 <= k else len(bad))} | {md(dI)} {md(dL)} {md(dW)}")
        emit(part="archive", k=k, feasible=len(feas), C0=len(c0), C2=len(c2), infeasible_seeds=bad,
             noncone_median_dI=float(np.median(dI)) if dI else None,
             noncone_median_dL=float(np.median(dL)) if dL else None,
             noncone_median_dW=float(np.median(dW)) if dW else None, per_seed=rows_out)
        if k == 8:
            for o in rows_out:
                if not o["C0"] or not o["C2"]:
                    log(f"     k=8 seed {o['seed']}: C0={o['C0']} C2={o['C2']} beta={o['beta']:+.5f} "
                        f"d_I={o['d_I']:.5f} d_L={o['d_L']:.5f}")
        if k == 7:
            for o in rows_out:
                if not o["PK_feasible"]:
                    log(f"     k=7 seed {o['seed']}: min margin of P_K(I) over all rows = {o['PK_min_margin']:.5f}")
    log(f"total P_K(I) infeasible: {tot_infeasible} / {len(recs)}")
    emit(part="archive_total", infeasible=tot_infeasible, records=len(recs))


# ------------------------------------------------------------------------------------------------------ second
def to_W(B, M):
    return B.T @ M.ravel()


def from_W(B, v):
    return (B @ v).reshape(8, 8)


def sB(Bd, H):            # S_B H = (B H + H B) / 2, B = diag(Bd)
    return 0.5 * (Bd[:, None] * H + H * Bd[None, :])


def sB_inv(Bd, H):
    return 2.0 * H / (Bd[:, None] + Bd[None, :])


def pB_inv(Bd, H):        # P_B = 2 S_B
    return H / (Bd[:, None] + Bd[None, :])


def predictions(Ys, B, Kc, quad, b):
    Bd = np.array([1 + b] * 4 + [1 - b] * 4)
    Bm = np.diag(Bd)
    S, A = sym(Ys), skew(Ys)
    Kinv = (lambda M: from_W(B, np.linalg.solve(Kc, to_W(B, M))))
    D = sB_inv(Bd, S)
    e1 = Kinv(D)
    q = from_W(B, quad(to_W(B, e1)))
    e2_old = Kinv(sB_inv(Bd, e1 + sym(e1) + q))
    L0 = pB_inv(Bd, Bm @ Ys.T + Ys @ Bm)
    K0 = pB_inv(Bd, Bm @ Ys + Ys.T @ Bm)
    Z0 = np.diag(np.sqrt(Bd)) @ (Ys.T - L0) @ np.diag(1 / Bd)
    C = 0.5 * (Z0.T @ Z0 - L0 @ D - D @ K0)
    PiC = from_W(B, to_W(B, C))
    e2_new = Kinv(sB_inv(Bd, e1 + sym(e1) + sB(Bd, q) + PiC))
    miss = from_W(B, to_W(B, S @ S + A @ A / 2))          # Pi (S^2 + A^2/2), the b = 0 omission
    return e1, e2_old, e2_new, miss


def part_second(k, seeds):
    targets = [64.0, 128.0, 256.0, 512.0, 1024.0, 2048.0]
    a0, h = 0.5, 16
    log(f"D204 / X234: balanced factored flow, k={k}, U0 = V0 = sqrt({a0}) [I; 0] (H={h}), targets {targets}")
    for s in seeds:
        _, base_neg, _ = pilot_draws(s, 16)
        X = rows(s, k, base_neg)
        X2, cnt = np.unique(X[layer(X) == 2], axis=0, return_counts=True)
        t_rel = relint_margin(X2)
        if not t_rel > 1e-9:
            log(f"  seed {s}: not C2, skipped")
            emit(part="second", k=k, seed=s, skipped=True)
            continue
        Ys, B, Kc, stat, nit, quad = residual(X2, cnt.astype(float))
        U0 = np.zeros((h, 8))
        U0[:8] = np.sqrt(a0) * I8
        out = flow_to_alpha(X, U0, U0.copy(), "factored", targets)
        rec = dict(part="second", k=k, seed=s, Ystar_norm=float(np.linalg.norm(Ys)),
                   Kc_min=float(np.linalg.eigvalsh(Kc).min()), res={})
        e1_0, e2o_0, e2n_0, miss = predictions(Ys, B, Kc, quad, 0.0)
        rec.update(e1_norm=float(np.linalg.norm(e1_0)), e2_old_norm=float(np.linalg.norm(e2o_0)),
                   e2_new_norm=float(np.linalg.norm(e2n_0)), e2_diff_norm=float(np.linalg.norm(e2n_0 - e2o_0)),
                   miss_norm=float(np.linalg.norm(miss)))
        line = []
        for a, G in sorted(out.items()):
            b = float(np.sum(G * T8) / (8 * a))
            e = from_W(B, to_W(B, G)) - Ys
            e1, e2o, e2n, _ = predictions(Ys, B, Kc, quad, b)
            n1 = np.linalg.norm(e1)
            r = dict(b=b,
                     err1=float(np.linalg.norm(a * e - e1) / n1),
                     err_old=float(np.linalg.norm(a * e - e1 - e2o / a) / n1),
                     err_new=float(np.linalg.norm(a * e - e1 - e2n / a) / n1),
                     # second-order coefficient read directly from the flow, compared with each prediction
                     R2_vs_old=float(np.linalg.norm(a * (a * e - e1) - e2o) / np.linalg.norm(e2n)),
                     R2_vs_new=float(np.linalg.norm(a * (a * e - e1) - e2n) / np.linalg.norm(e2n)))
            rec["res"][a] = r
            line.append(f"a={a:g}: b={b:+.4f} 1-term {r['err1']:.2e} old {r['err_old']:.2e} new {r['err_new']:.2e}"
                        f" | a^2 e-resid vs old {r['R2_vs_old']:.3f} new {r['R2_vs_new']:.3f}")
        emit(**rec)
        log(f"  seed {s}: |Y*|={rec['Ystar_norm']:.3f} Kmin={rec['Kc_min']:.3f} |e1|={rec['e1_norm']:.3f} "
            f"|e2 old|={rec['e2_old_norm']:.2f} |e2 new|={rec['e2_new_norm']:.2f} |diff|={rec['e2_diff_norm']:.2f}")
        for l in line:
            log("     " + l)


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "archive"
    if part == "archive":
        part_archive()
    elif part == "second":
        part_second(int(sys.argv[2]), [int(a) for a in sys.argv[3:]] or SEEDS[:4])
    else:
        raise SystemExit(__doc__)
