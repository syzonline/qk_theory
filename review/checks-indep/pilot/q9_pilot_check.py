#!/usr/bin/env python3
"""Q9: are the pilot's 278 misselections the early amplification of the random init Gram structure (X6)?

Works on the pilot's own setup (see PROVENANCE.md): D=32, H=16, seeds 100-131, 256 sampled training
comparisons, Adam lr 0.01 for 400 steps, G = P_Q^T P_K / sqrt(H), P_Q = W_Q E, P_K = W_K E.
In report notation U = P_Q / H^(1/4), V = P_K / H^(1/4), so (U0+V0)^T(U0+V0) is proportional to
B0 = (S0 E)^T (S0 E) with S0 = W_Q0 + W_K0.

Parts
  repro   the training loop below must reproduce reference_pilot_recovered.pilot(seed, 16) per seed
  corr    per seed: cosine of offdiag(G_t) with offdiag(B0), offdiag(sym G0), offdiag(sampled data moment),
          a mismatched-seed null, and an error attribution (B0-aligned part vs the rest of offdiag G)
  interv  interventions on the same seeds:
            pilot          unchanged
            whiten_sum     replace S0 E by its polar factor (same Frobenius norm) so B0 is isotropic;
                           W_Q0 - W_K0 and everything outside col(E) unchanged
            symmetric      as whiten_sum and also W_Q0 E = W_K0 E (the report's symmetric family, r0 = a0)
            population     pilot init, but the loss uses all 225 eligible negatives per query (no sampling)
            direct         pilot G0, Adam on G itself (same lr)
  extra   symmetric/whitened init with the population loss; direct vs factored at matched alpha
  shared  is the step-400 offdiag structure set by the sampled training set? (cosines across init/param)
Usage: python -I q9_pilot_check.py [repro|corr|interv|extra|shared|all]    (JSON lines to stdout, table to stderr)
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import importlib.util
import json
import sys
from itertools import combinations, product

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D, EPS, H = 32, 1e-10, 16
SEEDS = list(range(100, 132))
Z = np.array(list(product((-0.5, 0.5), repeat=8)))
ids = np.arange(len(Z))
queries = np.repeat(ids, 8)
bits = np.tile(np.arange(8), len(Z))
negatives = queries ^ (1 << (7 - bits))
test_q = Z[queries]
du = test_q - Z[negatives]
PARTS = [frozenset(c) for c in combinations(range(8), 4) if 0 in c]
ORIG = frozenset({0, 1, 2, 3})
ALTS = [P for P in PARTS if P != ORIG]
OFF = ~np.eye(8, dtype=bool)
ELIGIBLE = [np.flatnonzero((ids // 16 != i // 16) & (ids % 16 != i % 16)) for i in ids]


def log(*a):
    print(*a, file=sys.stderr, flush=True)


def margins(G):
    return ((test_q @ G) * du).sum(axis=1)


def n_err(G):
    return int((margins(G) < -EPS).sum())


def zero_cross(G, part):
    inA = np.array([k in part for k in range(8)])
    return G * (inA[:, None] == inA[None, :])


def cos(a, b):
    return float(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)))


def setup(seed, h=H):
    """Exactly the pilot's draw order: E, one negative per query, then W."""
    rng = np.random.default_rng(seed)
    E = np.linalg.qr(rng.standard_normal((D, 8)), mode="reduced")[0]
    train_neg = [rng.choice(ELIGIBLE[i]) for i in ids]
    X = np.einsum("ni,nj->nij", Z, Z - Z[np.array(train_neg)]).reshape(len(Z), 64).copy()
    W = rng.standard_normal((2, h, D)) / np.sqrt(D)
    return E, X, W


_POP = None


def population_rows():
    global _POP
    if _POP is None:
        q = np.concatenate([np.full(225, i) for i in ids])
        n = np.concatenate(ELIGIBLE)
        _POP = np.einsum("ni,nj->nij", Z[q], Z[q] - Z[n]).reshape(len(q), 64).copy()
    return _POP


def init_variant(W, E, mode):
    if mode == "pilot":
        return W.copy()
    S, Dd = W[0] + W[1], W[0] - W[1]
    SE = S @ E
    L, sig, Rt = np.linalg.svd(SE, full_matrices=False)
    target = np.sqrt((sig ** 2).mean()) * (L @ Rt)          # target^T target = c^2 I, same Frobenius norm
    S_new = S - SE @ E.T + target @ E.T
    if mode == "whiten_sum":
        Dd_new = Dd
    elif mode == "symmetric":
        Dd_new = Dd - (Dd @ E) @ E.T                         # W_Q E = W_K E
    else:
        raise ValueError(mode)
    return np.stack(((S_new + Dd_new) / 2, (S_new - Dd_new) / 2))


def train(E, X, W0, record, h=H, param="factored", lr=0.01):
    """Line-for-line the pilot's loop (factored); 'direct' runs the same Adam on G itself."""
    out = {}
    if param == "factored":
        W = W0.copy()
        first, second = np.zeros_like(W), np.zeros_like(W)
        for t in range(1, max(record) + 1):
            Q, K = W @ E
            G = Q.T @ K / np.sqrt(h)
            margin = X @ G.ravel()
            deriv = -1.0 / (1.0 + np.exp(margin))
            grad_G = (deriv @ X).reshape(8, 8) / len(X)
            scaled = grad_G / np.sqrt(h)
            grad = np.stack((K @ scaled.T, Q @ scaled)) @ E.T
            first = 0.9 * first + 0.1 * grad
            second = 0.999 * second + 0.001 * grad ** 2
            W -= lr * first / (1 - 0.9 ** t) / (np.sqrt(second / (1 - 0.999 ** t)) + 1e-8)
            if t in record:
                Q, K = W @ E
                out[t] = Q.T @ K / np.sqrt(h)
        return out
    Q0, K0 = W0 @ E
    G = Q0.T @ K0 / np.sqrt(h)
    first, second = np.zeros_like(G), np.zeros_like(G)
    for t in range(1, max(record) + 1):
        margin = X @ G.ravel()
        deriv = -1.0 / (1.0 + np.exp(margin))
        grad_G = (deriv @ X).reshape(8, 8) / len(X)
        first = 0.9 * first + 0.1 * grad_G
        second = 0.999 * second + 0.001 * grad_G ** 2
        G = G - lr * first / (1 - 0.9 ** t) / (np.sqrt(second / (1 - 0.999 ** t)) + 1e-8)
        if t in record:
            out[t] = G.copy()
    return out


def load_reference():
    spec = importlib.util.spec_from_file_location("reference_pilot_recovered",
                                                  os.path.join(HERE, "reference_pilot_recovered.py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def part_repro():
    ref = load_reference()
    tot_ref, tot_mine, mism = [0, 0], [0, 0], 0
    for s in SEEDS:
        before, after, *_ = ref.pilot(s, H)
        E, X, W = setup(s)
        G = train(E, X, W, [400])[400]
        mine = (n_err(G), n_err(zero_cross(G, ORIG)))
        tot_ref[0] += before; tot_ref[1] += after; tot_mine[0] += mine[0]; tot_mine[1] += mine[1]
        mism += (before, after) != mine
    rec = dict(part="repro", ref_errors=tot_ref[0], ref_after=tot_ref[1], mine_errors=tot_mine[0],
               mine_after=tot_mine[1], seeds_mismatched=mism)
    print(json.dumps(rec), flush=True)
    log(f"[repro] reference: errors={tot_ref[0]} after={tot_ref[1]} | mine: errors={tot_mine[0]} "
        f"after={tot_mine[1]} | per-seed mismatches={mism}")


def part_corr():
    steps = [10, 25, 50, 100, 200, 400]
    per = []
    B0s = {}
    for s in SEEDS:
        E, X, W = setup(s)
        S0E = (W[0] + W[1]) @ E
        B0s[s] = S0E.T @ S0E
        Q0, K0 = W @ E
        G0 = Q0.T @ K0 / np.sqrt(H)
        M0 = X.mean(axis=0).reshape(8, 8)                  # -grad_G at G=0 is M0/2: sampled-data anisotropy
        Gs = train(E, X, W, steps)
        per.append((s, G0, M0, Gs))
    rows = []
    for s, G0, M0, Gs in per:
        b, g0, m0 = B0s[s][OFF], ((G0 + G0.T) / 2)[OFF], ((M0 + M0.T) / 2)[OFF]
        for t, G in Gs.items():
            g = G[OFF]
            null = [cos(g, B0s[s2][OFF]) for s2 in SEEDS if s2 != s]
            # error attribution: keep diag + (B0-aligned part of offdiag) vs diag + (remainder)
            a = (g @ b) / (b @ b)
            Gb, Gr = np.diag(np.diag(G)), np.diag(np.diag(G))
            Gb[OFF], Gr[OFF] = a * b, g - a * b
            A = np.column_stack([b, m0])
            coef = np.linalg.lstsq(A, g, rcond=None)[0]
            r2_b = 1 - ((g - a * b) ** 2).sum() / (g ** 2).sum()
            r2_bm = 1 - ((g - A @ coef) ** 2).sum() / (g ** 2).sum()
            rows.append(dict(part="corr", seed=s, step=t, errors=n_err(G), err_B0_part=n_err(Gb),
                             err_rest_part=n_err(Gr), cos_B0=cos(g, b), cos_symG0=cos(g, g0),
                             cos_data=cos(g, m0), null_mean=float(np.mean(null)), null_sd=float(np.std(null)),
                             r2_B0=float(r2_b), r2_B0_data=float(r2_bm), alpha=float(np.trace(G) / 8)))
    for r in rows:
        print(json.dumps(r), flush=True)
    log("[corr] step | errors | err(diag+B0 part) | err(diag+rest) | cos B0 (mean,min) | cos symG0 | cos data |"
        " null mean±sd | R2 B0 | R2 B0+data | alpha")
    for t in steps:
        rs = [r for r in rows if r["step"] == t]
        f = lambda k: np.mean([r[k] for r in rs])
        log(f"  {t:4d} | {sum(r['errors'] for r in rs):5d} | {sum(r['err_B0_part'] for r in rs):5d} | "
            f"{sum(r['err_rest_part'] for r in rs):5d} | {f('cos_B0'):.3f},{min(r['cos_B0'] for r in rs):.3f} | "
            f"{f('cos_symG0'):.3f} | {f('cos_data'):.3f} | {f('null_mean'):+.3f}±{f('null_sd'):.3f} | "
            f"{f('r2_B0'):.3f} | {f('r2_B0_data'):.3f} | {f('alpha'):.2f}")
    err_seeds = [r for r in rows if r["step"] == 400 and r["errors"] > 0]
    log(f"  step 400, the {len(err_seeds)} seeds with errors: cos B0 mean {np.mean([r['cos_B0'] for r in err_seeds]):.3f},"
        f" min {min(r['cos_B0'] for r in err_seeds):.3f}")


def part_interv():
    steps = [25, 50, 100, 200, 400]
    variants = [("pilot", "pilot", "sample", "factored"), ("whiten_sum", "whiten_sum", "sample", "factored"),
                ("symmetric", "symmetric", "sample", "factored"), ("population", "pilot", "population", "factored"),
                ("direct", "pilot", "sample", "direct")]
    log("[interv] variant | errors at steps " + "/".join(map(str, steps)) +
        " | step 400: seeds w/ errors, after orig split, zero-error alternatives, alpha, mean|offdiag|")
    for name, init, data, param in variants:
        acc = {t: [] for t in steps}
        for s in SEEDS:
            E, X, W = setup(s)
            if data == "population":
                X = population_rows()
            W0 = init_variant(W, E, init)
            for t, G in train(E, X, W0, steps, param=param).items():
                acc[t].append(G)
        for t in steps:
            L = acc[t]
            errs = [n_err(G) for G in L]
            zalt = sum(sum(n_err(zero_cross(G, P)) for G in L) == 0 for P in ALTS)
            print(json.dumps(dict(part="interv", variant=name, step=t, errors=int(sum(errs)),
                                  seeds_with_errors=int(sum(e > 0 for e in errs)),
                                  after_original_split=int(sum(n_err(zero_cross(G, ORIG)) for G in L)),
                                  zero_error_alternatives=int(zalt),
                                  alpha=float(np.mean([np.trace(G) / 8 for G in L])),
                                  mean_offdiag_abs=float(np.mean([np.abs(G[OFF]).mean() for G in L])))), flush=True)
        e = [sum(n_err(G) for G in acc[t]) for t in steps]
        L = acc[400]
        log(f"  {name:10s} | {'/'.join(map(str, e))} | {sum(n_err(G) > 0 for G in L)}/32, "
            f"{sum(n_err(zero_cross(G, ORIG)) for G in L)}, "
            f"{sum(sum(n_err(zero_cross(G, P)) for G in L) == 0 for P in ALTS)}/34, "
            f"{np.mean([np.trace(G) / 8 for G in L]):.2f}, {np.mean([np.abs(G[OFF]).mean() for G in L]):.3f}")


def part_extra():
    """(a) symmetric / whitened init WITH the population loss (theorem regime: expect 0 errors);
    (b) direct Adam on G run long enough to compare with the pilot at matched progress alpha."""
    steps = [25, 50, 100, 200, 400]
    for name, init in (("symmetric+population", "symmetric"), ("whiten_sum+population", "whiten_sum")):
        acc = {t: [] for t in steps}
        for s in SEEDS:
            E, _, W = setup(s)
            for t, G in train(E, population_rows(), init_variant(W, E, init), steps).items():
                acc[t].append(G)
        e = [sum(n_err(G) for G in acc[t]) for t in steps]
        print(json.dumps(dict(part="extra", variant=name, steps=steps, errors=e)), flush=True)
        log(f"[extra] {name:22s} errors at 25/50/100/200/400: {'/'.join(map(str, e))}")
    # matched-alpha comparison, factored (pilot) vs direct, both with the sampled data
    fac_steps = list(range(5, 401, 5))
    dir_steps = list(range(25, 6001, 25))
    fac = {t: [] for t in fac_steps}
    dirc = {t: [] for t in dir_steps}
    for s in SEEDS:
        E, X, W = setup(s)
        for t, G in train(E, X, W, fac_steps).items():
            fac[t].append(G)
        for t, G in train(E, X, W, dir_steps, param="direct").items():
            dirc[t].append(G)

    def curve(acc):
        return [(float(np.mean([np.trace(G) / 8 for G in L])), int(sum(n_err(G) for G in L)), t)
                for t, L in sorted(acc.items())]
    cf, cd = curve(fac), curve(dirc)
    log("[extra] matched progress: alpha | factored (pilot) errors @step | direct errors @step")
    for a_target in (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 4.5):
        f = min(cf, key=lambda r: abs(r[0] - a_target))
        d = min(cd, key=lambda r: abs(r[0] - a_target))
        rec = dict(part="extra", variant="matched_alpha", alpha_target=a_target,
                   factored=dict(alpha=f[0], errors=f[1], step=f[2]), direct=dict(alpha=d[0], errors=d[1], step=d[2]))
        print(json.dumps(rec), flush=True)
        log(f"  {a_target:3.1f} | {f[1]:5d} (α={f[0]:.2f}, step {f[2]}) | {d[1]:5d} (α={d[0]:.2f}, step {d[2]})")


def part_shared():
    """Is the step-400 off-diagonal structure fixed by the sampled training set (shared across init and
    parameterization) rather than by the initialization?  Per seed, cosine of offdiag(G_pilot at step 400)
    with: the whitened-init run (step 400), the direct-Adam run at the step whose alpha is closest to the
    pilot's, the population-loss run (step 400), and other seeds' pilot G (null)."""
    dir_steps = list(range(25, 6001, 25))
    pil, rows = {}, []
    for s in SEEDS:
        E, X, W = setup(s)
        Gp = train(E, X, W, [400])[400]
        Gw = train(E, X, init_variant(W, E, "whiten_sum"), [400])[400]
        Gpop = train(E, population_rows(), W, [400])[400]
        Dd = train(E, X, W, dir_steps, param="direct")
        a = np.trace(Gp) / 8
        Gd = min(Dd.values(), key=lambda G: abs(np.trace(G) / 8 - a))
        pil[s] = Gp
        rows.append(dict(part="shared", seed=s, errors=n_err(Gp), cos_whiten=cos(Gp[OFF], Gw[OFF]),
                         cos_direct=cos(Gp[OFF], Gd[OFF]), cos_population=cos(Gp[OFF], Gpop[OFF]),
                         alpha=float(a), alpha_direct=float(np.trace(Gd) / 8)))
    for r in rows:
        r["null_mean"] = float(np.mean([cos(pil[r["seed"]][OFF], pil[s2][OFF]) for s2 in SEEDS if s2 != r["seed"]]))
        print(json.dumps(r), flush=True)
    f = lambda k, rs: np.mean([r[k] for r in rs])
    for label, rs in (("all 32 seeds", rows), ("20 seeds with errors", [r for r in rows if r["errors"] > 0])):
        log(f"[shared] {label}: cos(pilot, whitened init) {f('cos_whiten', rs):.3f} | cos(pilot, direct @ matched α) "
            f"{f('cos_direct', rs):.3f} | cos(pilot, population loss) {f('cos_population', rs):.3f} | "
            f"other-seed null {f('null_mean', rs):+.3f}")


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    for name, fn in (("repro", part_repro), ("corr", part_corr), ("interv", part_interv), ("extra", part_extra),
                     ("shared", part_shared)):
        if what in (name, "all"):
            fn()
