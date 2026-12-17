#!/usr/bin/env python3
"""Q109 anchors for the R5 expected-conclusion layer (review/q109/proposal.md, review/agents/mac-claude-structure.md).

Three read-only facts about the pilot sampling (gamma = 0, 8 bits, uniform eligible negatives, seeds 100-131) and the
archived certified max-margin limits out/q101_solve_k*.jsonl (written by q101/q101_threshold.py solve):

  span    rank of the training rows X = z_q (z_q - z_n)^T as vectors in R^64, for k = 1..8, 10, 12, 16.
          If the rows span R^64, two trajectories with identical training margins at all times have identical G at
          all times, so yinnet's X231 construction (FLAT: same margins throughout, 0 vs 128 unseen errors) cannot
          occur on these samples, and the direct flow keeps no component frozen at its initial value.  Also: rank of
          the symmetric parts of the hardest rows (d = 2).  They satisfy <X, T> = 0, so the rank is at most 35, and
          rank 35 means T is the only symmetric direction that no hardest row sees.
  carry   D = G_* - G_F for the margin-normalised limits.  Share of ||D||_F^2 in Sym D, and strict errors on the
          2,048 single-bit tests of G_F, G_F + Sym D, G_F + Skew D, G_*, and of G_F plus the pieces of Sym D
          (diagonal; off-diagonal within a group; off-diagonal across the groups A = bits 1-4, B = bits 5-8).
          Descriptive: whether the joint limit's extra errors ride on the symmetric part of the difference.
  unique  the nuclear-norm solution's uniqueness flag (q22_maxmargin.nuclear_uniqueness: full rank and the tight
          constraints pin the 36 symmetric parameters; numerical) against the event C0 (I in the cone K of the
          sampled hardest rows; archive field 'cone').  On C0 the population segment I + bT, |b| <= 1, is optimal,
          so the solution cannot be unique there.
  all     the three parts in order.

Usage: python -I q109_anchors.py {span|carry|unique|all}   (JSON lines to stdout, tables to stderr)
In the repo: out/q109_anchors.jsonl is the stdout and out/q109_anchors.txt the stderr of 'all'.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import json
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "q101"))
sys.path.insert(0, os.path.join(HERE, "..", "pilot"))
import q101_threshold as T  # noqa: E402  (OUT, SEEDS, layer, sym, skew, n_err)
from q22_gd import pilot_draws, rows  # noqa: E402

KS = [1, 2, 3, 4, 5, 6, 7, 8, 10, 12, 16]
GROUP = np.array([0] * 4 + [1] * 4)
CROSS = GROUP[:, None] != GROUP[None, :]
WITHIN_OFF = (GROUP[:, None] == GROUP[None, :]) & ~np.eye(8, dtype=bool)
IU = np.triu_indices(8)
log, emit = T.log, T.emit


def archive():
    files = sorted(glob.glob(os.path.join(T.OUT, "q101_solve_k*.jsonl")))
    recs = [json.loads(line) for f in files for line in open(f)]
    return [r for r in recs if r.get("part") == "solve"]


# ------------------------------------------------------------------------------------------------------------ span
def part_span():
    log("[span] rank of the training rows in R^64 and of the symmetric parts of the hardest rows (max 35); 32 seeds")
    log("   k  rows  rank(all rows) min/max  hardest rows mean  rank(Sym hardest) min/max")
    for k in KS:
        rk, rs, n2 = [], [], []
        for s in T.SEEDS:
            _, base_neg, _ = pilot_draws(s, 16)
            X = rows(s, k, base_neg)
            X2 = X[T.layer(X) == 2].reshape(-1, 8, 8)
            S2 = ((X2 + X2.transpose(0, 2, 1)) / 2)[:, IU[0], IU[1]]
            rk.append(int(np.linalg.matrix_rank(X)))
            rs.append(int(np.linalg.matrix_rank(S2)))
            n2.append(len(X2))
        rec = dict(part="span", k=k, seeds=len(T.SEEDS), n_rows=int(len(X)), rank_min=min(rk), rank_max=max(rk),
                   hard_rows_mean=float(np.mean(n2)), rank_sym_hard_min=min(rs), rank_sym_hard_max=max(rs))
        emit(**rec)
        log(f"  {k:2d}  {rec['n_rows']:4d}  {rec['rank_min']:2d}/{rec['rank_max']:2d}                  "
            f"{rec['hard_rows_mean']:6.1f}             {rec['rank_sym_hard_min']:2d}/{rec['rank_sym_hard_max']:2d}")


# ----------------------------------------------------------------------------------------------------------- carry
def part_carry():
    R = archive()
    log("[carry] D = G_* - G_F (archived margin-normalised limits); strict errors on the 2,048 single-bit tests, "
        "summed over 32 seeds")
    log("   k  Sym share of |D|^2 mean (min-max) | errors: G_F  G_F+SymD  G_F+SkewD  G_* | seeds with errors: same order"
        " | G_F + Sym pieces: diag  within  cross | concord(+SymD, G_*)  Soff N>F  A_rel F/N mean")
    for k in sorted({r["k"] for r in R}):
        Rk = [r for r in R if r["k"] == k]
        share, tot = [], dict.fromkeys(("F", "sym", "skew", "N", "diag", "within", "cross"), 0)
        seeds = dict.fromkeys(tot, 0)
        concord = 0
        for r in Rk:
            GF, GN = np.array(r["G_F"]), np.array(r["G_N"])
            D = GN - GF
            Ds, Da = T.sym(D), T.skew(D)
            n2 = float(np.sum(D ** 2))
            share.append(float(np.sum(Ds ** 2)) / n2 if n2 > 1e-24 else 1.0)
            e = dict(F=T.n_err(GF), sym=T.n_err(GF + Ds), skew=T.n_err(GF + Da), N=T.n_err(GN),
                     diag=T.n_err(GF + np.diag(np.diag(Ds))), within=T.n_err(GF + Ds * WITHIN_OFF),
                     cross=T.n_err(GF + Ds * CROSS))
            for key, v in e.items():
                tot[key] += v
                seeds[key] += int(v > 0)
            concord += int((e["sym"] > 0) == (e["N"] > 0))
            if e["F"] != r["F"]["errors"] or e["N"] != r["N"]["errors"]:
                raise SystemExit(f"archive error counts do not reproduce at k={k} seed {r['seed']}")
        soff = float(np.mean([r["N"]["Soff_rel"] > r["F"]["Soff_rel"] for r in Rk]))
        aF = float(np.mean([r["F"]["A_rel"] for r in Rk]))
        aN = float(np.mean([r["N"]["A_rel"] for r in Rk]))
        rec = dict(part="carry", k=k, seeds=len(Rk), sym_share_mean=float(np.mean(share)),
                   sym_share_min=float(np.min(share)), sym_share_max=float(np.max(share)),
                   errors={key: int(v) for key, v in tot.items()}, seeds_with_errors={key: int(v) for key, v in
                                                                                     seeds.items()},
                   concord_sym_vs_N=concord / len(Rk), frac_Soff_N_gt_F=soff, A_rel_F_mean=aF, A_rel_N_mean=aN)
        emit(**rec)
        log(f"  {k:2d}  {rec['sym_share_mean']:.3f} ({rec['sym_share_min']:.3f}-{rec['sym_share_max']:.3f})"
            f"            | {tot['F']:5d} {tot['sym']:8d} {tot['skew']:9d} {tot['N']:5d}"
            f" | {seeds['F']:2d} {seeds['sym']:2d} {seeds['skew']:2d} {seeds['N']:2d}"
            f"            | {tot['diag']:5d} {tot['within']:6d} {tot['cross']:6d}"
            f"           | {rec['concord_sym_vs_N']:.2f}        {soff:.2f}     {aF:.3f}/{aN:.3f}")


# ---------------------------------------------------------------------------------------------------------- unique
def part_unique():
    R = archive()
    log("[unique] nuclear-norm solution unique (numerical flag) against C0 = I in K; rank of the archived G_*")
    log("   k  C0  unique  unique|not C0  non-unique|C0  rank G_* min")
    tot = dict(notc0=0, notc0_unique=0, c0=0, c0_nonunique=0)
    for k in sorted({r["k"] for r in R}):
        Rk = [r for r in R if r["k"] == k]
        c0 = [r for r in Rk if r["cone"]]
        nc = [r for r in Rk if not r["cone"]]
        rec = dict(part="unique", k=k, seeds=len(Rk), C0=len(c0), C0_frac=len(c0) / len(Rk),
                   unique=sum(r["nuc_unique"] for r in Rk), not_C0=len(nc),
                   unique_given_not_C0=sum(r["nuc_unique"] for r in nc),
                   nonunique_given_C0=sum(not r["nuc_unique"] for r in c0),
                   rank_GN_min=min(int(np.linalg.matrix_rank(np.array(r["G_N"]), tol=1e-6)) for r in Rk))
        tot["notc0"] += len(nc)
        tot["notc0_unique"] += rec["unique_given_not_C0"]
        tot["c0"] += len(c0)
        tot["c0_nonunique"] += rec["nonunique_given_C0"]
        emit(**rec)
        log(f"  {k:2d}  {len(c0):2d}  {rec['unique']:4d}    {rec['unique_given_not_C0']:3d}/{len(nc):<3d}"
            f"        {rec['nonunique_given_C0']:3d}/{len(c0):<3d}       {rec['rank_GN_min']}")
    emit(part="unique_total", **tot)
    log(f"  all k: unique on {tot['notc0_unique']}/{tot['notc0']} not-C0 samples; non-unique on "
        f"{tot['c0_nonunique']}/{tot['c0']} C0 samples")


if __name__ == "__main__":
    part = sys.argv[1] if len(sys.argv) > 1 else "all"
    parts = dict(span=part_span, carry=part_carry, unique=part_unique)
    if part == "all":
        for f in parts.values():
            f()
    elif part in parts:
        parts[part]()
    else:
        raise SystemExit(__doc__)
