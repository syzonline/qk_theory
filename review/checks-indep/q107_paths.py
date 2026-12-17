"""八位总体的约化 KKT。运行 python -IB q107_paths.py > out/q107_paths.csv。"""
import csv
import json
from itertools import product
from subprocess import check_output
import sys

import numpy as np
from scipy.linalg import helmert, block_diag
from scipy.optimize import root

gamma = .2
lam = 2 * np.arctanh(gamma)
# 原坐标依次是 8 个对角、15、51。未知数是两组内零和坐标、15、51、单位 T。
D = np.r_[np.ones(4), -np.ones(4), 0., 0.]
B = np.vstack((block_diag(helmert(4), helmert(4), np.eye(2)), D / np.sqrt(8)))
Y = B @ np.r_[np.zeros(4), np.log1p(-gamma**2), 0., 0., 0., lam, 0.]
Y[-1] = 0.


def design():
    rows, weights = [], []
    for mask in product((0, 1), repeat=8):
        i, j = sum(mask[:4]), sum(mask[4:])
        if min(i, j) == 0:
            continue
        c = 0
        if j == mask[4] == 1:
            if i in (1, 3):
                c = 1
            elif mask[:4] in ((1, 1, 0, 0), (0, 0, 1, 1)):
                c = -4
        for sign in (-1, 1):
            rows.append((*mask, sign * mask[4], sign * mask[0]))
            weights.append(1 + gamma * sign * c)
    X = np.array(rows) / 2
    return X @ B.T, X[:, :8].sum(axis=1), X @ D, np.array(weights)


Z, depth, tilt, weight = design()


def equations(x, a, nuclear):
    # 使用整数计数构成的 tilt，硬层不会在 T 行留下舍入噪声。
    z = Z @ x
    w = weight / (1 + np.exp(-a * depth - z))
    force = w * np.exp(-a * (depth - 1) - z)
    scale = 8 / (force @ depth)
    lhs = scale * (force @ Z)
    rhs = x / a
    if nuclear:
        y = x @ B
        h, j = 2 * a + y[0] + y[4], y[8] - y[9]
        norm = np.sqrt(h*h + j*j)
        cosine, sine = h / norm, j / norm
        Q = np.array([cosine, 1, 1, 1, cosine, 1, 1, 1, sine, -sine])
        rhs = 8 * (B @ Q) / (6 + 2*cosine)
        # T 方程乘 exp(a/2)，仅用非硬层。极因子在 T 上恒为零。
        soft = depth > 1
        coeff = w[soft] * np.exp(-a * (depth[soft] - 1.5) - z[soft])
        lhs[-1] = scale * (coeff @ tilt[soft]) / np.sqrt(8)
        rhs[-1] = 0.
    return lhs - rhs


def jac(x, *args):
    return np.column_stack([equations(x + 1j*1e-24*v, *args).imag / 1e-24 for v in np.eye(9)])


def main():
    path = "ba755de:review/checks-indep/out/q101_paths.jsonl"
    data = [json.loads(r) for r in check_output(["git", "show", path]).splitlines()]
    archive = {(r["kind"], r["alpha"]): r for r in data if "alpha" in r}
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("kind alpha scaled15 scaled51 T scaled_residual cond_unscaled cond_scaled mac_delta15 mac_delta51 mac_deltaT".split())
    for kind in ("nuclear", "frobenius"):
        nuclear = kind == "nuclear"
        x = Y.copy()
        for a in (8, 12, 16, 24, 32, 48, 128, 512, 1024):
            x = root(equations, x, jac=jac, args=(a, nuclear), tol=1e-12).x
            err = np.linalg.norm(equations(x, a, nuclear), np.inf)
            assert err < 1e-12
            g = x @ B
            assert min(a + g[:8]) > 0 and (a+g[0])*(a+g[4]) > g[8]*g[9]
            J = jac(x, a, nuclear)
            cond = np.linalg.cond(J)
            # J_raw = diag(1,...,exp(-a/2)) J。用逆矩阵计算小奇异值。
            raw = J.copy()
            if nuclear:
                raw[-1] *= np.exp(-a/2)
            inv = np.linalg.inv(J)
            if nuclear:
                inv[:, -1] *= np.exp(a/2)
            unscaled = np.linalg.norm(raw, 2) * np.linalg.norm(inv, 2)
            coeff = np.array([a*(g[8]-lam)/lam, a*g[9]/lam, x[-1]/np.sqrt(8)])
            row = archive.get((kind, a))
            diffs = [row[k]-v for k, v in zip(("scaled_fwd", "scaled_rev", "T_coef"), coeff)] if row else []
            out.writerow([kind, a, *(f"{v:.12g}" for v in (*coeff, err, unscaled, cond, *diffs)), *([""]*(3-len(diffs)))])


if __name__ == "__main__":
    main()
