"""七块线性响应与 Mac 存档。运行 python -IB q101_cross_q21.py > out/q101_cross_q21.txt。"""
from itertools import product
import json
from subprocess import check_output

import numpy as np
from scipy.linalg import block_diag, helmert
from scipy.special import betainc, expit

I = np.eye(8)


def archive(name):
    path = f"ba755de:review/checks-indep/out/q21_{name}.jsonl"
    return list(map(json.loads, check_output(["git", "show", path]).splitlines()))


def basis():
    yield "I", [I/np.sqrt(8)]
    yield "T", [np.diag([1.]*4+[-1.]*4)/np.sqrt(8)]
    yield "D6", [np.diag(q) for q in block_diag(helmert(4), helmert(4))]
    for cross in (False, True):
        pairs = [(i, j) for i in range(8) for j in range(i+1, 8) if (i < 4 <= j) == cross]
        for name, sign in (("S", 1), ("K", -1)):
            yield name + ("C" if cross else "W"), [
                (np.outer(I[i], I[j]) + sign*np.outer(I[j], I[i]))/np.sqrt(2) for i, j in pairs]


def blocks():
    s = np.array(list(product((-1, 1), repeat=8)))
    masks = np.array([m for m in product((0, 1), repeat=8) if any(m[:4]) and any(m[4:])])
    X = (s[:, None, :, None]*s[:, None, None, :]*masks[None, :, None, :]/2).reshape(-1, 64)
    r = X[:, ::9].sum(axis=1)
    rates, = archive("rates")
    blocks = {key: np.reshape(block, (-1, 64)) for key, block in basis()}
    Q = np.vstack(list(blocks.values()))
    assert np.allclose(Q @ Q.T, np.eye(64))
    err = 0
    for l in range(2, 9):
        A = X[2*r == l]
        H = A.T @ A/len(A)
        for key, blk in blocks.items():
            err = max(err, np.abs(blk @ H - rates["c_dc"][key][str(l)]*blk).max())
    print("class moment max error", err)
    assert err < 1e-13
    for a in (0., 1., 4., 12., 100.):
        w = expit(-a*r)
        f = (w @ r)/8
        H = X.T @ ((w*(1-w))[:, None]*X)/f
        print(f"alpha={a:g}", *(f"{k}={(A@H*A).sum()/len(A):.8f}" for k, A in blocks.items()))
        if a != 1:
            continue

        def response(E, joint):
            G = a*(I+E)
            F = (expit(-(X @ G.ravel())) @ X).reshape(8, 8)
            if joint:
                U, d, Vt = np.linalg.svd(G)
                F = (U*d) @ U.T @ F + F @ (Vt.T*d) @ Vt
            return (8*F/F.trace()-I-E)/a

        E = (np.arange(64).reshape(8, 8)-31.5)/200
        for joint in (False, True):
            dilution = (E-E.T)/2 if joint else E
            theory = -(H @ E.ravel()).reshape(8, 8) - dilution/a
            print("joint" if joint else "direct", "nonlinear error at eps=.04,.02,.01",
                  *(f"{np.linalg.norm(response(h*E, joint)-h*theory):.8g}" for h in (.04, .02, .01)))


def readouts():
    print("H=16 expected errors", 2048*betainc(8, 8, .5-np.sqrt(2)/8))
    u, = archive("universality")
    rows = u["rows"]
    ratios = [x["d_2_4"]/x["d_3_4"] for x in rows]
    print("scale comparison n, identical counts, distance ratio range", len(rows),
          sum(len(set(x["errors"]))==1 for x in rows), min(ratios), max(ratios))
    print("flow H sigma n censored mac_used mac_median all_median sim_over_linear_median")
    for param, H, sigma in ([("factored", h, "1e-3") for h in (8, 12, 16, 24, 32, 48, 64)]
                            + [(p, 16, s) for p in ("factored", "direct") for s in ("0.1", "0.354", "1.0")]):
        trials = [x for x in archive(f"{param}_{H}_{sigma}") if x["part"] == "flows_run"]
        a = np.array([x["alpha_clear"] for x in trials])
        p = np.array([x["pred_alpha_clear"] for x in trials])
        ok = np.isfinite(a)
        if param == "factored" and float(sigma) < .05:
            ok &= np.array([x["W0_errors"] > 0 for x in trials])
        nz = ok & (p > 0)
        print(param, H, sigma, len(a), (~np.isfinite(a)).sum(), ok.sum(), *(f"{v:.7f}" for v in
              (np.median(a[ok]), np.median(a), np.median(a[nz]/p[nz]))))


if __name__ == "__main__":
    blocks()
    readouts()
