"""初值对照。运行 OPENBLAS_NUM_THREADS=1 python -IB q107_initial.py > out/q107_initial.csv。"""
import sys
from pathlib import Path

import numpy as np
from numpy.linalg import norm
from scipy.integrate import solve_ivp
from scipy.special import expit

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q107_second import I, T, init, model, proj


def track(X, start):
    """以正的时间变换跟踪因子，用事件记录进度，无需假设启动时迹单调。"""
    def score(y):
        u, v = y.reshape(2, 16, 8)
        return u.T @ v

    def field(_, y):
        u, v = y.reshape(2, 16, 8)
        G = u.T @ v
        F = (expit(-X @ G.ravel()) @ X).reshape(8, 8)
        F *= 8 / (F.trace() * max(1, G.trace()/4))
        return np.stack([v @ F.T, u @ F]).ravel()

    events = []
    for a in (64, 128, 256):
        def hit(_, y, a=a):
            return score(y).trace()/8 - a
        hit.direction = 1
        hit.terminal = a == 256
        events.append(hit)
    sol = solve_ivp(field, (0, 400), np.stack(start).ravel(), method="DOP853",
                    events=events, rtol=2e-11, atol=1e-13)
    assert sol.status == 1
    for rows in sol.y_events:
        yield rows[0].reshape(2, 16, 8)


def main():
    print("k,seed,init,nplus,nminus,alpha,b,delta_abs,delta_rel,delta_drift,err1,err2,err2_bal")
    seed = 100
    eye = np.eye(16, 8)
    for k in (8, 12, 16, 32):
        X, gu, gv = init(seed, 16, k)
        Y, coeff, _, _ = model(X)
        for label, U, V in (("scalar", eye/np.sqrt(2), eye/np.sqrt(2)),
                            ("Gaussian", gu, gv), ("inertia", eye, eye/2)):
            delta = U@U.T - V@V.T
            eig = np.linalg.eigvalsh(delta)
            for u, v in track(X, (U, V)):
                G = u.T @ v
                a = G.trace()/8
                b = (G*T).sum()/(8*a)
                # 代入当前归一化因子和 b，只作有限时刻诊断。
                e1, e2, _ = coeff(b) if label == "scalar" else coeff(b, u/np.sqrt(a), delta)
                _, bal, _ = coeff(b)
                diff = a*(proj(G)-Y)-e1
                errors = (norm(diff-z/a)/norm(e1) for z in (0, e2, bal))
                drift = norm(u@u.T-v@v.T-delta)
                values = (a, b, norm(delta), norm(delta)/a, drift, *errors)
                print(k, seed, label, (eig > 1e-12).sum(), (eig < -1e-12).sum(),
                      *(f"{z:.10g}" for z in values), sep=",", flush=True)


if __name__ == "__main__":
    main()
