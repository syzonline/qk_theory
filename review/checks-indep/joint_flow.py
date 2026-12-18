"""Check reduced logistic flows against both original 16 x 8 factors."""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
sys.path.insert(0, str(Path(__file__).resolve().parent))
from joint_law import SOURCE, I, X, Z, cycle, designs, rows, sign


def integrate(support, gram, times, crossing=False):
    # tau' is the mean logistic derivative magnitude. No symmetry reduction.
    h = np.linalg.cholesky(gram).T
    initial = np.r_[np.kron(np.eye(2), h).ravel(), 0.]
    a = np.concatenate([rows(laws[name]) for name, _ in support]).reshape(-1, 64)/2
    prob = np.repeat([p/256 for _, p in support], 256)

    def factors(y):
        w = y[:-1].reshape(16, 16)
        return w[:, :8], w[:, 8:]

    def scores(y):
        u, v = factors(y)
        return u.T @ v

    def rhs(tau, y):
        u, v = factors(y)
        m = a @ (u.T @ v).ravel()
        w = prob*np.exp(m.min()-np.logaddexp(0., m))
        f = ((w/w.sum()) @ a).reshape(8, 8)
        dt = np.exp(m.min())/w.sum() if crossing else 0.
        return np.r_[np.column_stack((v @ f.T, u @ f)).ravel(), dt]

    def repaired(tau, y):
        return sign(scores(y))[target]

    if crossing:
        target = tuple(np.argwhere(sign(gram) < 0)[0])
        repaired.direction = 1
        repaired.terminal = True
    sol = solve_ivp(rhs, (0, times[-1]), initial, t_eval=times, method="DOP853",
                    rtol=2e-11, atol=1e-12, events=repaired if crossing else None)
    assert sol.success
    if crossing:
        assert len(sol.t_events[0]) == 1 and sol.t_events[0][0] > 0
        y = sol.y_events[0][0]
        margins = sign(scores(y))
        bad = sign(gram) < 0
        assert np.max(np.abs(margins[bad])) < 1e-8 and np.min(margins[~bad]) > 0
        return np.log(y[-1])
    return [scores(y) for y in sol.y.T]


def compare():
    with (SOURCE / "dynamics.csv").open() as f:
        ref = list(csv.DictReader(f))
    ref = [row for row in ref if float(row["tau"]) <= 20]
    gs = integrate([("B", 1.)], I, [float(r["tau"]) for r in ref])
    errors = []
    for g, row in zip(gs, ref):
        m = (rows(laws["B"])*g).sum((1, 2))/2
        err = (sign(g) < 0).sum()
        assert err == int(row["errors"])
        for key, value in [("min_margin", m.min()), ("max_margin", m.max())]:
            errors.append(abs(value-float(row[key]))/max(1, abs(value)))
        if float(row["tau"]) >= 15:
            print("B tau", row["tau"], "errors", err, "training margin range", m.min(), m.max())
    assert max(errors) < 2e-7
    print("B", len(gs), "checkpoints, max scaled margin deviation", max(errors))
    h = I + .75*X - .5*Z
    cycle_h = I + .6*cycle.D
    for name, gram, expected in (("A", I, [0, 0]), ("C", h, [256, 0]), ("D0", h, [256, 256]),
                                 ("E", cycle_h, [512, 0]), ("F", cycle_h, [512, 512])):
        gs = integrate([(name, 1.)], gram, [.1, 12.])
        counts = [int((sign(g) < 0).sum()) for g in gs]
        print(name, "errors at tau=0.1,12", counts)
        assert counts == expected
    print("E log physical crossing time", integrate([("E", 1.)], cycle_h, [16.], True))
    with (SOURCE / "matching.csv").open() as f:
        ref = next(csv.DictReader(f))
    eps = np.exp(-float(ref["L"]))
    t = integrate([("C", eps), ("D0", 1-eps)], h, [24.], True)
    print("mixture L=5 log physical crossing time", t, "reference", ref["log_t"])
    assert abs(t-float(ref["log_t"])) < 1e-7


if __name__ == "__main__":
    laws = dict(designs())
    compare()
