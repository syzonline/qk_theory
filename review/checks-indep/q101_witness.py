"""Check the eight-bit, one-mask example of review/q101/witness.md.

From review/checks-indep run python3 -IB q101_witness.py > out/q101_witness.txt.
Static, tie and count checks use integers. The ODE check independently evaluates
the average logistic gradient over all 256 rows and the closed trajectory.
"""
from itertools import product

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import expit


S = np.array(list(product((-1, 1), repeat=8)), dtype=np.int64)
I = np.eye(8, dtype=np.int64)
CORE = np.array([1, 1, 1, 0, 1, 1, 1, 0], dtype=np.int64)
P = np.outer(CORE, CORE)                          # 6 P_0
Q = 6*np.diag(CORE) - P                            # 6 P_perp
R = 6*I - P - Q                                    # 6 P_s
PROJ = np.stack([P, Q, R]) / 6
A72 = -4*P + 2*Q + 3*R                            # 72 X_1
B72 = 6*R                                         # 72 X_0


def build():
    mask = np.zeros_like(S)
    special = np.zeros(len(S), dtype=bool)
    for i, s in enumerate(S):
        majority = int(s @ CORE)
        if abs(majority) == 4:
            j, = np.flatnonzero((s*majority < 0) & (CORE == 1))
            mask[i, [j, 7 if j < 4 else 3]] = 1
            special[i] = True
        else:
            mask[i, [3, 7]] = 1
    assert np.all(mask[:, :4].sum(1) == 1) and np.all(mask[:, 4:].sum(1) == 1)
    X2 = S[:, :, None]*(S*mask)[:, None, :]
    assert special.sum() == 48
    for hit, mean in ((special, A72), (~special, B72)):
        assert np.array_equal(36*X2[hit].sum(0), hit.sum()*mean)
    # Check the coefficient of x, y, z in every training margin, scaled by 12.
    slopes = X2.reshape(256, 64) @ np.stack([P, Q, R]).reshape(3, 64).T
    assert np.all(slopes[special] == [-4, 10, 6])
    assert np.all(slopes[~special] == [0, 0, 12])
    print("256 legal masks; special/ordinary 48/208; conditional means and slopes exact")
    return X2


def counts(g):
    diff = (S @ g)*S
    return int((diff < 0).sum()), int((diff == 0).sum())


def static_checks(X2):
    # All three matrices are scaled by 36.
    direct = -4*P + 2*Q + 6*R
    shared = 12*R
    full = -9*P + 6*R
    assert np.array_equal(2*direct, 2*A72+B72)
    assert np.array_equal(6*A72+B72, 12*(-2*P+Q+2*R))
    # Nuclear dual M=3X_1+X_0/2. Its singular values on the three blocks
    # are 1,1/2,1. Only symmetric coefficients on P_0+P_s remain possible.
    basis = np.stack([CORE, I[3], I[7]]).T
    signed = basis * np.array([-1, 1, 1])
    H = signed.T @ X2 @ basis
    H = H + H.transpose(0, 2, 1)
    r, c = np.triu_indices(3)
    H = H[:, r, c]
    # Exact positive Gram determinant by fraction-free elimination.
    gram = (H.T @ H).astype(object)
    last = 1
    for i in range(6):
        pivot = gram[i, i]
        assert pivot > 0
        tail = gram[i+1:, i+1:]*pivot - np.outer(gram[i+1:, i], gram[i, i+1:])
        assert (tail % last == 0).all()
        gram[i+1:, i+1:] = tail // last
        last = pivot
    print("Both dual identities hold. Compressed rank=6, Gram determinant =", last)
    for name, g, expected, nuclear6 in (
        ("direct", direct, (288, 480), 26),
        ("shared", shared, (0, 1536), 24),
        ("full", full, (768, 480), 21),
    ):
        assert ((X2*g).sum((1, 2)) >= 72).all()
        assert ((X2*g).sum((1, 2)) == 72).all() == (name != "shared")
        # Derive 6N from the known projector eigenspaces.
        assert sum(abs((g*t).sum()) for t in (P, Q, R)) == 36*nuclear6
        assert counts(g) == expected
        print("%s static, 6*nuclear=%d, (errors, ties)=%s" % (name, nuclear6, expected))
    for x, y, expected in ((0, 1, (0, 48)), (-1, 2, (48, 240)), (-2, 1, (288, 480)),
                           (-1, 1, (288, 0)), (-3, 1, (768, 0))):
        assert counts(x*P+y*Q+R) == expected
    print("Thresholds x=0, 2x+y=0, x+2y=0 have (errors,ties) (0,48), (48,240), (288,480)")


def assemble(v):
    return np.einsum("i,ijk->jk", v, PROJ)


def modes(g, case):
    if case == "direct":
        return None, 3*g
    if case == "shared":
        return np.full(3, g), np.inf
    if case == "early":
        return np.array([3., 1., 1.]), 1.5*np.arctanh(g/3)
    if case == "delayed":
        return np.full(3, g/np.tanh(4.)), 6.
    raise ValueError(case)


def coordinates(h, u):
    return np.array([-h/3, h/6, h/4+u/2])


def coeffs(g, a, h, u):
    r = coordinates(h, u)
    if a is None:
        return g+r
    return ((g+a)*np.exp(2*r)+(g-a)*np.exp(-2*r))/2


def lift(g, a, h, u):
    r = coordinates(h, u)
    plus = assemble(np.sqrt((a+g)/2)*np.exp(r))
    minus = assemble(np.sqrt((a-g)/2)*np.exp(-r))
    return np.vstack([plus, minus]), np.vstack([plus, -minus])


def ode_checks(X2):
    g = 0.005
    X = X2/2
    for case, rank, eventual in (("direct", None, 288), ("shared", 8, 0),
                                 ("early", 16, 768), ("delayed", 16, 768)):
        a, _ = modes(g, case)
        if a is not None:
            U, V = lift(g, a, 0., 0.)
            assert np.linalg.matrix_rank(np.hstack([U, V])) == rank
            assert np.allclose(U.T @ V, g*I, atol=1e-14)
            assert np.allclose(U.T @ U, assemble(a)) and np.allclose(V.T @ V, assemble(a))
        err = 0.
        for h, u in ((0., 0.), (.13, .35), (.73, .88)):
            x, y, z = coeffs(g, a, h, u)
            G = assemble([x, y, z])
            raw = np.einsum("nij,ij->n", X, G)
            F = np.einsum("n,nij->ij", expit(-raw), X)/len(X)
            dh = 3*expit(x/3-5*y/6-z/2)/16
            du = 13*expit(-z)/16
            dr = coordinates(dh, du)
            vel = F
            if a is not None:
                U, V = lift(g, a, h, u)
                assert np.allclose(U.T @ V, G, atol=1e-14)
                vel = (V @ F.T).T @ V + U.T @ (U @ F)
                r = coordinates(h, u)
                dr *= (g+a)*np.exp(2*r) - (g-a)*np.exp(-2*r)
            err = max(err, np.linalg.norm(vel-assemble(dr)))
        assert err < 1e-12
        # Signs on the six core coordinates are independent of the positive z.
        x, y, _ = coeffs(g, a, 30., 0.)
        assert counts(assemble([x, y, 1.])) == (eventual, 0)
        print("%s stack rank=%s, max velocity discrepancy %.3g, h=30 (errors,ties)=%s"
              % (case, rank, err, (eventual, 0)))


def run(g, case, match=False):
    a, h0 = modes(g, case)

    def rhs(h, state):
        x, y, z = coeffs(g, a, h, state[0])
        m1 = -x/3+5*y/6+z/2
        return [(13/3)*np.exp(np.logaddexp(0, m1)-np.logaddexp(0, z)),
                (16/3)*(1+np.exp(m1))]

    end = h0
    if match:
        end = max(h0, 6*g) if np.isfinite(h0) else 1.
    sol = solve_ivp(rhs, (0., end), [0., 0.], method="DOP853", dense_output=True,
                    rtol=3e-12, atol=3e-15, max_step=.025)
    assert sol.success

    def sample(h):
        u, t = sol.sol(h)
        x, y, z = coeffs(g, a, h, u)
        return (x+5*y+2*z)/8, t, x, y, z

    if match:
        sizes = []
        for progress in (2., 4.):
            h = brentq(lambda h: sample(h)[0]-progress*g, 0., end)
            alpha, t, x, y, z = sample(h)
            assert abs(alpha-progress*g) < 1e-10
            sizes.append(counts(assemble([x, y, z])))
        print("%s matched alpha/g=2,4, (errors,ties): %s" % (case, sizes))
        return sizes
    alpha, t, x, y, z = sample(h0)
    assert abs(x) < 1e-10*g and min(y, z) > 0
    return alpha/g, t/g


def onset():
    print("First x=0, each pair (alpha/g,t/g)")
    print("g        early                  direct                 delayed")
    for g in (.05, .005, .0005, .00005):
        early, direct, delayed = [run(g, case) for case in ("early", "direct", "delayed")]
        assert all(e < d < l for e, d, l in zip(early, direct, delayed))
        assert delayed[0] >= 5*np.exp(2)/8 and delayed[1]*g >= 32.
        print("%-8g" % g, *("(%10.7g,%10.7g)" % row for row in (early, direct, delayed)))
    assert np.allclose(early, [19/12, 16/3], rtol=2e-4)
    assert np.allclose(direct, [3., 32.], rtol=2e-4)
    print("At g=.005")
    for case, expected in (("early", [288, 768]), ("direct", [0, 48]),
                           ("delayed", [0, 0]), ("shared", [0, 0])):
        pairs = run(.005, case, match=True)
        assert pairs == [(n, 0) for n in expected]


if __name__ == "__main__":
    X2 = build()
    static_checks(X2)
    ode_checks(X2)
    onset()
