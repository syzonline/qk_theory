"""Q101. From review/checks-indep run python3 -IB q101_local.py > out/q101_local.txt.

The two eight-bit examples use integer certificates. Floating-point tests below
check the polar/preconditioner identity and Proposition C correction numerically.
"""
from itertools import product
from math import comb, log10
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from indep_flows import build_data, canonical  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

SIGNS = np.array(list(product((-1, 1), repeat=8)), dtype=np.int64)
MASKS = np.array([m for m in product((0, 1), repeat=8) if sum(m[:4]) and sum(m[4:])],
                 dtype=np.int64)
I = np.eye(8)
T = np.diag([1] * 4 + [-1] * 4)


def counts(g):
    z = (SIGNS @ g) * SIGNS
    return int((z < 0).sum()), int((z == 0).sum())


def no_exact_optimizer():
    # At u=+1 omit masks touching bit 1. At u=-1 omit masks touching bit 5.
    # 2G_N and 5G_0, in that order, where G_0 uses zero symmetric traceless penalty.
    hard = MASKS[MASKS.sum(axis=1) == 2]
    results = []
    for scale, x, a in ((2, 1, 1), (5, 1, 4)):
        g = scale * np.eye(8, dtype=np.int64)
        g[0, 0] = g[4, 4] = x
        g[0, 4], g[4, 0] = a, -a
        for s in SIGNS:
            keep = hard[:, 0 if s[0] == s[4] else 4] == 0
            assert keep.sum() == 12
            assert ((hard[keep] @ (s * (s @ g))) == 2 * scale).all()
        results.append(counts(g))
    assert results == [(0, 256), (256, 0)]
    print("k=12, (errors,ties) for invariant nuclear and surrogate solutions:", results)


def chart(v):
    x, a, b, y, w, c, z = v
    g = np.diag([x, c, c, c, y, y, z, z])
    g[0, 4:6], g[4:6, 0], g[4, 5], g[5, 4] = b, a, w, w
    return g


def assignments(u, v):
    # One-based bits. Each tuple is (family r, mask support, weight).
    if u == v == 1:
        for l, j, weight in [(2, 5, 2), (3, 5, 1), (3, 6, 1), (4, 6, 2)]:
            yield 3, [l, j, j + 2], weight
            yield 7, [1, j, *sorted({2, 3, 4} - {l})], weight
    elif u == v == -1:
        yield 4, [1, 7, 8], 1
        yield 5, [1, 2, 3, 4, 5, 6], 1
    else:
        j = 5 if u == 1 else 6
        yield 1, [11 - j, 2, 3, 4], 1
        for l in (2, 3, 4):
            yield 2, [j, l], 1
        yield 6, [1, 7, 8], 1


def reversed_design():
    # Eight sets of eight conditional queries. Unused slots repeat valid masks
    # with zero multiplier. Return 2X so all comparisons are integral.
    seen, rows = set(), []
    for u, v in product((-1, 1), repeat=2):
        choices = list(assignments(u, v))
        for h, (r0, r1, r2) in enumerate(product((-1, 1), repeat=3)):
            idx, bits, wt = choices[h % len(choices)]
            mask = np.array([i in bits for i in range(1, 9)], dtype=np.int64)
            assert mask[:4].any() and mask[4:].any()
            for p, q, t in product((-1, 1), repeat=3):
                s = r0 * np.array([1, p, q, t, u, v, p*q*r1, q*t*r2])
                seen.add(tuple(s))
                rows.append((np.outer(s, mask*s), idx, wt if h < len(choices) else 0, s))
    assert seen == set(map(tuple, SIGNS)) and len(rows) == len(seen)
    return tuple(map(np.array, zip(*rows)))


def rank_mod(matrix, prime):
    a, rank = matrix.copy() % prime, 0
    for j in range(a.shape[1]):
        candidates = np.flatnonzero(a[rank:, j])
        if not candidates.size:
            continue
        i = rank + candidates[0]
        a[[rank, i]] = a[[i, rank]]
        a[rank] = a[rank] * pow(int(a[rank, j]), -1, prime) % prime
        a[rank+1:] = (a[rank+1:] - a[rank+1:, j, None]*a[rank]) % prime
        rank += 1
    return rank


def event_mass(queries, good, required):
    capacities = []
    for u, v in product((1, -1), repeat=2):
        hit = (queries[:, 0]*queries[:, 4] == u) & (queries[:, 0]*queries[:, 5] == v)
        assert hit.sum() == 64
        g, = np.unique(good[hit].sum(axis=1))
        capacities.append((int(g), int(required[hit].sum())))
    print("  (feasible masks, fixed-query count) for ++,+-,-+,--:", capacities)
    for k in [1, 4, 12, min(g for g, _ in capacities)]:
        log_mass = sum(m*log10(comb(g-1, k-1))+(64-m)*log10(comb(g, k))
                       - 64*log10(comb(225, k)) for g, m in capacities)
        print("  k=%d, event log10 probability %.5f" % (k, log_mass))
    return capacities


def reversed_risk():
    X, idx, w, queries = reversed_design()
    n = chart([6, 0, 4, 13, -5, 4, 10])              # 13 G_N
    f = chart([262, -32, 196, 269, -133, 196, 266])  # 397 G_F
    assert ((X*n).sum(axis=(1, 2)) == 26).all()
    mf = (X*f).sum(axis=(1, 2))
    assert mf.min() == 794
    # Each row of V is 48 times a weighted average of 2X for one family.
    V = []
    for r in range(1, 8):
        wr = w * (idx == r)
        assert 48 % wr.sum() == 0
        V.append((wr @ X.reshape(-1, 64)) * (48 // wr.sum()))
    V = np.array(V)
    uf = np.array([9, 393, 72, 0, 32, 230, 0])
    assert (uf[idx-1] * w * (mf-794) == 0).all()
    assert np.array_equal(uf @ V, 48*f.ravel())

    # r = sqrt(57). 2r Q = q0 + r q1. Verify orthogonality, Q^T G_N
    # and dual membership by matching both coefficients in Z[r].
    q0 = chart([14, -4, 4, 7, 7, 0, 0])
    q1 = chart([0, 0, 0, 1, -1, 2, 2])
    assert np.array_equal(q0.T @ q0 + 57*q1.T @ q1, 228*I)
    assert not (q0.T @ q1 + q1.T @ q0).any()
    assert np.array_equal(q0.T @ n, chart([84, 24, 24, 72, 72, 0, 0]))
    assert np.array_equal(q1.T @ n, chart([0, 0, 0, 18, -18, 8, 20]))
    assert 84*144 > 2*24**2  # remaining 2x2 block is positive definite
    u0 = np.array([-165, 165, -68, -4, 102, 38, 46])
    u1 = np.array([33, -7, 24, 6, -10, 8, -4])
    assert (u0 + 7*u1 > 0).all() and (u0 + 8*u1 > 0).all()
    assert np.array_equal(u0 @ V, 48*13*q0.ravel())
    assert np.array_equal(u1 @ V, 48*13*q1.ravel())
    # A nonzero minor under the ring map r -> 48 mod 107 is nonzero over R.
    assert (48*48-57) % 107 == 0
    Z = (q0+48*q1).T @ X[w > 0]
    rank = rank_mod((Z + Z.transpose(0, 2, 1)).reshape(-1, 64), 107)
    assert rank == 36
    assert counts(n) == (0, 0) and counts(f) == (128, 0)
    good_f = ((queries @ f) * queries) @ MASKS.T >= 794
    good = (((queries @ n) * queries) @ MASKS.T >= 26) & good_f
    print("Reversed pilot sample, exact primal/dual identities, active rank mod 107:", rank)
    print("Support extends to k=1..78, (errors,ties) nuclear / Frobenius:", counts(n), counts(f))
    assert event_mass(queries, good, w > 0) == [(171, 64), (176, 40), (176, 40), (78, 16)]
    print("Frobenius alone extends to k=1..88")
    assert event_mass(queries, good_f, uf[idx-1]*w > 0) == [(181, 32), (184, 40), (184, 40), (88, 8)]


def sym(g):
    return (g + g.T) / 2


def skew(g):
    return (g - g.T) / 2


def local_geometry():
    rng = np.random.default_rng(147)
    d = len(I)
    y = rng.normal(size=I.shape)
    y -= I*np.trace(y)/d
    y /= np.linalg.norm(y, 2)
    for r in (0.3, 0.1, 0.03):
        g = I + r*y
        p, u = np.linalg.eigh(sym(g))
        a = u.T @ skew(g) @ u
        k = 2*a / (p[:, None] + p[None, :])
        q = (k*a).sum()/2
        l, s, rt = np.linalg.svd(g)
        nuclear_excess = s.sum()-d
        assert (1-np.linalg.norm(k, 2)**2)*q <= nuclear_excess <= q
        grad_err = np.linalg.norm(s.mean()*(l @ rt)-I-skew(g))
        assert grad_err <= 4.5*np.sqrt(d)*r**2
        print("radius %.2f, excess/q %.10f, gradient defect/radius^2 %.10f"
              % (r, nuclear_excess/q, grad_err/r**2))
    for b in (0., 0.8):
        B = I + b*T
        db = np.diag(B)
        h = 2*skew(y)/(db[:, None]+db[None, :])
        assert np.linalg.norm(2*y-B@h-h@B-2*sym(y)) < 1e-13
        polarity = []
        velocities = []
        for sign in (-1, 1):
            g = B+sign*1e-5*y
            l, s, rt = np.linalg.svd(g)
            polarity.append(l @ rt)
            velocities.append((l*s) @ l.T + (rt.T*s) @ rt)
        err1 = np.linalg.norm((polarity[1]-polarity[0])/2e-5-h)
        err2 = np.linalg.norm((velocities[1]-velocities[0])/2e-5-2*sym(y))
        assert max(err1, err2) < 1e-8
        print("polar and velocity derivatives at b=%.1f, residuals %.3g / %.3g" % (b, err1, err2))


def prop_c_coeffs(b, gamma):
    # For canonical start, the invariant Delta obeys Delta^2=I, R^T Delta R=0.
    Y = np.zeros_like(I)
    Y[0, 4], Y[4, 4] = 2*np.arctanh(gamma), np.log1p(-gamma**2)
    Y -= (np.trace(Y)*I + (T*Y).sum()*T)/8
    B = I + b*T
    db = np.diag(B)
    inv_S = sym(Y)/(db[:, None]+db[None, :])
    d1 = 4*inv_S
    d1[0, 4] = d1[4, 0] = 16*inv_S[0, 4]/5
    m1 = -inv_S/4
    l0 = (B @ Y.T + Y @ B)/(db[:, None]+db[None, :])
    h = (Y.T-l0)/db[None, :]
    ztz = np.diag(1/db) + h.T @ B @ h
    c0 = ztz/8 + l0 @ m1 + m1 @ (2*sym(Y)-l0)
    return Y, d1, -((T-b*I)*c0).sum()/4


def prop_c():
    gamma = 0.25
    X, p = build_data(4, 4, "paper", gamma, grouped=True)
    init = np.stack(canonical(8))

    def rhs(alpha, state):
        u, v = state.reshape(init.shape)
        g = u.T @ v
        weight = p*np.exp(alpha-np.logaddexp(0, X @ g.ravel()))
        f = (weight @ X).reshape(8, 8)
        du, dv = v @ f.T, u @ f
        rate = np.trace(du.T @ v + u.T @ dv)/8
        return np.stack((du, dv)).ravel()/rate

    times = [40., 80., 160., 320., 640.]
    sol = solve_ivp(rhs, (0, times[-1]), init.ravel(), t_eval=times, method="DOP853",
                    rtol=2e-12, atol=5e-14, max_step=1.)
    assert sol.success
    prev = None
    print("Prop C, canonical start, gamma=0.25; alpha, b, ||alpha(Y-Y*)-D1||_F, "
          "c_T, estimate from current and previous b")
    for a, state in zip(sol.t, sol.y.T):
        u, v = state.reshape(init.shape)
        g = u.T @ v
        assert abs(np.trace(g)/8-a) < 1e-8
        b = (T*g).sum()/(8*a)
        Y, d1, cT = prop_c_coeffs(b, gamma)
        d1_error = np.linalg.norm(a*(g-a*(I+b*T)-Y) - d1)
        c_est = None if prev is None else a*a*(prev-b)/3
        print("%5g %.12f %.7g %.8g %s" % (a, b, d1_error, cT,
              "-" if prev is None else "%.8g" % c_est))
        prev = b
    assert d1_error < 0.004 and abs(cT - c_est) < 0.04*abs(cT)


def determinant_example():
    """Appendix of residual.md. Four times each rank-one measurement."""
    tetra = np.array([w for w in product((-1, 1), repeat=3) if np.prod(w) == 1])
    rows, controls = [], []
    for s, scale in ((1, 1), (-1, 2)):
        c2 = np.array([[4, -2*s, 0], [2*s, 4, 0], [0, 0, 1]])
        u, v4 = scale*tetra, (2//scale)*(tetra @ c2)
        block = np.array([np.outer(np.r_[1, a], np.r_[4, b]) for a, b in zip(u, v4)])
        m4 = np.zeros((4, 4), dtype=int)
        m4[0, 0], m4[1:, 1:] = 4, 2*c2
        assert np.array_equal(block.sum(0), 4*m4)
        assert np.array_equal(m4 + m4.T, np.diag([8, 16, 16, 4]))
        assert np.trace(m4) == 22
        rows.extend(block)
        controls.append(m4)
    x4 = np.array(rows)
    moment = np.c_[x4[:, 0, 0], x4[:, 1:, 0], x4[:, 0, 1:]]
    assert rank_mod(moment, 107) == 7
    assert (x4[:, 0, 0] == 4).all() and (x4[:, 3, 3] == 2).all()
    assert (x4[:, 1, 1]+x4[:, 2, 2] == 16).all()
    m, n = controls
    assert (m @ n.T != n @ m.T).any()
    print("Determinant example, affine moment rank=7, sym(M)=diag(1,2,2,1/2),"
          " trace=11/2, secondary rate=1/2, noncommuting lifts")


def primary_face_example():
    """The last section of residual.md, using integer tangent equations."""
    e = np.eye(2, dtype=int)
    signs = list(product((0, 1), (-1, 1), (-1, 1), (-1, 1)))
    x = np.array([2*np.outer(np.r_[e[i], h, h*s], np.r_[e[i], h, h*t])
                  for i, h, s, t in signs])
    mean = np.diag([1, 1, 2, 0])
    assert np.array_equal(x.sum(0), len(x)*mean)
    assert (x[:, 0, 0] + x[:, 1, 1] == 2).all() and (x[:, 2, 2] == 2).all()
    repeated = x[[s == t for _, _, s, t in signs]].sum(0)
    other = x[[t == 1 for _, _, _, t in signs]].sum(0)
    assert np.array_equal(repeated, 8*np.diag([1, 1, 2, 2]))
    assert (repeated @ other.T != other @ repeated.T).any()
    # The variables are (A, F, G). Factor directions are [A F] and [A.T G].
    equations = np.array([np.r_[2*m[:2, :2].T.ravel(), m[2:, :2].T.ravel(),
                                m[:2, 2:].ravel()] for m in x])
    flat = np.zeros(12, dtype=int)
    flat[1:3] = 1
    assert not (equations @ flat).any()
    extended = np.vstack((equations, flat))
    assert (rank_mod(equations, 107), rank_mod(extended, 107)) == (8, 9)
    basis = np.zeros((3, 12), dtype=int)
    basis[0, 1:3] = [1, -1]
    basis[1, [4, 8]] = [1, -1]
    basis[2, [6, 10]] = [1, -1]
    assert not (extended @ basis.T).any()
    def factors(z):
        a, f, g = z.reshape(3, 2, 2)
        return np.c_[a, f], np.c_[a.T, g]
    u, v = map(np.stack, zip(*(factors(z) for z in basis)))
    assert np.array_equal(np.einsum("air,rs,bis->ab", u, mean, v), -2*np.eye(3))
    print("Primary face example, 16 rows, tangent ranks 8 -> 9,"
          " occupied quadratic form -2 I_3, excluded neutral rate=1")


if __name__ == "__main__":
    no_exact_optimizer()
    reversed_risk()
    local_geometry()
    prop_c()
    determinant_example()
    primary_face_example()
