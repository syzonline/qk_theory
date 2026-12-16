"""Certify Q101 hard-margin signs. Usage: python -I q101_certify.py /tmp/q101 --jobs 3 > result.csv

Floats propose support sets, roots and inverse matrices. All acceptance tests
for the root, constraints, global optimality, uniqueness and signs are integer
inequalities. See review/q101/certificates.md for the bounds and scaling.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import nested, sample, Z, jobs, options
import q101_sampling
from multiprocessing import Pool
from fractions import Fraction
from math import lcm
import numpy as np
from scipy.linalg import qr
from scipy.optimize import minimize, linprog

S = np.int64(2 * Z)
D = 2**49
I = np.eye(8, dtype=np.int64)
TRI = np.triu_indices(8)
SYM = np.zeros((36, 8, 8), dtype=np.int64)
SYM[np.arange(36), TRI[0], TRI[1]] = 1
SYM[np.arange(36), TRI[1], TRI[0]] = 1


class Unresolved(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Unresolved(reason)


def quantize(x, peak):
    y = np.rint(x * D)
    need(np.max(np.abs(y)) <= peak * D, 'scale')
    return y.astype(np.int64)


def positive_definite(p):
    """Fraction-free symmetric elimination. Test all leading principal minors."""
    p = p.astype(object)
    denom = 1
    for _ in range(len(p)):
        a = p[0, 0]
        if a <= 0:
            return False
        p = (a * p[1:, 1:] - p[1:, :1] * p[:1, 1:]) // denom
        denom = a
    return True


def implied(W, other, rhs):
    """Prove that Wg=2 implies other @ g = 2*rhs, one row at a time."""
    coef = np.linalg.lstsq(W.T, other.T, rcond=None)[0].T
    for c, row in zip(coef, other):
        fracs = [Fraction(float(t)).limit_denominator(10**6) for t in c]
        scale = lcm(*(f.denominator for f in fracs))
        a = np.array([f.numerator * (scale // f.denominator) for f in fracs], dtype=object)
        if a.sum() != scale * rhs or not (a @ W == scale * row.astype(object)).all():
            a, scale = integer_solve(W @ W.T, W @ row)
            if a.sum() != scale * rhs or not (a @ W == scale * row.astype(object)).all():
                return False
    return True


def basis(rows):
    """Return an independent subset with provably equivalent affine equations."""
    _, R, idx = qr(rows.T, mode='economic', pivoting=True)
    r = np.count_nonzero(np.abs(R.diagonal()) > 1e-7)
    need(r > 0, 'empty')
    if len(rows) == r:
        return np.arange(r)
    W = rows[idx[:r]]
    other = rows[idx[r:]]
    # Every omitted equation must follow algebraically, including the RHS.
    need(implied(W, other, 1), 'dependent')
    return idx[:r]


def jacobian(W, M, P):
    if P is None:
        return W @ W.T
    R = W.reshape(-1, 8, 8)
    cross = R.transpose(0, 2, 1) @ M
    return np.block([[(R @ P).reshape(-1, 64) @ W.T, W @ (M @ SYM).reshape(36, 64).T],
                     [(cross + cross.transpose(0, 2, 1))[:, TRI[0], TRI[1]].T, np.zeros((36, 36), dtype=M.dtype)]])


def candidate(W, base, x, P):
    """Refine a floating root, keeping weights outside the basis fixed."""
    for _ in range(7):
        M = (base + W.T @ x).reshape(8, 8)
        if P is None:
            h = W @ M.ravel() - 2
        else:
            h = np.r_[W @ (M @ P).ravel() - 2, (M.T @ M - I)[TRI]]
        J = jacobian(W, M, P)
        if np.max(np.abs(h)) < 1e-14:
            break
        change = np.linalg.solve(J, h)
        x -= change[:len(x)]
        if P is not None:
            P -= (change[len(x):] @ SYM.reshape(36, 64)).reshape(8, 8)
    return x, P, np.linalg.inv(J)


def radius(J, h, inv, nuc):
    """J is D times the true derivative, h is D² times the true residual."""
    n = len(J)
    j = 2**24
    small = J // (D // j)
    maxj = int(np.abs(small).max())
    b = 2**23
    while b > 0:
        B = np.rint(b * inv)
        if np.max(abs(B)) < 2**50:
            B = B.astype(np.int64)
            bn = int(abs(B).sum(1).max())
            if bn * maxj + b * j < 2**62:
                break
        b //= 2
    need(b > 0, 'inverse-size')
    error = B @ small - (b * j) * np.eye(n, dtype=np.int64)
    need(int(abs(error).max()) * n < 2**63, 'inverse-error')
    e = int(abs(error).sum(1).max()) + n * bn
    eta = max(abs(B @ h))
    t = 1 + (2 * eta) // (b * D)
    L = 65536 if nuc else 0
    need(2 * (e * D + j * bn * L * t) <= b * j * D, 'contraction')
    return t


def certificate(W, base, x, P, inv, rest):
    """Existence of a strictly positive multiplier on W and a unique primal."""
    r = len(W)
    x = quantize(x, 8)
    M = (base + W.T @ x).reshape(8, 8)
    need(abs(M).max() <= 8 * D, 'dual-size')
    if P is None:
        h = (W @ M.ravel() - 2 * D).astype(object) * D
    else:
        P = quantize((P + P.T) / 2, 8)
        need((P == P.T).all(), 'symmetry')
        A = M.astype(object)
        g = (A @ P).ravel()
        h = np.r_[W @ g - 2 * D**2, (A.T @ A - I.astype(object) * D**2)[TRI]]
    J = jacobian(W, M, P)
    t = radius(D * J if P is None else J, h, inv, P is not None)
    need(t < int(x.min()), 'multipliers')
    if P is None:
        G = M
        u = r * t
    else:
        need(positive_definite(P - 8 * t * I), 'psd')
        u = 2 + (8 * t * (r * int(abs(P).max()) + int(abs(M).max()) + r * t)) // D
        G = (g // D).astype(np.int64).reshape(8, 8)
    need(u <= D and abs(G).max() <= 8 * D, 'primal-size')
    unclear = rest @ G.ravel() < 2 * D + 64 * u
    if unclear.any():
        need(implied(W, rest[unclear], 1), 'slack')
    signs = (S @ G) * S
    errors = int((signs < -8 * u).sum())
    q, b = np.nonzero(abs(signs) <= 8 * u)
    if len(q):
        tests = (S[q, :, None] * I[b, None, :]).reshape(-1, 64)
        need(implied(W, tests, 0), 'test')
    return errors, len(q)


def verify(C, warm, nuc, tol, high=False):
    g = warm[:64].reshape(8, 8)
    idx, mass = np.split(warm[64:], 2)
    w = np.zeros(len(C))
    w[idx.astype(int)] = mass / 2
    active = C.astype(float) @ g.ravel() - 2 < tol
    need(active.any(), 'empty')
    rows, rev = np.unique(C[active], axis=0, return_inverse=True)
    v = np.bincount(rev.ravel(), w[active])
    use = basis(rows)
    W = rows[use]
    rem = np.ones(len(rows), dtype=bool)
    rem[use] = False
    v0 = np.zeros(len(rows), dtype=np.int64)
    if rem.any():
        v0[rem] = quantize(v[rem], 8)
    need(v0.min() >= 0 and int(v0.max()) * len(rows) < 2**60, 'scale')
    base = rows.T @ v0
    if high and not nuc:
        return frobenius(C, W, base, rows[rem])
    P = None
    if nuc:
        _, d, b = np.linalg.svd(g)
        P = (b.T * d) @ b
    x, P, inv = candidate(W, base / D, v[use], P)
    if high:
        if min(x) <= 0 and rem.any():
            # The normal is fixed by the primal, but dependent equations
            # may require a different positive representation of that normal.
            lam = positive_dual(rows, base / D + W.T @ x)
            fixed = quantize(lam[rem], 8)
            need(fixed.min() >= 0 and int(fixed.max()) * len(fixed) < 2**60, 'scale')
            base = rows[rem].T @ fixed
            x = lam[use]
        return precise(W, base, x, P, C[~active])
    return certificate(W, base, x, P, inv, C[~active])


def integer_solve(A, b):
    """Return v,d such that A v = d b for symmetric positive definite integer A."""
    H = np.column_stack([A, b]).astype(object)
    old = 1
    for j in range(len(A)):
        a = H[j, j]
        need(a > 0, 'rank')
        block = H[j + 1:, j + 1:]
        block[:] = (a * block - H[j + 1:, j:j + 1] * H[j, j + 1:]) // old
        old = a
    v = np.zeros(len(A), dtype=object)
    for j in reversed(range(len(A))):
        v[j] = (old * H[j, -1] - H[j, j + 1:-1] @ v[j + 1:]) // H[j, j]
    need((A @ v == old * b.astype(object)).all(), 'linear-solve')
    return v, old


def frobenius(C, W, base, extra):
    """Solve for the exact primal; base is scaled by 2**49."""
    unit = D
    v, d = integer_solve(W @ W.T, 2 * unit - W @ base.astype(object))
    need(v.min() >= 0, 'multipliers')
    g = W.T @ v + d * base.astype(object)
    need((C @ g >= 2 * d * unit).all() and (extra @ g == 2 * d * unit).all(), 'slack')
    margins = S * (S @ g.reshape(8, 8))
    return int((margins < 0).sum()), int((margins == 0).sum())


def pack(P):
    return P[TRI]


def unpack(p):
    return (p @ SYM.reshape(36, 64)).reshape(8, 8)


def equations(W, base, x, scale):
    """Return residual times scale² and Jacobian times scale."""
    r = len(W)
    M = (base + W.T @ x[:r]).reshape(8, 8)
    P = unpack(x[r:r + 36])
    z = x[r + 36:]
    eye = I.astype(x.dtype)
    h1 = W @ (M @ P).ravel() - 2 * scale**2
    h2 = M.T @ M - eye * scale**2
    J = jacobian(W, M, P)
    if not len(z):
        return np.r_[h1, pack(h2)], J, M, P, z
    zz = eye[:, :, None] * z
    Jz = (zz + zz.transpose(0, 2, 1))[:, TRI[0], TRI[1]].T
    J = np.block([[J, np.vstack((np.zeros((r, 8), dtype=x.dtype), Jz))],
                  [np.zeros((8, r), dtype=x.dtype), (SYM @ z).T, P]])
    return np.r_[h1, pack(h2 + np.outer(z, z)), P @ z], J, M, P, z


HIGH = 2**144


def dyadic(X):
    return np.array([round(float(a) * HIGH) for a in X.ravel()], dtype=object).reshape(X.shape)


def precise(W, base, x, P, rest, z=(), *, return_root=False):
    """A posteriori contraction with a 144-bit grid, optional one-dimensional nullspace."""
    D = HIGH
    r = len(W)
    need(0 < r <= 64, 'rank')
    y = np.r_[x, pack(P), z]
    for _ in range(12):
        h, J, M, P, z = equations(W, base / (2**49), y, 1)
        if np.max(abs(h)) < 1e-13:
            break
        y -= np.linalg.solve(J, h)
    need(np.all(np.isfinite(y)) and np.max(abs(h)) < 1e-7, 'residual')
    need(y[:r].min() > 0, 'multipliers')
    need((rest @ ((M @ P)).ravel() >= 2 - 1e-9).all(), 'slack')
    B = dyadic(np.linalg.inv(J))
    center = dyadic(y)
    fixed = base.astype(object) * (D // (2**49))
    # Integer iterative refinement. B approximates D J^{-1}.
    for _ in range(10):
        h, J, M, P, z = equations(W, fixed, center, D)
        residual = B @ h
        if max(abs(residual)) < 2**40 * D**2:
            break
        center -= (residual + D**2 // 2) // D**2
    else:
        raise Unresolved('iteration')
    n = len(y)
    E = np.eye(n, dtype=object) * D**2 - B @ J
    eta = max(abs(residual))
    t = 1 + (2 * eta) // D**2
    need(2 * (abs(E).sum(1).max() + 66000 * t * abs(B).sum(1).max()) <= D**2, 'contraction')
    need(min(center[:r]) > t, 'multipliers')
    if len(z):
        j = np.argmax(abs(z))
        need(abs(z[j]) > t, 'kernel')
        Psub = np.delete(np.delete(P, j, axis=0), j, axis=1)
    else:
        Psub = P
    need(positive_definite(Psub - 8 * t * np.eye(len(Psub), dtype=object)), 'psd')
    g = M @ P
    u = 8 * t * (r * abs(P).max() + abs(M).max() + r * t)
    uncertain = rest @ g.ravel() < 2 * D**2 + 64 * u
    if uncertain.any():
        need(implied(W, rest[uncertain], 1), 'slack')
    margins = S * (S @ g)
    q, b = np.nonzero(abs(margins) <= 8 * u)
    if len(q):
        need(implied(W, (S[q, :, None] * I[b, None, :]).reshape(-1, 64), 0), 'test')
    if return_root:
        return W, center[:r], M, P, z, t
    return int((margins < -8 * u).sum()), len(q)


def boundary(C, g, *, return_root=False):
    """Propose a rank-seven solution by factor-space minimization."""
    u, d, v = np.linalg.svd(g)
    initial = (np.vstack([u, v.T]) * np.sqrt(d)).ravel()
    X = C.astype(float).reshape(-1, 8, 8)

    def sl(w):
        u, v = w.reshape(2, 8, 8)
        return X.reshape(-1, 64) @ (u @ v.T).ravel() - 2

    def jac(w):
        u, v = w.reshape(2, 8, 8)
        return np.concatenate((X @ v, X.transpose(0, 2, 1) @ u), axis=1).reshape(-1, 128)
    res = minimize(lambda w: (w @ w / 2, w), initial, jac=True, method='SLSQP',
                   constraints=[dict(type='ineq', fun=sl, jac=jac)], options=dict(ftol=1e-12, maxiter=400))
    w = res.x
    u, v = w.reshape(2, 8, 8)
    active = sl(w) < 1e-7
    W, idx = np.unique(C[active], axis=0, return_index=True)
    dual = np.linalg.lstsq(jac(w)[active][idx].T, w, rcond=None)[0]
    M = (W.T @ dual).reshape(8, 8)
    _, s, b = np.linalg.svd(M)
    z = np.sqrt(max(0., 1 - s[-1]**2)) * b[-1]
    return precise(W, np.zeros(64, dtype=np.int64), dual, v @ v.T, C[~active], z, return_root=return_root)


def positive_dual(rows, normal):
    n = len(rows)
    lp = linprog(np.r_[np.zeros(n), -1.], A_eq=np.c_[rows.T, rows.sum(0)],
                 b_eq=normal, bounds=[(0, None)] * n + [(None, None)], method='highs')
    need(lp.success and lp.x[-1] > 0, 'no-positive-dual')
    return lp.x[:-1] + lp.x[-1]


def polish(C, g, nuc):
    def objective(y):
        if not nuc:
            return y @ y / 2, y
        u, d, v = np.linalg.svd(y.reshape(8, 8))
        return d.sum(), (u @ v).ravel()
    Z = C[C.astype(float) @ g < 2.1].astype(float)
    res = minimize(objective, g, method='SLSQP', jac=True,
                   constraints=[dict(type='ineq', fun=lambda y: Z @ y - 2, jac=lambda y: Z)],
                   options=dict(ftol=1e-13, maxiter=80))
    y = res.x
    active = C.astype(float) @ y - 2 < 1e-9
    W = C[active]
    grad = objective(y)[1]
    lam = np.linalg.lstsq(W.T, grad, rcond=None)[0]
    if lam.min() < 0:
        lam = positive_dual(W, grad)
    return verify(C, np.r_[y, np.flatnonzero(active), 2 * lam], nuc, 1e-9, True)


def common_face(C, warm):
    """Strictly positive representation of I with rank 63 hard rows."""
    hard = C @ I.ravel() == 2
    if hard.sum() < 63:
        return False
    A = C[hard, :-1].T.copy()
    b = I.ravel()[:-1]
    idx, weights = np.split(warm[64:], 2)
    v = np.zeros(len(C))
    v[idx.astype(int)] = weights / 2
    x = v[hard]
    R = np.linalg.pinv(A)
    d = 2**36
    X = np.rint((x + R @ (b - A @ x)) * d)
    Y = np.rint(R * d)
    if not (0 < X.min() and X.max() <= 8 * d and np.max(abs(Y)) <= 32 * d and len(x) <= 4096):
        return False
    X = X.astype(np.int64)
    Y = Y.astype(np.int64)
    rem = int(abs(A @ X - d * b).max())
    error = abs(A @ Y - d * np.eye(63, dtype=np.int64))
    if int(error.max()) >= d:
        return False
    e = int(error.sum(1).max())
    return int(X.min()) * (d - e) > rem * int(abs(Y).sum(1).max())


def check(C, warm, nuc):
    for high, tol in ((False, 2e-7), (False, 2e-5), (True, 2e-7), (True, 1e-6),
                      (True, 2e-5), (True, 1e-8), (True, 1e-4), (True, 5e-7)):
        try:
            errors, ties = verify(C, warm, nuc, tol, high)
            return (errors, ties, 'unique')
        except (Unresolved, np.linalg.LinAlgError) as exc:
            reason = str(exc)
    if nuc and len(C) == 256:
        try:
            errors, ties = boundary(C, warm[:64].reshape(8, 8))
            return (errors, ties, 'rank7')
        except (Unresolved, np.linalg.LinAlgError) as exc:
            reason = str(exc)
    if len(C) > 256:
        try:
            errors, ties = polish(C, warm[:64], nuc)
            return (errors, ties, 'unique')
        except (Unresolved, np.linalg.LinAlgError) as exc:
            reason = str(exc)
    return -1, -1, reason


def certify(job):
    seed, directory, ks, pilot = job
    data = np.load(directory / f'{seed}.npz')
    out = []
    Xs = None if pilot else nested(seed, max(ks))
    for k in ks:
        X = sample(seed, k, True) if pilot else Xs[:, :k].reshape(-1, 64)
        C = np.int64(2 * X)
        f, n = data[str(k) + 'F'], data[str(k) + 'N']
        near = np.max(abs(f[:64] - I.ravel())) < 1e-3
        full = near and common_face(C, f)
        if near and not full:
            try:
                full = q101_sampling.recovery(q101_sampling.from_X(X), True)
            except (ArithmeticError, AssertionError):
                pass
        if full:
            F = (0, 0, 'identity')
            N = (0, 1024, 'face')
        else:
            F = check(C, f, False)
            N = check(C, n, True)
        out.append((seed, k, *F, *N))
    return out


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('The population recovery subroutine requires Python assertions')
    opts = options()
    print('seed,k,F_errors,F_ties_max,F_status,N_errors,N_ties_max,N_status')
    with Pool(opts.jobs) as pool:
        for rows in pool.imap(certify, jobs(opts)):
            for row in rows:
                print(*row, sep=',', flush=True)
