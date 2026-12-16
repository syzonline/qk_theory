"""Q101, hard-face certificates for stratified 8-bit sampling.

From review/checks-indep run /usr/bin/python3 -IB q101_sampling.py.
The script writes out/q101_sampling.csv and prints the companion summary.
"""
import os
for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import csv
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial, gcd, lcm, prod
from pathlib import Path
import sys

import numpy as np
from scipy.optimize import linprog
from scipy.special import betaincinv

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "pilot"))
from q9_pilot_check import ELIGIBLE, Z

ELIG = np.array(ELIGIBLE)
S = np.int64(2 * Z)
I, J = np.triu_indices(8, 1)
MASKS = np.array([m for m in product((0, 1), repeat=8) if any(m[:4]) and any(m[4:])])


def hard_rows(seed):
    """Sorted prefix indices and integer coordinates for the 4096 hard rows."""
    rng = np.random.default_rng(seed)
    idx = rng.permuted(np.broadcast_to(np.arange(225), ELIG.shape), axis=1)
    neg = np.take_along_axis(ELIG, idx, axis=1)
    k, q = np.nonzero(np.count_nonzero(S[neg.T] != S[None, :, :], axis=-1) == 2)
    X = np.einsum("ni,nj->nij", S[q], (S[q] - S[neg[q, k]]) // 2)
    return k + 1, _matrix(X)


def from_X(X):
    """Hard columns of the original X array, shape (n,64) or (n,8,8)."""
    a = np.asarray(X).reshape(-1, 8, 8)
    hard = a[a.trace(axis1=1, axis2=2) == 1] * 2
    assert (hard == hard.astype(int)).all() and (np.abs(hard) <= 1).all()
    return _matrix(hard.astype(np.int64))


def _matrix(X):
    diag = np.diagonal(X, axis1=1, axis2=2)
    z = np.c_[diag[:, :3] - diag[:, 3:4], diag[:, 4:7] - diag[:, 7:8],
              X[:, I, J], X[:, J, I]]
    return np.c_[np.ones(len(X), dtype=int), z].T.copy()


def sparse_witness(A):
    """Exact positive solution to A x = e1 on a proposed basic support."""
    r, n = A.shape
    M = np.c_[A, np.eye(r, 1, dtype=int)].tolist()
    pivot = 1
    for j in range(n):
        i = next((i for i in range(j, r) if M[i][j]), None)
        if i is None:
            raise ArithmeticError("dependent candidate support")
        M[i], M[j] = M[j], M[i]
        v = M[j]
        for u in M[j + 1:]:
            for l in range(j + 1, n + 1):
                u[l] = (v[j] * u[l] - u[j] * v[l]) // pivot
        pivot = v[j]
    x = [0] * n
    for j in reversed(range(n)):
        v = M[j]
        x[j] = (Fraction(v[n]) - sum(v[i] * x[i] for i in range(j + 1, n))) / v[j]
    assert n and min(x) > 0 and (A @ np.array(x) == (np.arange(r) == 0)).all()


def interior_witness(A, x):
    """Integer bounds on the correction to a proposed strictly positive point."""
    r, n = A.shape
    D = 2**40
    X = np.rint(x * D)
    W = np.rint(np.linalg.pinv(A) * D)
    # The matrix products and row sums below fit into signed 64 bits.
    assert 0 < X.min() and X.max() <= D
    assert np.max(abs(W)) < 2**43 and n <= 4096 and r <= 63 and abs(A).max() <= 2
    X, W = X.astype(np.int64), W.astype(np.int64)
    rem = max(abs(A @ X - D * np.eye(r, dtype=np.int64)[:, 0]))
    error = np.abs(A @ W - D * np.eye(r, dtype=np.int64)).sum(axis=1).max()
    norm = np.abs(W).sum(axis=1).max()
    assert error < D and int(X.min()) * (D - int(error)) > int(rem) * int(norm)


def propose(A):
    r, n = A.shape
    b = np.zeros(r)
    b[0] = 1
    return linprog(np.r_[np.zeros(n), -1.], A_eq=np.c_[A, A.sum(1)], b_eq=b,
                   bounds=[(0, None)] * n + [(None, None)], method="highs")


def _certificate(A, certify, sym=False):
    """Use an LP to propose witnesses. Fail closed on unsupported degeneracy."""
    r, n = A.shape
    if n == 0:
        return "empty"
    res = propose(A)
    if res.status == 2 or (res.success and res.fun > 1e-9):
        if certify:
            if res.success:
                d = res.eqlin.marginals[1:]
            else:
                d = linprog(np.zeros(r - 1), A_ub=A[1:].T, b_ub=-np.ones(n),
                            bounds=(None, None), method="highs").x
            assert d is not None and np.isfinite(d).all() and max(abs(d)) > 0
            w = np.rint(d * (2**40 / max(abs(d)))).astype(np.int64)
            assert (A[1:].T @ w < 0).all()
        return "separated"
    if res.success and abs(res.fun) < 1e-9 and not sym:
        if certify:
            sparse_witness(A[:, res.x[:-1] > 1e-10])
        return _certificate(np.r_[A[:7], A[7:35] + A[35:]], certify, sym=True)
    if not res.success or abs(res.fun) < 1e-9:
        raise ArithmeticError((n, res.status, res.message, res.fun))
    if certify:
        interior_witness(A, res.x[:-1] + res.x[-1])
    return "projected" if sym else "full"


def recovery(A, certify):
    """Test recovery. Use certify=True for any reported result."""
    return _certificate(A, certify) in ("full", "projected")


def trial(seed):
    pos, A = hard_rows(seed)

    def prefix(k):
        return A[:, :np.searchsorted(pos, k, side="right")]

    lo, hi = 0, 14
    while not recovery(prefix(hi), False):
        lo, hi = hi, min(225, hi * 2)
    while hi - lo > 1:
        m = (lo + hi) // 2
        if recovery(prefix(m), False):
            hi = m
        else:
            lo = m
    before = _certificate(prefix(lo), True)
    at = _certificate(prefix(hi), True)
    assert before == "separated" and at in ("full", "projected")
    if at == "projected":
        # In these cases, verify a supporting hyperplane through zero as well.
        d = propose(prefix(hi)).eqlin.marginals[1:]
        assert np.isfinite(d).all() and max(abs(d)) > 0
        w = np.rint(d * (2 / max(abs(d)))).astype(np.int64)
        scores = prefix(hi)[1:].T @ w
        assert scores.max() == 0 and scores.min() < 0
    return seed, hi, prefix(lo).shape[1], prefix(hi).shape[1], before, at


def trials():
    table = HERE / "out" / "q101_sampling.csv"
    with table.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(("seed", "k_recovery", "hard_before", "hard_at", "before", "at"))
        writer.writerows(trial(seed) for seed in range(10000, 10512))


def summarize():
    table = HERE / "out" / "q101_sampling.csv"
    with table.open() as stream:
        rows = list(csv.DictReader(stream))
    times = np.array([int(row["k_recovery"]) for row in rows])
    print("First recovery, seeds 10000..10511, certificates on adjacent prefixes")
    print("k first full projected failures failure_rate lower upper")
    for k in range(min(times), max(times) + 1):
        counts = Counter(row["at"] for row in rows if int(row["k_recovery"]) == k)
        f = int((times > k).sum())
        lower = betaincinv(f, len(times) - f + 1, 0.01 / 450) if f else 0.
        upper = betaincinv(f + 1, len(times) - f, 1 - 0.01 / 450)
        print(k, counts.total(), counts["full"], counts["projected"], f,
              f"{f / len(times):.8f} {lower:.10f} {upper:.10f}")
    print("Before transition", dict(Counter(row["before"] for row in rows)))
    print("At transition", dict(Counter(row["at"] for row in rows)))


def rank_mod(B, p):
    """Exact rank over a prime field."""
    B = B % p
    r = 0
    for j in range(B.shape[1]):
        nz = np.flatnonzero(B[r:, j])
        if len(nz):
            u = r + nz[0]
            B[[r, u]] = B[[u, r]]
            B[r + 1:] = (B[r, j] * B[r + 1:] - B[r + 1:, j, None] * B[r]) % p
            r += 1
    return r


def extreme_normals():
    signs = np.array(list(product((-1, 1), repeat=6)))
    counts = Counter()
    for a in combinations_with_replacement(range(4), 6):
        if gcd(*a) != 1:
            continue
        y = signs @ a
        if rank_mod(signs[y == 0], 5) != 5:
            continue
        mult = factorial(6) // prod(factorial(i) for i in Counter(a).values())
        counts[int((y < 0).sum())] += mult * 2**(6 - a.count(0))
    return counts


# One representative from each of the 32 antipodal pairs in the six-cube.
DIRECTIONS = np.array([[1, *x] for x in product((-1, 1), repeat=5)])


def generators():
    """Images of the 32 direction bits under signed coordinate permutations."""
    index = {tuple(y): i for i, y in enumerate(DIRECTIONS)}
    for i in range(6):
        Y = DIRECTIONS.copy()
        Y[:, i] *= -1
        yield [1 << index[tuple(y * y[0])] for y in Y]
    for i in range(5):
        Y = DIRECTIONS.copy()
        Y[:, [i, i+1]] = Y[:, [i+1, i]]
        yield [1 << index[tuple(y * y[0])] for y in Y]


def closure(mask):
    """All directions in the span and its dimension. Every minor keeps rank mod 107."""
    M = DIRECTIONS.copy()
    rank = 0
    for i in range(32):
        if mask >> i & 1:
            piv = np.flatnonzero(M[i])
            if len(piv):
                j = piv[0]
                M = (M * M[i, j] - M[:, j, None] * M[i]) % 107
                rank += 1
    return int((~np.any(M, axis=1)) @ (1 << np.arange(32))), rank


def flats():
    """Extend each orbit representative by one direction and fill its entire orbit."""
    actions = list(generators())
    orbit, reps, ranks = {0: 0}, [0], [0]
    for f in reps:
        for i in range(32):
            if f >> i & 1:
                continue
            g, r = closure(f | 1 << i)
            if g in orbit:
                continue
            orbit[g] = j = len(reps)
            reps.append(g)
            ranks.append(r)
            queue = [g]
            for x in queue:
                idx = [a for a in range(32) if x >> a & 1]
                for p in actions:
                    y = sum(p[a] for a in idx)
                    if y not in orbit:
                        orbit[y] = j
                        queue.append(y)
    return reps, ranks, orbit


def positive_span():
    """Exact coefficients in ascending powers of the probability a vertex is absent."""
    reps, ranks, orbit = flats()
    print("Flats", len(orbit), "orbits", len(reps))
    keys = np.array(sorted(orbit, key=lambda x: -ranks[orbit[x]]), dtype=np.int64)
    polys = []
    for m, F in enumerate(reps):
        subsets = keys[(keys & F) == keys]
        cells = np.zeros(len(subsets), dtype=np.int64)
        coeff = [1] + [0] * (2 * F.bit_count())
        for i, W in enumerate(subsets):
            j = orbit[int(W)]
            sign = (-1)**(ranks[m] - ranks[j])
            above = (subsets[:i] & W) == W
            cells[i] = sign - cells[:i][above].sum()
            assert 0 < sign * cells[i] < 10**6
            if i == 0:
                continue
            h = F.bit_count() - reps[j].bit_count()
            coeff[h] += int(cells[i])
            for l, c in enumerate(polys[j]):
                coeff[2*h+l] -= sign * c
        # Check the implied counts of positively spanning subsets of every size.
        n = len(coeff) - 1
        ns = [sum(b * comb(n-l, j) for l, b in enumerate(coeff)) for j in range(n+1)]
        assert all(0 <= x <= comb(n, i) for i, x in enumerate(ns))
        assert all(ns[i]*comb(n, i+1) <= ns[i+1]*comb(n, i) for i in range(n))
        polys.append(coeff)
    print("P6 coefficients", polys[-1])
    return polys[-1]


def hall_bounds():
    counts = extreme_normals()
    print("Oriented extreme normals", dict(sorted(counts.items())), "total", counts.total())
    coeff = positive_span()
    print("k edge_failure matching_bound face_bound elementary_face_bound")
    for k in (37, 38, 40, 45, 46, 50, 60, 70, 90, 100):
        a = Fraction(225 - k, 225)
        t = 2 * sum(n * a**(2*h) for h, n in counts.items())
        elementary = 8*t**4 + 48*t**6 + 16*a**256
        success = sum(c * a**(2*i) for i, c in enumerate(coeff))
        bad = 1 - success**2
        fail = 8*bad**4 + 48*bad**6
        face = fail + 16*a**256
        print(k, *(f"{float(min(1, x)):.10g}" for x in (bad, fail, face, elementary)))
        if k in (37, 38):
            assert (face < Fraction(1, 20)) == (k == 38)
        if k in (45, 46):
            assert (elementary < Fraction(1, 20)) == (k == 46)


def required_rows():
    """A different Walsh cell for each of 26 forced masks."""
    cells = list(product((-1, 1), repeat=4))
    for u in (1, -1):
        if u == 1:
            required = list(product(range(4), range(4, 8)))
        else:
            required = [(i, 5) for i in range(4)]
            required += [(i, j, 4) for i, j in combinations(range(4), 2)]
        for (a, b, c, d), ids in zip(cells, required):
            m = np.zeros(8, dtype=np.int64)
            m[list(ids)] = 1
            for p, q, r in product((-1, 1), repeat=3):
                s = np.array([p, q, r, a*p*q, b*p*r, u*b*p*r, c*q*r, d*p*q*r])
                yield s, m


def rare_errors():
    """Verify the k=1..209 witness by integer inequalities and a modular rank."""
    masks = MASKS
    plus = S[:, 4] == S[:, 5]
    forbidden = (masks[:, 4] == 1) & (masks[:, :4].sum(1) == 1) & (masks[:, 4:].sum(1) <= 2)
    allowed = plus[:, None] | ~forbidden[None, :]
    assert len(masks) == 225 and (allowed.sum(1) == np.where(plus, 225, 209)).all()
    signs, required = map(np.array, zip(*required_rows()))
    assert len(np.unique(signs, axis=0)) == len(signs) == 208
    assert (signs[:, 4] == signs[:, 5]).sum() == 128
    for s, m in zip(signs, required):
        assert allowed[(S == s).all(1)][:, (masks == m).all(1)].item()
    for c in signs.reshape(26, 8, 8):
        z = 8 * np.eye(8, dtype=int)
        z[4, 5] = z[5, 4] = 8 * c[0, 4] * c[0, 5]
        assert np.array_equal(c.T @ c, z)
    X = signs[:, :, None] * (signs * required)[:, None, :]
    # At endpoints a = 9/10 and 12/10, use 20 G(a) throughout.
    for t in (9, 12):
        scaled = np.diag([2*t]*4 + [40 - 3*t] + [40 - 2*t]*3)
        scaled[5, 4] = t
        margins = (S @ scaled) * S
        assert (margins @ masks.T >= 40)[allowed].all()
        assert ((X * scaled).sum((1, 2)) == 40).all()
        assert (margins < 0).sum() == (0 if t == 9 else 128)
        assert (margins != 0).all()
    # Reduce Q times 26 in Z[sqrt(10)] using sqrt(10) -> 44 mod 107.
    assert (44**2 - 10) % 107 == 0
    p = 20 + 44
    q = 5*p - 4*26
    H = 26 * np.eye(8, dtype=np.int64)
    H[4:6, 4:6] = [[p, -q], [q, p]]
    Y = H.T @ X
    assert rank_mod((Y + Y.transpose((0, 2, 1))).reshape(-1, 64), 107) == 36
    print("k=1..209 witness: 128+80 distinct required queries, 225/209 eligible masks,")
    print("26 conditional covariance identities, 208 active constraints, rank 36 mod 107.")


def active_classes(scores, masks, split=False):
    """Scale the mean of each class to a common integer denominator."""
    s, m = np.nonzero(scores == 0)
    X = S[s, :, None] * (S[s] * masks[m])[:, None, :]
    if not split:
        assert len(X) == 2976 and rank_mod(X.reshape(-1, 64), 101) == 64
    d = np.diagonal(X, axis1=1, axis2=2)
    a = d[:, :3].sum(1)
    features = np.c_[X[:, :3, :3].sum((1, 2)) - a, a, X[:, :3, 4].sum(1), d[:, 3],
                     X[:, 4, :3].sum(1), d[:, 4]]
    tail = np.c_[d[:, 5], d[:, 6:].sum(1)] if split else d[:, 5:].sum(1)
    values, group, count = np.unique(np.c_[features, tail], axis=0,
                                     return_inverse=True, return_counts=True)
    group = group.ravel()
    normalizer = lcm(*map(int, count))
    means = np.array([X[group == i].sum(0) * (normalizer // n) for i, n in enumerate(count)])
    return values, group, count, normalizer, means.reshape(-1, 64)


def rare_both():
    """Both optima have errors for every k from 15 to 218 on a positive-probability event."""
    masks = MASKS
    for unit, d in ((713, 56), (12, 1)):
        H = np.diag([12*d] * 4 + [2*unit - 20*d] + [2*unit - 12*d] * 3)
        H[:3, :3] += d * (1 - np.eye(3, dtype=int))
        H[:3, 4] = -2*d
        margins = (S @ H) * S
        assert (margins < 0).sum() == 32 and (margins != 0).all()
        scores = margins @ masks.T - 2*unit
        if unit == 713:
            F, Fscores = H, scores
    assert np.array_equal(Fscores < 0, scores < 0)
    allowed, forced = (scores >= 0).sum(1), (scores == 0).sum(1)
    assert allowed.min() == 218 and forced.max() == 15
    values, group, count, normalizer, Xmean = active_classes(scores, masks)
    lamF = [0, 69, 69, 1173, 1506, 1845, 372, 0, 102]
    lam0 = [3, -2, 5, 16, 8, 11, -2, -2, -2]
    lam1 = [0, 24, -24, -48, -24, 48, 60, 24, 24]
    # R = R0/12 + R1/(12 sqrt(84)).
    R0 = 12 * np.eye(8, dtype=int)
    R0[:3, :3] -= 4
    R0[4, 4] = 0
    R1 = np.zeros((8, 8), dtype=int)
    R1[:3, :3] = 36
    R1[:3, 4], R1[4, :3], R1[4, 4] = -12, 12, 108
    for i in (9, 10):
        assert min(i*a + b for a, b in zip(lam0, lam1)) > 0
    for w, target in ((lamF, 2*F), (lam0, R0), (lam1, R1)):
        assert np.array_equal(np.array(w) @ Xmean, normalizer * target.ravel())
    assert not Fscores[scores == 0][np.array(lamF)[group] > 0].any()
    print("k=15..218 both unique, 32 errors each, (allowed,forced) hist",
          dict(Counter(zip(allowed.tolist(), forced.tolist()))))
    print("Active rows", count.sum(), "rank 64 mod 101. Exact dual weights verified by class.")
    for row, n in zip(values, count):
        print(row.tolist(), int(n))
    # For k=219 a single diagonal increase opens a non-unique face.
    H[5, 5] += 2
    assert (((S @ H) * S) < 0).sum() == 32
    scores = ((S @ H) * S) @ masks.T - 24
    G0 = 12 * np.eye(8, dtype=int)
    G0[:3, 4], G0[4, 4] = -2, 6
    ties = (S @ G0) * S
    assert (ties >= 0).all() and (ties == 0).sum() == 32
    assert (ties @ masks.T >= 24)[scores >= 0].all()
    values, group, count, normalizer, Xmean = active_classes(scores, masks, split=True)
    lam0 = [1, 0, 0, 0, 0, 1, 0, 0, 1, 0, 0, 0]
    lam1 = [-2, 2, 0, 0, 0, -2, 0, 0, 0, 5, 2, 2]
    for w, target in ((lam0, R0), (lam1, R1)):
        assert np.array_equal(12 * np.array(w) @ Xmean, normalizer * target.ravel())
    assert (scores >= 0).sum(1).min() == 219 and (scores == 0).sum(1).max() <= 219
    print("k=219 N optimal face with strict errors and ties. Positive dual classes")
    for i, row in enumerate(values):
        if lam0[i] or lam1[i]:
            print(row.tolist(), lam0[i], lam1[i])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Integer certificate checks require Python assertions")
    trials()
    summarize()
    hall_bounds()
    rare_errors()
    rare_both()
