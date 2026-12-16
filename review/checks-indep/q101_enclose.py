"""Certificate for the exact continuous-time Q101 pilot flow.

Run after q101_gap.py and q101_path.py with python-flint installed:
    python -IB q101_enclose.py /tmp/q101 --jobs 3 > out/q101_enclose_pilot.csv
Supports any numerical polynomial proposals in the format of q101_path.py.
Read review/q101/validation.md for the analytic comparison and truncation bounds.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_path import OUT, FREQ, DEGREE, reduced, filename, jobs, options, sample, np, propose
from multiprocessing import Pool
from fractions import Fraction
import csv
import math
from flint import arb as A, arb_mat as Mat, arb_series as Series, arb_poly as Poly, ctx

ctx.prec = 90
D = 2 * DEGREE
ctx.cap = D + 1
zero = A(0)


def norm(v):
    return sum((abs(x) for x in v), zero).upper()


def frob(V):
    return (sum(x * x for x in V.entries()).upper()).sqrt().upper()


def op(V):
    """Upper bound on the operator norm by the Schatten 32-norm."""
    Y = V.transpose() * V
    for j in range(4):
        Y = Y * Y
    a = Y.trace().upper()
    for j in range(5):
        a = a.sqrt().upper()
    return a


def expball(p, variation):
    # e^p via ODE u'=p' u, u(0)=e^p0
    coeffs = Series(p.coeffs()).exp().coeffs()
    u = Poly(coeffs)
    tail = (p.derivative() * u).integral().coeffs()[D + 1:]
    return u, (variation.exp() * norm(tail)).upper()


def weight(b, m, eb):
    """Enclose one clock-weight polynomial and its uniform truncation error."""
    z = b - 1 - m
    v = norm(z.coeffs()[1:])
    high = (z[0] + v + eb).upper()
    if high < -50:
        return [], (norm(b.coeffs()) + eb) * high.exp()
    u, du = expball(z, v)
    du += eb * high.exp()
    num = b * u
    dnum = eb * high.exp() + norm(b.coeffs()) * du
    mv = norm(m.coeffs()[1:])
    mh = (-m[0] + mv).upper()
    if mh < -50:
        full = num.coeffs()
        return full[:D + 1], dnum + norm(full[D + 1:]) + mh.exp() * norm(full[:D + 1])
    c, dc = expball(-m, mv)
    den = c + 1
    coeff = (Series(num.coeffs()) / Series(den.coeffs())).coeffs()
    err = norm((num - den * Poly(coeff)).coeffs()[D + 1:])
    return coeff, (err + dnum + dc * norm(coeff)).upper()


def jet_mul(U, V):
    Z = [None] * (len(U) + len(V) - 1)
    for i, X in enumerate(U):
        for j, Y in enumerate(V):
            z = X * Y
            Z[i + j] = z if Z[i + j] is None else Z[i + j] + z
    return Z


def rows(P):
    return Mat(len(P), P[0].nrows() * P[0].ncols(), [x for R in P for x in R.entries()])


def cheb(c):
    M = len(c)
    a = [None] * M
    for j in range(M):
        for i in range(j % 2, j + 1, 2):
            r = math.comb(j, (j - i) // 2) * (2 if i else 1) * 2.**(-j)
            val = c[j] * r
            a[i] = val if a[i] is None else a[i] + val
    return a


def segment(X, J, coeff, q, dt):
    # X n x 64, J 64 x n
    n = X.nrows()
    U = [Mat(len(c), 8, c[:, :8].ravel().tolist()) for c in coeff]
    V = [Mat(len(c), 8, c[:, 8:].ravel().tolist()) for c in coeff]
    G = jet_mul([u.transpose() for u in U], V)
    m = X * rows(G).transpose()
    b = [A(q).exp()]
    for j in range(1, D + 1):
        b.append(b[-1] * dt / j)
    eb = (b[-1] * dt / (D + 1) * A(dt).exp()).upper()
    b = Poly(b)
    weights = []
    error = zero
    for row in m.tolist():
        val, err = weight(b, Poly(row), eb)
        error += err
        weights.extend(val + [zero] * (D + 1 - len(val)))
    error = (error * 4 / n).upper()
    M = (J * Mat(n, D + 1, weights)).transpose() / n
    Ms = [Mat(8, 8, r) for r in M.tolist()]
    bound = op(Ms[0]) + sum(frob(v) for v in Ms[1:]) + error

    def defect(W, opposite, M):
        R = jet_mul(opposite, M)
        for i in range(1, len(W)):
            R[i - 1] -= W[i] * (i / dt)
        return sum(frob(Z) for Z in cheb(R))
    raw = defect(U, V, [m.transpose() for m in Ms]) + defect(V, U, Ms)
    size = sum(frob(Z) for Z in U + V)

    def at(t):
        return [sum(start[1:], start[0]) for start in [[v * (t**k) for k, v in enumerate(Vs)] for Vs in (U, V)]]
    return at(-1), at(1), bound.upper(), (raw + size * error).upper()


def step_bound(X, J, p, q, freq, left, delta):
    """One-sided comparison, including the jump from the previous polynomial."""
    start, end, bound, defect = segment(X, J, p, q + .5 / freq, .5 / freq)
    jump = sum(frob(x - y) for x, y in zip(start, left))
    factor = (bound * 1002 / (1000 * freq)).exp()
    err = ((delta + jump + defect / freq) * factor).upper()
    return start, end, err, defect


def advance(X, J, p, q, freq, left, delta):
    start, end, err, defect = step_bound(X, J, p, q, freq, left, delta)
    if freq >= 512 * FREQ or err < A(1) / 2000 or defect < A(1) / 10000:
        return end, err
    # A fast support transition may need shorter polynomials. Reintegrate only
    # this interval. Its endpoint jumps are enclosed just as on the main grid.
    y = np.concatenate([np.asarray(t.mid().tolist(), dtype=float) for t in start], axis=1)
    rows = np.asarray(X.tolist(), dtype=float)
    fine = propose(rows, y, q + 1 / freq, 2e-12, start=q, freq=8 * freq)
    for i, poly in enumerate(fine):
        left, delta = advance(X, J, poly, q + i / (8 * freq), 8 * freq, left, delta)
        if not delta < A(1) / 100:
            break
    return left, delta


def upper(x):
    v = int((x.upper() * 10**12).ceil().unique_fmpz())
    return f'{v // 10**12}.{v % 10**12:012d}'


def low_rank_cutoff(W0, radius):
    W = Mat(W0.tolist())
    try:
        B = (W.transpose() * W).inv() * W.transpose()
        if frob(B) * radius < 1:
            return 6
    except ZeroDivisionError:
        pass
    return 7


def cost_bound(state, error, X, spectral=False):
    """Upper-bound S/f using an enclosure of W and the logistic loss."""
    U, V = state
    size = (frob(U)**2 + frob(V)**2).sqrt().upper()
    factor_size = (op(U)**2 + op(V)**2).sqrt().upper() if spectral else size
    shift = 4 * error * (factor_size + error / 2)
    G = U.transpose() * V
    m = X * Mat(64, 1, G.entries())
    L = sum((shift - x).exp() for x in m.entries()).upper()
    f = -L.log() - L
    if f > 0:
        return upper((size + error)**2 / (2 * f))
    return None


def problem(args, seed, k):
    """Load exact inputs and a proposal, bound the initial radius for the chosen representation."""
    with np.load(OUT / 'q101_inputs.npz') as inputs:
        W0 = inputs[args.variant][seed - 100]
        C = inputs[f'C{k}'][seed - 100]
    if not np.array_equal(C, 2 * sample(seed, k, True)):
        raise ArithmeticError('Sample differs from the gap problem')
    ball = A(1) / 10**9
    delta = ball
    if args.variant.startswith('symmetric'):
        cutoff = 7
        U, V = [Mat(Z.tolist()) for Z in np.hsplit(W0, 2)]
        W0 = reduced(W0)
        T = Mat(W0[:, :8].tolist())
        # For U=Q|U|, ||U-QT||_F <= ||U^T U-T²||_F / T_11, T scalar.
        delta += 2 * frob(U.transpose() * U - T * T) / T[0, 0] + frob(U - V)
    else:
        cutoff = low_rank_cutoff(W0, ball)
    left = [Mat(Z.tolist()) for Z in np.hsplit(W0, 2)]
    X = Mat(C.tolist()) / 2
    J = X.transpose()
    path = np.load(filename(args, seed, k))
    if not len(path) or path.shape[1:] != (DEGREE + 1, len(W0), 16):
        raise ValueError("Empty or incompatible proposal")
    return cutoff, left, delta, X, J, path


def validate(job):
    args, seed, k = job
    gaps = []
    for name in ('q101_gap.csv', 'q101_gap_extra.csv'):
        with (OUT / name).open() as data:
            gaps.extend(r for r in csv.DictReader(data) if (int(r['seed']), int(r['k'])) == (seed, k))
    cutoff, left, delta, X, J, path = problem(args, seed, k)
    thresholds = [r[f'rank{cutoff}_lower'] for r in gaps]
    lower = thresholds[0]
    val = None
    for j, p in enumerate(path):
        left, delta = advance(X, J, p, j / FREQ, FREQ, left, delta)
        time = (j + 1) / FREQ
        if not delta < A(1) / 100:
            return seed, k, args.variant, cutoff, time, '-', '-', lower, 'tube'
        if j + 1 == len(path) or (time >= 6 and (j + 1) % (FREQ // 2) == 0):
            val = cost_bound(left, delta, X)
            if val is not None and Fraction(val) < Fraction(lower):
                return seed, k, args.variant, cutoff, time, upper(delta), val, lower, 'certified'
    lower = max(thresholds, key=Fraction)
    if val is None or Fraction(val) >= Fraction(lower):
        val = cost_bound(left, delta, X, spectral=True)
    if val is not None and Fraction(val) < Fraction(lower):
        return seed, k, args.variant, cutoff, time, upper(delta), val, lower, 'certified'
    return seed, k, args.variant, cutoff, time, upper(delta), val, lower, 'gap'


if __name__ == '__main__':
    args = options()
    print('seed,k,variant,exclude_rank,q,error_upper,cost_upper,rank_cost_lower,status', flush=True)
    with Pool(args.jobs) as pool:
        for result in pool.imap(validate, jobs(args)):
            print(*result, sep=',', flush=True)
