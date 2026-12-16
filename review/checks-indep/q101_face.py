"""Certified entry into the full-rank neighborhood of the k=16 optimal face.

Run q101_inradius.py separately to check the hard-row hypothesis, and
q101_path.py /tmp/q101 --ks 16 --stop 9 --tol 1e-10 to obtain proposals.
    python -IB q101_face.py /tmp/q101 --ks 16 > out/q101_face_pilot.csv
"""
from multiprocessing import Pool
from pathlib import Path
import sys
from fractions import Fraction

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_enclose import A, Mat, FREQ, problem, advance, cost_bound, upper, frob, op
from q101_path import options, jobs, np, DEGREE, OUT
from flint import ctx


def lower(x):
    v = int((x.lower() * 10**12).floor().unique_fmpz())
    return f'{v // 10**12}.{v % 10**12:012d}'


def min_singular(state, error):
    """Lower bound for min(sigma_min(U), sigma_min(V))/sqrt(S)."""
    size = (sum(frob(U)**2 for U in state).sqrt() + error) / A(2).sqrt()
    bounds = []
    for U in state:
        gram = U.transpose() * U
        center = gram.trace() / 8
        centered = gram - Mat([[center if i == j else 0 for j in range(8)] for i in range(8)])
        eig = center - op(centered)
        if not eig > error**2:
            return '0'
        bounds.append(lower((eig.sqrt() - error) / size))
    return min(bounds, key=Fraction)


def pair_segments(path):
    """Use two proposals for one wider candidate. The certificate checks it from scratch."""
    nodes = np.polynomial.chebyshev.chebpts2(DEGREE + 1)
    side = np.sign(nodes)
    xs = np.vander(nodes, DEGREE + 1, increasing=True)
    local = np.vander(2 * nodes - side, DEGREE + 1, increasing=True)
    source = np.column_stack([local * (side == s)[:, None] for s in (-1, 1)])
    blend = np.linalg.solve(xs, source)
    for i in range(0, len(path), 2):
        yield np.tensordot(blend, np.concatenate(path[i:i + 2]), axes=1)


def center_bounds(state, error, seed, variant):
    """Enclose the group scale and distance to the hard-layer residual at certificate time."""
    with ctx.workprec(120):
        from q101_bias import I, T, EPS, equilibrium, outward
        with np.load(OUT / 'q101_inputs.npz') as inputs:
            C = inputs['C16'][seed - 100]
            W = inputs[variant][seed - 100]
        U0, V0 = [Mat(m.tolist()) for m in np.hsplit(W, 2)]
        delta = U0 * U0.transpose() - V0 * V0.transpose()
        ball = A(1) / 10**9
        if not frob(delta) + (2 * frob(Mat(W.tolist())) + ball) * ball < 1:
            raise ArithmeticError('imbalance')
        U, V = state
        G = U.transpose() * V
        err = error * ((op(U)**2 + op(V)**2).sqrt() + error / 2)
        a, z = G.trace() / 8, (T * G).trace() / 8
        half = (err / A(8).sqrt()).upper()
        alpha = A(a, half)
        b = A(z, half) / alpha
        Y, _ = equilibrium(C)
        distance = frob(G - a * I - z * T - Y) + err + EPS
        return lower(alpha), outward(b, True), outward(b, False), upper(distance)


def validate(job):
    args, seed, k = job
    if k != 16:
        raise ValueError('Use --ks 16 for the optimal face')
    _, left, delta, X, J, path = problem(args, seed, k)
    cost = sigma = None
    freq = FREQ // 2
    for j, p in enumerate(pair_segments(path)):
        left, delta = advance(X, J, p, j / freq, freq, left, delta)
        time = (j + 1) / freq
        if not delta < A(1) / 100:
            return seed, k, args.variant, time, '-', '-', '-', 'tube'
        if time >= 8 and (j + 1) % (freq // 2) == 0:
            cost = cost_bound(left, delta, X, spectral=True)
            sigma = min_singular(left, delta)
            if cost and Fraction(cost) <= Fraction('8.02') and Fraction(sigma) >= Fraction('.25'):
                return seed, k, args.variant, time, upper(delta), cost, sigma, 'certified', *center_bounds(left, delta, seed, args.variant)
    return seed, k, args.variant, time, upper(delta), cost, sigma, 'inconclusive'


if __name__ == '__main__':
    args = options(default_ks=(16,))
    print('seed,k,variant,q,error_upper,cost_upper,sigma_lower,status,alpha_lower,b_lower,b_upper,distance_upper', flush=True)
    with Pool(args.jobs) as pool:
        for result in pool.imap(validate, jobs(args)):
            print(*result, sep=',', flush=True)
