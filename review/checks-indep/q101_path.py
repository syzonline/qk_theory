"""Propose polynomials for rigorous Q101 flow validation. The numerical solver is untrusted.

python -IB q101_path.py /tmp/q101 --jobs 3
Use q101_enclose.py for rigorous enclosures and decisions.
"""
from pathlib import Path
import argparse
from multiprocessing import Pool
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import sample, np
from q22_gd import init, pilot_draws
from q9_pilot_check import init_variant
from scipy.integrate import solve_ivp
from scipy.special import expit

OUT = Path(__file__).resolve().parent / "out"
DEGREE = 9
FREQ = 16
VARIANTS = ('pilot', 'whiten', 'symmetric', 'symmetric32')


def initial(seed, variant):
    if variant == "pilot":
        _, U, V = init(seed, 16, 1)
    else:
        width = 32 if variant == "symmetric32" else 16
        mode = "whiten_sum" if variant == "whiten" else "symmetric"
        E, _, W = pilot_draws(seed, width)
        Wv = init_variant(W, E, mode)
        U, V = [(w @ E) / width**0.25 for w in Wv]
    return np.column_stack([U, V])


def export_inputs(path):
    """Full binary64 initial conditions and integer-valued 2X for the finite proof."""
    seeds = range(100, 132)
    states = {v: np.stack([initial(s, v) for s in seeds]) for v in VARIANTS}
    arrays = {f'C{k}': np.int8([2 * sample(s, k, True) for s in seeds]) for k in (1, 2, 4, 16)}
    np.savez_compressed(path, **states, **arrays)


def reduced(W0):
    """Approximate symmetric starts by a rotated 8-row model. See validation.md."""
    scale = np.sqrt(np.sum(W0[:, :8]**2) / 8)
    return np.tile(np.eye(8) * scale, (1, 2))


def filename(args, seed, k):
    return args.directory / f"path_{args.variant}_{seed}_{k}.npy"


def propose(X, W0, stop, tol, start=0, freq=FREQ):
    h = W0.shape[0]

    def quantities(q, W):
        b = np.exp(q)
        m = X @ (W[:, :8].T @ W[:, 8:]).ravel()
        w = (b / len(X)) * np.exp(b - 1 - np.logaddexp(0., m))
        return m, w, (w @ X).reshape(8, 8)

    def rhs(q, y):
        W = y.reshape(h, 16)
        M = quantities(q, W)[2]
        return np.concatenate((W[:, 8:] @ M.T, W[:, :8] @ M), axis=1).ravel()

    def jacobian(q, y):
        W = y.reshape(h, 16)
        m, w, M = quantities(q, W)
        keep = w > 1e-17
        R = X[keep].reshape(-1, 8, 8)
        J = np.concatenate((W[:, 8:] @ R.transpose(0, 2, 1), W[:, :8] @ R), axis=2).reshape(-1, 16 * h)
        B = np.zeros((16, 16))
        B[:8, 8:], B[8:, :8] = M, M.T
        return np.kron(np.eye(h), B) - (J.T * (w[keep] * expit(m[keep]))) @ J

    sol = solve_ivp(rhs, [start, stop], W0.ravel(), method="Radau", jac=jacobian,
                    rtol=tol, atol=tol / 10, dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    t = np.arange(round(start * freq), round(stop * freq)) / freq
    nodes = np.polynomial.chebyshev.chebpts2(DEGREE + 1)
    power = np.vander(nodes, DEGREE + 1, increasing=True)
    path = np.empty((len(t), DEGREE + 1, h, 16))
    for j, q in enumerate(t):
        y = sol.sol(q + (1 + nodes) / (2 * freq)).T
        path[j] = np.linalg.solve(power, y).reshape(DEGREE + 1, h, 16)
    return path


def trajectory(job):
    args, seed, k = job
    X = sample(seed, k, True)
    W0 = initial(seed, args.variant)
    if args.variant.startswith("symmetric"):
        W0 = reduced(W0)
    path = propose(X, W0, args.stop, args.tol)
    np.save(filename(args, seed, k), path)
    W = path[-1].sum(0)
    G = W[:, :8].T @ W[:, 8:]
    m = X @ G.ravel()
    f = m.min() - np.log(np.exp(m.min() - m).sum())
    return seed, k, f'{np.sum(W**2) / (2 * f):.9f}'


def options(parser=None, default_ks=(1, 2, 4)):
    p = parser or argparse.ArgumentParser(description=__doc__)
    p.add_argument('directory', type=Path)
    p.add_argument('--seeds', nargs='+', type=int, default=range(100, 132))
    p.add_argument('--ks', nargs='+', type=int, default=default_ks)
    p.add_argument('--jobs', type=int, default=1)
    p.add_argument('--stop', type=int, default=11)
    p.add_argument('--tol', type=float, default=2e-12)
    p.add_argument('--variant', choices=VARIANTS, default='pilot')
    return p.parse_args()


def jobs(args):
    return [(args, s, k) for k in args.ks for s in args.seeds]


if __name__ == "__main__":
    args = options()
    args.directory.mkdir(exist_ok=True, parents=True)
    print("seed,k,rough_cost", flush=True)
    with Pool(args.jobs) as pool:
        for result in pool.imap(trajectory, jobs(args)):
            print(*result, sep=',', flush=True)
