"""Hard-layer equilibrium and coefficients of Theorem R on the 32 original k=16 samples.

Python with NumPy, SciPy and python-flint. The numerical solver only proposes a point.
    python -IB q101_bias.py > out/q101_bias.csv
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_enclose import A, Mat, OUT, np, frob
from q101_gap import strict_pd
from flint import ctx

ctx.prec = 120
E = np.eye(64, dtype=int).reshape(8, 8, 64)
BASIS = np.stack([E[i, i] - E[j, j] for j in (3, 7) for i in range(j - 3, j)] +
                 [E[i, j] for i in range(8) for j in range(8) if i != j], axis=1)
V = Mat(BASIS.tolist())
VT = V.transpose()
GRAM = VT * V
T = Mat(np.diag(np.repeat([1, -1], 4)).tolist())
I = Mat(np.eye(8, dtype=int).tolist())
EPS = A((1, -39))


def outward(x, low):
    t = (x.lower() if low else x.upper()) * 10**12
    v = int((t.floor() if low else t.ceil()).unique_fmpz())
    return ('-' if v < 0 else '') + f'{abs(v) // 10**12}.{abs(v) % 10**12:012d}'


def equilibrium_moments(h):
    """Newton proposal and the rigorous first and second moments at that point."""
    y = np.zeros(h.shape[1])
    for _ in range(12):
        w = np.exp(-h @ y)
        dy = np.linalg.solve((h.T * w) @ h, h.T @ w)
        y += dy
        if np.linalg.norm(dy) < 1e-14:
            break
    y = Mat(y[:, None].tolist())
    rows = Mat(h.tolist())
    weights = [(-m).exp() for m in (rows * y).entries()]
    mass = Mat(len(weights), 1, weights)
    total = sum(weights)
    grad = rows.transpose() * mass / total
    # The second moment differs from the covariance by a positive rank-one matrix.
    weighted = Mat([[a * b for b in row] for a, row in zip(weights, rows.tolist())])
    moment = rows.transpose() * weighted / total
    return y, grad, moment


def equilibrium(C):
    """Verify Hessian eigenvalue bounds at the center and enclose the equilibrium."""
    coords = C.reshape(-1, 8, 8)
    H = C[coords.trace(axis1=1, axis2=2) == 2].reshape(-1, 64)
    if not np.all(H @ np.diag(np.repeat([1, -1], 4)).ravel() == 0):
        raise ArithmeticError('hard layer')
    y, grad, moment = equilibrium_moments(H @ BASIS / 2)
    cov = moment - grad * grad.transpose()
    if not (frob(grad) < EPS / 100 and strict_pd(cov - GRAM * 121 / 10000)
            and strict_pd(GRAM * 1699 / 10000 - cov)):
        raise ArithmeticError('unverified equilibrium')
    center = V * y
    if not frob(center) + EPS < A(44) / 10:
        raise ArithmeticError('norm')
    return Mat(8, 8, center.entries()), moment


def coefficients(C):
    """D_1(b)=D_A/(1+b)+D_B/(1-b)+D_cross. All are in the 62-dimensional space W."""
    Y, moment = equilibrium(C)
    mask = np.arange(8) // 4
    comp = mask[:, None] + mask[None, :]
    sy = (Y + Y.transpose()) / 4
    # Moment is V^T cov V at the true root, up to the certified tilt error.
    # Work directly with the second moment, whose centered first moment vanishes at the root.
    rhs = Mat([[sy[i, j] if comp[i, j] == tag else 0 for tag in (0, 2, 1)]
               for i in range(8) for j in range(8)])
    center = V * moment.solve(VT * rhs) / 4
    # See sampled-c.md for the Frobenius perturbation bound.
    D = [Mat(8, 8, [A(x, (1, -27)) for x in col]) for col in center.transpose().tolist()]
    return Mat(8, 8, [A(x, (1, -39)) for x in Y.entries()]), D


def trial(seed, C):
    Y, D = coefficients(C)
    values = [m[i, j] for m in (Y, *D) for i, j in ((0, 4), (4, 0))]
    return seed, 16, *[outward(x, low) for x in values for low in (True, False)]


if __name__ == '__main__':
    print('seed,k,' + ','.join(f'{tag}_{ij}_{side}' for tag in ('Y', 'A', 'B', 'cross')
                               for ij in (15, 51) for side in ('lo', 'hi')))
    with np.load(OUT/'q101_inputs.npz') as inputs:
        for seed, C in enumerate(inputs['C16'], 100):
            print(*trial(seed, C), sep=',', flush=True)
