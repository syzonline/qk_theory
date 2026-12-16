"""Enclose the slowest angular exponents on the 96 unique Q101 nuclear solutions.

    python -IB q101_rates.py /tmp/q101/warm > out/q101_rates.csv
Floating point eigenvalues propose bounds. Arb inequalities certify them.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_gap as gap
from q101_gap import IDENTITY, SKEW, arb, arb_mat, cert, enclose, kron, midpoint, np, sample
from scipy.linalg import eigh


def exponent(A, B):
    # A and B are the skew and total quadratic forms on a basis of the nullspace.
    roots, vectors = eigh(midpoint(A), midpoint(B))
    v = arb_mat(vectors[:, :1].tolist())
    for scale in (10**8, 10**7, 10**6, 10**5):
        n = round(roots[0] * scale)
        lo = arb(n - 1) / scale
        hi = arb(n + 1) / scale
        if not (lo > 0 and hi < 1):
            continue
        if not gap.strict_pd(A - B * lo):
            continue
        if (v.transpose() * (A - B * hi) * v)[0, 0] < 0:
            return f'{(n - 1) / scale:.8f}', f'{(n + 1) / scale:.8f}'
    raise ArithmeticError('unresolved Rayleigh bounds')


def verify(seed, k, data):
    C = np.int64(2 * sample(seed, k, True))
    direct, warm = data[f'{k}F'], data[f'{k}N']
    cert.verify(C, direct, False, 2e-5)
    f_mask = C @ direct[:64] - 2 < 2e-5
    f_rows = np.unique(C[f_mask], axis=0)
    f_basis = f_rows[cert.basis(f_rows)]
    f_rank = len(f_basis)
    # Compute the exact unpenalized projection onto the tight equations.
    # Every omitted row must have strict slack, so the support mean is exact.
    x, d = cert.integer_solve(f_basis @ f_basis.T, np.repeat(2, f_rank))
    g = f_basis.T @ x
    cert.need(min(C[~f_mask] @ g) > 2*d, 'incomplete active set')
    sums = f_rows @ C[f_mask].sum(0)
    cert.need(sums.min() < sums.max(), 'direct residual could vanish')
    active, rows, use, mass, P, Q, t = gap.enclosed_solution(C, warm)
    P, Q = enclose(P, t), enclose(Q, t * len(use))
    # The contraction check certifies a positive multiplier on this basis.
    # q101_certify.implied covers omitted tight inequalities. See rates.md.
    cert.need(min(mass[use]) > t, 'positive multipliers')
    basis = arb_mat(rows[use].tolist())
    dim = 64 - len(use)
    info = [seed, k, int(active.sum()), len(rows), len(use), dim, f_rank]
    if not dim:
        return (*info, '-', '-')
    # Choose an arbitrary nearby frame, project exactly onto the nullspace
    # of the independent active rows, then rotate into polar coordinates.
    frame = np.linalg.qr(rows[use].T, mode='complete')[0][:, -dim:]
    mat = arb_mat(frame.tolist())
    mat -= basis.transpose() * (basis * basis.transpose()).solve(basis * mat)
    Z = kron(Q.transpose(), IDENTITY) * mat
    Y = (kron(P, IDENTITY) + kron(IDENTITY, P)).solve(Z)
    B = Z.transpose() * Y
    A = Z.transpose() * SKEW * Y
    cert.need(gap.strict_pd(B), 'incomplete frame')
    return (*info, *exponent(A, B))


if __name__ == '__main__':
    print('seed,k,candidate_active,distinct,rank,nullity,direct_rank,kappa_lower,kappa_upper', flush=True)
    for s in range(100, 132):
        with np.load(Path(sys.argv[1]) / f'{s}.npz') as data:
            for k in (1, 2, 4):
                print(*verify(s, k, data), sep=',', flush=True)
