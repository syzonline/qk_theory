"""Rigorous direct-flow checkpoints and continuous error-free interval for Q101.

Run from review/checks-indep:
    python -IB q101_direct.py > out/q101_direct.csv
Requires python-flint, NumPy and SciPy. See ../q101/direct.md.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_proxy import quadratic, SIGNS, cert
from q101_enclose import A, Mat, Poly, OUT, np, frob, cheb, weight, upper, D
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

DEG = 12
NODES = np.polynomial.chebyshev.chebpts2(DEG + 1)
VANDER = np.vander(NODES, DEG + 1, increasing=True)
TARGETS = ('5', '5.97', '6', '8', '16', '32', '64', '128')
ROOT8 = A(8).sqrt()
STOP = 5.5


def proposal(X, W):
    """Floating-point trajectory for interpolation only."""
    U, V = np.hsplit(W, 2)

    def rhs(q, G):
        b = np.exp(q)
        return (b/len(X)) * (np.exp(b-1-np.logaddexp(0., X @ G)) @ X)

    sol = solve_ivp(rhs, (0, STOP), (U.T @ V).ravel(), method='DOP853',
                    dense_output=True, rtol=2e-12, atol=2e-12)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.sol


def evaluate(P, x):
    m = P[-1]
    for v in P[-2::-1]:
        m = m*x + v
    return m


def defect(X, P, q, step):
    """Uniform residual in q-time. Local variable x=(q_current-q)/step."""
    n = X.nrows()
    m = X * Mat([v.entries() for v in P]).transpose()
    b = [A(q).exp()]
    for j in range(1, D+1):
        b.append(b[-1]*step/j)
    eb = (b[-1]*step/(D+1)*A(step).exp()).upper()
    b = Poly(b)
    weights = []
    error = A(0)
    for row in m.tolist():
        vals, err = weight(b, Poly(row), eb)
        error += err
        weights.extend(vals + [0]*(D+1-len(vals)))
    field = (Mat(n, D+1, weights).transpose() * X) / n
    residual = [Mat(8, 8, v) for v in field.tolist()]
    for i in range(1, len(P)):
        residual[i-1] -= P[i]*(i/step)
    return (sum(frob(z) for z in cheb(residual)) + 4*error/n).upper()


def segment(X, sol, start, width):
    step = width/2
    q = start+step
    vals = sol(q + step*NODES).T
    coeff = np.linalg.solve(VANDER, vals)
    P = [Mat(8, 8, v.tolist()) for v in coeff]
    bound = defect(X, P, q, step)
    if bound > A(1)/10**6 and width > 1/32:
        yield from segment(X, sol, start, step)
        yield from segment(X, sol, q, step)
    else:
        yield P, coeff, width*bound


def positive_interval(P, err, left, right):
    """Bound all scores on the part of this segment with alpha in [0.5,5.96]."""
    curvature = sum(i*(i-1)*frob(P[i]) for i in range(2, len(P)))

    def minimum(G):
        return min((G[j, j]-sum(abs(G[i, j]) for i in range(8) if i != j)).lower()
                   for j in range(8))

    def visit(a, b, ga, gb):
        if gb.trace()/8 + err/ROOT8 < A(1)/2 or ga.trace()/8 - err/ROOT8 > A(149)/25:
            return A(1000)
        lo = min(minimum(ga), minimum(gb)) - ROOT8*(err + curvature*(b-a)**2/8)
        if lo > A(1)/10000:
            return lo.lower()
        if b-a < 2**-18:
            raise ArithmeticError('unresolved interval')
        x = (a+b)/2
        gx = evaluate(P, x)
        return min(visit(a, x, ga, gx), visit(x, b, gx, gb))

    return visit(-1, 1, left, right)


def lower(x):
    v = int((x.lower()*10**12).floor().unique_fmpz())
    return f'{v//10**12}.{v%10**12:012d}'


def decisions(G, radius, final):
    values = [v * int(s) for v, s in zip((SIGNS*G).entries(), cert.S.ravel())]
    smallest = min(abs(v).lower() for v in values) - ROOT8*radius
    if not smallest > 0:
        raise ArithmeticError(('unresolved decision', smallest))
    bad = np.array([v < 0 for v in values])
    return int(bad.sum()), int((bad & final).sum()), lower(smallest)


def checkpoint(G, err, target, final):
    """Transfer a ball at any chosen time to the exact level crossing."""
    offset = abs(G.trace()/8 - A(target)) + err/ROOT8
    radius = (err + 16*offset).upper()
    return (*decisions(G, radius, final), upper(radius))


def initial(C, W):
    final = quadratic(C, 1)[1]
    if (final == 0).any():
        raise ArithmeticError('limit tie')
    final = final < 0
    U, V = [Mat(v.tolist()) for v in np.hsplit(W, 2)]
    left = U.transpose()*V
    ball = A(1)/10**9
    err = (frob(Mat(W.tolist())) + ball/2)*ball
    if not left.trace()/8 + err/ROOT8 < A(1)/2:
        raise ArithmeticError('initial progress')
    return left, err, final, decisions(left, err, final)


def trial(seed, C, W):
    left, err, final, startup = initial(C, W)
    sol = proposal(C/2, W)
    X = Mat(C.tolist()) / 2
    result = []
    positive = A(1000)
    for j in range(int(4*STOP)):
        for P, coeff, added in segment(X, sol, j/4, 1/4):
            start = evaluate(P, -1)
            err = (err + frob(start-left) + added).upper()
            left = evaluate(P, 1)
            positive = min(positive, positive_interval(P, err, start, left))
            while len(result) < len(TARGETS):
                label = TARGETS[len(result)]
                if not left.trace()/8 >= A(label):
                    break
                trace = coeff[:, ::9].mean(axis=1)
                x = brentq(lambda z: np.polynomial.polynomial.polyval(z, trace) - float(label), -1, 1)
                x = max(-1., min(1., x))
                result.append((label, *checkpoint(evaluate(P, x), err, label, final)))
            if len(result) == len(TARGETS):
                if not left.trace()/8 - err/ROOT8 > A(149)/25:
                    raise ArithmeticError('interval incomplete')
                return [(seed, 1, *r, int(final.sum()), lower(positive), *startup) for r in result]
    raise ArithmeticError('proposal too short')


if __name__ == '__main__':
    with np.load(OUT/'q101_inputs.npz') as inputs:
        all_C, all_W = np.int64(inputs['C1']), inputs['pilot']
    print('seed,k,alpha,errors,intersection,min_abs_doubled_gap_lower,error_upper,'
          'limit_errors,interval_doubled_gap_lower,initial_errors,initial_intersection,initial_abs_doubled_gap_lower')
    for s, (C, W) in enumerate(zip(all_C, all_W), 100):
        for row in trial(s, C, W):
            print(*row, sep=',', flush=True)
