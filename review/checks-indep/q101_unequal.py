"""X3 readout correction and independent six-coordinate integration.
Run from review/checks-indep: python -IB q101_unequal.py > out/q101_unequal.txt
See ../q101/unequal.md. Float integration is diagnostic, not a proof.
"""
from fractions import Fraction as F
from itertools import product
import json
from math import atanh, comb, log1p
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

ARCHIVE = Path(__file__).resolve().parent/'out'/'unequal_long.jsonl'
GAMMA = 0.2
LAM = 2 * atanh(GAMMA)


def exact(p, q):
    # Uniform hard rows. Only pair signs, chosen positions and relative
    # weights survive projection onto (Eij, Eji).
    rows = [(t * int(j == 0), t * int(i == 0))
            for i, j, t in product(range(p), range(q), (-1, 1))]
    H = [[F(sum(x[i]*x[j] for x in rows), 4*len(rows)) for j in range(2)]
         for i in range(2)]
    c, e = F(1, 2*p), F(1, 2*q)
    f, r = F(2*(q*q-p), p*q-1), F(2*(p*p-q), p*q-1)
    u, v = F(2*q*(p-1), p*q-1), F(2*p*(q-1), p*q-1)
    w = F(2*(q-p), p*q-1)

    def apply(x, y):
        return tuple(a*x+b*y for a, b in H)
    assert apply(f, r) == (c, e)
    assert apply(u, v) == (e, c)
    assert apply(-w*(q+1), w*(p+1)) == (e-c, c-e)
    if p*p == q:
        # In Eq. (3), z_r=0, H^{-1}(c_A,0) has second entry -2q/(pq-1).
        assert apply(F(2*q*q, p*q-1), F(-2*q, p*q-1)) == (c, 0)
    return float(f)*LAM, float(r)*LAM


def design(p, q):
    # State = (Gii, Gij, Gji, Gjj, common other A, common other B).
    rows, weights = [], []
    for i, j, x, y, t in product(range(2), range(2), range(p), range(q), (-1, 1)):
        if not (i+x and j+y):
            continue
        tilt = t * int(i+x == j+y == 1 and j == 1)
        weights.append(comb(p-1, x)*comb(q-1, y)*(1 + GAMMA*tilt))
        rows.append([i, t*j, t*i, j, x, y])
    assert abs(sum(weights)-2*(2**p-1)*(2**q-1)) < 1e-8
    return 0.5*np.array(rows), np.array(weights)


def sqrt2(A):
    # Positive 2x2 square root by Cayley-Hamilton.
    det = np.sqrt(A[0, 0]*A[1, 1] - A[0, 1]*A[1, 0])
    return (A + det*np.eye(2))/np.sqrt(np.trace(A) + 2*det)


def path(p, q, joint, targets):
    rows, weights = design(p, q)
    multiplicity = np.array([1, 1, 1, 1, p-1, q-1])
    trace = np.array([1, 0, 0, 1, p-1, q-1])

    def rhs(u, state):
        # For large scores subtract a common diagonal before doing the
        # dense product, retaining the derivatives at hard-row scale.
        a, x, y, b, a0, b0 = state
        shift = (a0+b0)/2
        z = (rows @ np.array([a-a0, x, y, b-b0, 0., 0.])
             + (rows[:, 0]+rows[:, 4]-.5)*a0 + (rows[:, 3]+rows[:, 5]-.5)*b0)
        mass = weights*np.exp(-np.logaddexp(-shift, z))
        deriv = ((mass/mass.sum()) @ rows)/multiplicity
        if joint:
            G = state[:4].reshape(2, 2)
            M = deriv[:4].reshape(2, 2)
            left = sqrt2(np.eye(2) + G @ G.T)
            right = sqrt2(np.eye(2) + G.T @ G)
            deriv[:4] = (left @ M + M @ right).ravel()
            deriv[4:] *= 2*np.hypot(1., state[4:])
        speed = np.dot(trace, deriv)/(p+q)
        assert speed > 0
        return deriv*(np.exp(u)/speed)   # u = log(1+alpha)

    points = np.log1p(targets)
    res = solve_ivp(rhs, [0, points[-1]], np.zeros(6), method='Radau',
                    t_eval=points, rtol=6e-10, atol=2e-12)
    assert res.success, res.message
    for target, state in zip(targets, res.y.T):
        a, x, y, b, a0, b0 = state
        A, B = (a+(p-1)*a0)/p, (b+(q-1)*b0)/q
        assert abs((p*A+q*B)/(p+q)-target) < 1e-7*target
        yield target, (A, B, target*(x-LAM), target*y,
                       min(a-abs(y), b-abs(x), a0, b0)/2)


def main():
    archive = {}
    for raw in ARCHIVE.read_text().splitlines():
        row = json.loads(raw)
        p, q = row['nA'], row['nB']
        alpha, beta = row['alpha'], row['b']
        a = alpha*(1+beta)*(p+q)/(2*p)
        b = alpha*(1-beta)*(p+q)/(2*q)
        assert abs(a - row['mean_diag_A']*(p+q)/(2*p)) < 1e-9
        assert abs(b - row['mean_diag_B']*(p+q)/(2*q)) < 1e-9
        archive[p, q, row['mode'], round(alpha)] = (a, b, row['scaled_fwd'],
                                                  row['scaled_rev'], row['min_single'])
    print('Corrected archive: p q flow alpha a b alpha*(Gij-lambda) alpha*Gji min_single')
    for key, data in archive.items():
        print(*key, *(f'{x:.9f}' for x in data))
    print('Independent flow: p q mode alpha a b b/a^(p/q) scaled_fwd scaled_rev min_single')
    observed = set()
    for p, q in [(3, 5), (2, 4), (4, 4), (2, 6), (3, 9)]:
        if p < q:
            f, r = exact(p, q)
            print(f'limit p={p} q={q}: scaled_fwd={p*f/(p+q):.9f} scaled_rev={p*r/(p+q):.9f}')
        for joint in [False, True]:
            mode = 'joint' if joint else 'direct'
            targets = [20, 80, 160, 320, 640]
            if joint and p < q:
                targets += [2560, 10240]
            for t, data in path(p, q, joint, targets):
                key = p, q, mode, t
                if key in archive:
                    np.testing.assert_allclose(data, archive[key], rtol=2e-7, atol=2e-7)
                    observed.add(key)
                a, b, f, r, smallest = data
                if t >= 640:
                    print(*key, *(f'{x:.9f}' for x in [a, b, b/a**(p/q), f, r, smallest]))
                    if joint and p*p == q:
                        delta = (1-1/q)*log1p(-GAMMA**2)
                        pred = 2*LAM*((q-p)*(p+1)*b/a-q*delta/b)/(p*q-1)
                        print(f'  critical ratio to Eq.(4) = {a*r/(t*pred):.7f}')
                if joint and p < q and t == targets[-1]:
                    assert np.sign(r) == (1 if q <= p*p else -1)
    assert len(archive) == len(observed) == 30
    print('All 30 corrected readouts agree with the independent ODE (atol=rtol=2e-7).')


if __name__ == '__main__':
    main()
