"""Build Q107 training rows, check the reductions and integrate the balanced product.
Run python q107_examples.py > out/q107_examples.txt (numpy, scipy, mpmath).
"""
from itertools import product, combinations
from collections import defaultdict
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, root
import mpmath as mp


def training(k):
    p = 4 if k in (11, 28) else 2
    hard = list(product(range(p), range(p, 2*p)))
    if k == 11:
        fixed = [(a, b) for a, b in hard if (a == 0) != (b == p)]
    elif k == 3:
        fixed = []
    else:
        fixed = [(0, j) for j in range(p, 2*p)]
    for signs in product((-1, 1), repeat=2*p):
        common = fixed.copy()
        split = [mask for mask in hard if mask not in common]
        if k == 3:
            mixed = [(0, 3), (1, 2)]
            if signs[0]*signs[p] == 1:
                common += mixed
                split = [(0, 2), (1, 3)]
            else:
                split += [(0, 1, 2), (0, 2, 3)]
        elif k in (28, 6):
            left = range(1 if p == 4 else 0, p)
            common += [(i, j, b) for i, j in combinations(left, 2) for b in range(p, 2*p)]
            common += [(0, i, j) for i, j in combinations(range(p, 2*p), 2)]
        assert len(split) % 2 == 0
        masks = common + split[int(signs[0] > 0)::2]
        assert len(masks) == len(set(masks)) == k
        for mask in masks:
            assert min(mask) < p <= max(mask)
            s = np.array(signs)
            yield mask, np.outer(s, s * np.isin(range(2*p), mask))   # 2X


def reduce_rows(k):
    # Group rows by their margin on the asserted invariant subspace.
    rows = list(training(k))
    d = len(rows[0][1])
    p = d//2
    rot = np.eye(d)
    if k == 3:
        rot[np.ix_([0, 2], [0, 2])] = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    labels = {3: [0, 1, 2, 1], 11: [0, 1, 1, 1]*2,
              6: [0, 1, 2, 2], 28: [0, 1, 1, 1] + [2]*4}[k]
    groups = np.eye(max(labels)+1)[labels]
    total = defaultdict(lambda: np.zeros((d, d), dtype=int))
    counts = defaultdict(int)
    hard = []
    for mask, two_x in rows:
        if len(mask) == 2:
            hard.append(two_x - np.eye(d)/p)
        coeff = np.diag(rot.T @ two_x @ rot) @ groups
        key = tuple(np.rint(coeff).astype(int))
        assert np.allclose(coeff, key)
        total[key] += two_x
        counts[key] += 1
    rank = np.linalg.matrix_rank(np.reshape(hard, (-1, d*d)))
    assert rank == d*d - 2
    for key in total:
        expected = groups @ (np.array(key) / groups.sum(axis=0))
        assert np.allclose(rot.T @ total[key] @ rot, counts[key] * np.diag(expected))
    print(f'd={d} k={k} rows={len(rows)} hard={len(hard)} rank={rank}')
    for key in sorted(counts):
        print('  margin', np.array(key), '/ 2  count', counts[key])
    return np.array(list(counts))/2, np.array(list(counts.values())), groups.sum(axis=0)


def scalar(k, data):
    # Use the mask multiplicities and unapproximated logistic forces, with
    # alpha as time. RK4 step refinement tests truncation, not a certificate.
    X, weights, _ = data
    mp.mp.dps = 40
    D = [int(x) for x in X @ np.array([3, -1])]
    N = list(map(int, weights))
    y0 = mp.log((2 + mp.sqrt(7))/3)/2
    w = [n*mp.exp(-d*y0) for n, d in zip(N, D)]
    def moment(j):
        return sum(a*d**j for a, d in zip(w, D))/sum(w)
    assert abs(moment(1)) < mp.mpf('1e-30')
    kap, q = moment(2)/3, moment(3)/6
    c1 = y0 / kap
    old = (2*c1 + q*c1**2) / kap
    c2 = old - 2*y0**2 / kap
    def f(a, y):
        w = [n/(1 + mp.exp(a + d*y)) for n, d in zip(N, D)]
        force = sum(x*d for x, d in zip(w, D)) / (3*sum(w))
        return (force*a + y*(1 + 2*force)) / (a + 3*y*force)
    def show(*nums):
        print(*(mp.nstr(x, 16) for x in nums))
    print('  y* kappa q c1 c2 uncorrected')
    show(y0, kap, q, c1, c2, old)
    print('  RK4 step alpha alpha^2*(y-y*-c1/alpha) alpha^3*remainder')
    for steps in [4, 8]:
        a, y, h = mp.mpf(1), mp.mpf(0), mp.mpf(1)/steps
        for target in [64, 256, 1024, 4096]:
            while a < target:
                v1 = f(a, y)
                v2 = f(a+h/2, y+h*v1/2)
                v3 = f(a+h/2, y+h*v2/2)
                v4 = f(a+h, y+h*v3)
                y += h*(v1+2*v2+2*v3+v4)/6
                a += h
            estimate = a*a*(y-y0-c1/a)
            show(h, a, estimate, (estimate-c2)*a)


def integrate(k, data):
    X, weights, sizes = data
    p = int(sum(sizes)/2)
    def ode(a, g):
        m = X @ g
        w = weights * np.exp(m.min()-m) / (1+np.exp(-m))
        dg = g * (w @ X) / sizes
        return dg * (2*p/(dg@sizes))
    grid = [16, 64, 256, 1024]
    result = solve_ivp(ode, [1, grid[-1]], np.ones(3), method='DOP853',
                       t_eval=grid, rtol=1e-13, atol=1e-14)
    assert result.success
    if k in (28, 6):
        y0 = 2*np.log(2)/p
        print('  alpha b r alpha*(y-y*) flow_prediction path_difference')
        for a, (u, v, w) in zip(grid, result.y.T):
            b = 1-w/a
            r = np.log(u/w)+(p-1)*np.log(v/w)
            print(a, *(f'{x:.10f}' for x in (b, r, a*((u-v)/p-y0), 2*y0/(1+b), 2*y0)))
    else:
        basis = np.array([[1, 1], [-1, 0], [1, -1]])
        idx = X.sum(axis=1) == 1
        H = X[idx] @ basis
        def mean(y):
            w = weights[idx] * np.exp(-H@y)
            return w/sum(w)
        sol = root(lambda y: mean(y)@H, [0.1, 0.3], tol=1e-13)
        assert np.linalg.norm(sol.fun) < 1e-13
        y, x = sol.x
        W = np.diag([1, 2]) @ H.T * mean(sol.x)
        K = W @ H
        c1 = np.linalg.solve(K, sol.x)
        rhs = 2*c1 + W @ (H@c1)**2/2
        old = np.linalg.solve(K, rhs)
        c2 = np.linalg.solve(K, rhs - [x*x/2, 2*x*y])
        print('  (y*,x*)', sol.x, 'c1', c1, 'c2', c2, 'uncorrected', old)
        for a, g in zip(grid, result.y.T):
            yx = ((g*sizes)@basis) / [4, 2]
            print(a, 'scaled second coefficient', a*a*(yx-sol.x-c1/a))


def ridge():
    print('two-point logistic GD vs ridge: step a b matched_B')
    h = lambda a: 1/(1+np.exp(a))
    a = b = 0.
    for t in range(1, 100001):
        v = h(2*a+b)
        a += h(a) + 2*v
        b += v
        if t in (10, 1000, 100000):
            B = brentq(lambda z: z - a*h(2*a+z)/(h(a)+2*h(2*a+z)), 0, a)
            print(t, *(f'{x:.10f}' for x in (a, b, B)))


if __name__ == '__main__':
    for k in [11, 28, 3, 6]:
        (scalar if k == 11 else integrate)(k, reduce_rows(k))
    ridge()
