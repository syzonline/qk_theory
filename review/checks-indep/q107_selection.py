"""硬层四位例子。按 2x2 块求核范数路径，用全部原始行核对 KKT。"""
from itertools import product

import numpy as np
from scipy.linalg import block_diag, polar
from scipy.optimize import root

R = np.array([[0., 1.], [-1., 0.]])
I = np.eye(2)
Y = block_diag(2*R, R)
X = []
for signs in product((-1, 1), repeat=4):
    for i, j in product(range(2), range(2, 4)):
        mask = np.isin(range(4), [i, j])
        X.append(np.outer(signs, signs * mask) / 2)
X = np.reshape(X, (-1, 16))


def force(a, x):
    g = block_diag(x[0]*R, x[1]*R)
    m = X @ g.ravel()
    w = np.exp(X @ Y.ravel() - m) / (1 + np.exp(-a-m))
    return (4*(w @ X)/w.sum()).reshape(4, 4)


def system(x, a):
    F = force(a, x)
    return np.array([F[0, 1], F[2, 3]]) - sum(x)/(2*a)


print("alpha x1 x2 b alpha*(x1-2) alpha*(x2-1) KKT_max")
for a in (8, 32, 128, 512, 2048):
    x = root(system, [2., 1.], args=(a,), tol=1e-12).x
    b = (x[0]-x[1])/sum(x)
    G = block_diag(a*(1+b)*I+x[0]*R, a*(1-b)*I+x[1]*R)
    Q, _ = polar(G)
    err = np.abs(force(a, x) - 4*Q/Q.trace()).max()
    assert err < 1e-12
    print(a, *(f"{v:.10g}" for v in [*x, b, *(a*(x-[2, 1])), err]))
