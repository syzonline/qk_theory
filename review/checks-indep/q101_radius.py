"""Integer instances of scaling-counterexample.md and radius.md at k=225.

From review/checks-indep: python -IB q101_radius.py > out/q101_radius.txt
"""
from fractions import Fraction
from itertools import product

import numpy as np


# Object arrays keep all matrix products in unbounded Python integer arithmetic.
I = np.eye(8, dtype=object)
T = np.diag([1]*4 + [-1]*4).astype(object)
E = I[:, 0:1] @ I[4:5, :]
S = np.array(list(product((-1, 1), repeat=8)), dtype=object)
M = np.array([x for x in product((0, 1), repeat=8) if any(x[:4]) and any(x[4:])], dtype=object)
ONE = M[:, :4].sum(1) == 1
HARD = M.sum(1) == 2
X = S[:, None, :, None] * (S[:, None, None, :] * M[None, HARD, None, :])
C = X.reshape(-1, 64)  # 2X_i for hard rows
C0 = np.ones((8, 1), dtype=object) @ np.array([[1, 0, 0, 0, 1, 1, 0, 0]], dtype=object)


def check(m, shear):
    """e=1/m², epsilon=shear/m. Q, P, R, L are integer numerators."""
    d = m**4 + 1
    Q = d*I
    Q[:2, :2] = [[d-2, -2*m*m], [2*m*m, d-2]]
    P = np.diag([2*m*m]*4 + [1, 5, 1, 1]).astype(object)
    P[4, 5] = P[5, 4] = 2
    R, L = m*I+shear*E, m*I-shear*E
    assert np.array_equal(Q.T @ Q, d*d*I) and np.array_equal(L @ R, m*m*I)
    G, unit = L @ Q @ P @ R, d*m**4
    values = ((S @ G)*S) @ M.T
    active = values[:, ONE]
    assert values.shape == (256, 225) and active.min() > 0 and values[:, ~ONE].min() > 2*unit
    radius = max(abs(Fraction(2*unit, z)-1) for z in (active.min(), active.max()))
    s = np.array([-1, 1, 1, 1, 1, -1, 1, 1], dtype=object)
    gap = Fraction(s @ G[:, 4], 2*unit)
    assert gap < 0

    # Pull back the orthogonal dual, then remove lambda X_0, lambda=8/d.
    D = R.T @ Q @ L.T
    B = D - (4*m*m)*C0
    t = B.trace()
    assert t % 8 == 0 and (B*T).sum() == 0 and t > 0
    Z = B-(t//8)*I
    Y = 240*Z  # 15 times inverse hard covariance applied to Z
    for i in range(8):
        for j in range(8):
            if (i < 4) != (j < 4):
                Y[i, j] = 64*(4*Z[i, j]-Z[j, i])
    weights = 30*t + C @ Y.ravel()
    assert len(C) == 4096 and weights.min() > 0
    assert np.array_equal((weights @ C).reshape(8, 8), 60*len(C)*B)
    assert np.array_equal(L.T @ D @ R.T, m**4*Q)
    print('epsilon', Fraction(shear, m), 'e', Fraction(1, m*m))
    print('active rows', active.size, 'positive hard multipliers', len(C))
    print('max |a-1|', radius, 'test gap', gap)
    if shear:
        print('max |a-1| / epsilon', radius*Fraction(m, shear))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Integer checks require Python assertions')
    check(100, 0)
    check(100, 1)
