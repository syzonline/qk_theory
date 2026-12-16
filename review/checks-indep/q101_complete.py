"""Exact finite checks of complete.md, including the corank-two quotient.

    /usr/bin/python3 -IB q101_complete.py > out/q101_complete.txt
"""
from itertools import product

import sympy as sp


def lift(c):
    zero = sp.zeros(c.rows)
    return sp.BlockMatrix([[zero, c], [c.T, zero]]).as_explicit()


def kernel_witness():
    # Section 1: the left and right kernels have different tests.
    right = sp.Matrix([1, -2, 4, 1])
    left = sp.Matrix([2, -2, 3, 1])
    a = sp.diag(1, 1, 0, 0)
    b = a.copy()
    a[:2, 2] = -right[:2, :] / right[2]
    b[2, :2] = -left[:2, :].T / left[2]
    assert a * right == b.T * left == sp.zeros(4, 1)
    masks = [m for m in product((0, 1), repeat=4) if any(m[:2]) and any(m[2:])]
    rows = [(sp.Matrix(s), sp.Matrix([x*y for x, y in zip(s, m)]))
            for s in product((-1, 1), repeat=4) for m in masks]
    gaps = [min((s.T * g * x)[0] for s, x in rows) for g in (a, b)]
    assert gaps == [sp.Rational(1, 4), sp.Rational(1, 3)]
    print('p=2, legal rows:', len(rows), 'minimum doubled margins (right, left):', *gaps)


def determinant():
    # Section 3.3: verify the generator identity at a rational orthogonal R,
    # with noncommuting skew perturbations and symbolic coefficients.
    def rotation(v):
        return sp.Matrix([[1-v*v, -2*v], [2*v, 1-v*v]]) / (1+v*v)

    r = sp.diag(rotation(sp.Rational(1, 2)), rotation(sp.Rational(-1, 3)))
    x = sp.eye(4) + sp.ones(4)
    y = r*x
    c, k, h = [sp.Matrix(4, 4, sp.symbols(prefix + '0:16')) for prefix in ('c', 'k', 'h')]
    k, h = k-k.T, h-h.T
    xp, yp = c*y+k*x, c.T*x+h*y
    sym = lambda a: (a+a.T)/2
    lhs = sp.trace(sym(x.T*y).inv()*sym(xp.T*y+x.T*yp))
    rhs = sp.trace(sym(r).inv()*(2*sym(c)+(h-k)*r))
    assert sp.expand(lhs-rhs) == 0
    print('c=4, log determinant derivative: exact for symbolic generator at rational frame.')


def tensor():
    # Section 4: both skew perturbations must stay in the tensor factors.
    i = sp.eye(2)
    r = sp.Matrix([[0, -1], [1, 0]])
    z = sp.diag(1, -1)
    x = sp.Matrix([[0, 1], [1, 0]])
    w = sp.Matrix([1, 0, 1, 0])/sp.sqrt(2)
    q = sp.Matrix.hstack(*[lift(r)**a * lift(x)**b * w for a, b in product(range(2), repeat=2)])
    assert q.T*q == sp.eye(4)
    kron = sp.kronecker_product
    for c, target in ((i, kron(z, i)), (r, kron(x, i)), (z, kron(i, z)), (x, kron(i, x))):
        assert q.T*lift(c)*q == target
    assert q.T*sp.diag(-r, r)*q == kron(z*x, i)
    assert q.T*sp.diag(-r, -r)*q == kron(i, z*x)
    print('c=2, tensor factors: four symmetric and two skew generators exact.')
    t = sp.Symbol('T', positive=True)
    v = sp.Matrix([2+sp.I*sp.sqrt(12), 2-sp.I*sp.sqrt(12), -t])
    weights = sp.Matrix([t/2, t/2, 2]) / (t+2)
    assert sp.simplify(weights.dot(v)) == 0 and sp.simplify(sum(weights)) == 1
    print('Switching: zero in each projected hull for all T > 0.')


if __name__ == '__main__':
    kernel_witness()
    determinant()
    tensor()
