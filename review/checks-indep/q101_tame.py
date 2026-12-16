"""Exact finite algebra checks for sphere.md §§2.2 and 4.2.

    /usr/bin/python3 -IB q101_tame.py > out/q101_tame.txt
"""
import sympy as sp


def check_metric():
    # A nonorthogonal chart with two moving normal vectors. The Hessians
    # are symmetric so that differentiation in the two base directions commutes.
    a = sp.Matrix([[2, 1], [0, 1], [0, 0], [0, 0]])
    n = sp.eye(4)[:, 2:]
    g = a.T*a
    nu = a.T*sp.Matrix([3, 4, 0, 0])/20
    x = a*g.inv()*nu
    k = x.dot(x)
    hess = [sp.Matrix([[j, 1-j], [1-j, 2+j]]) for j in range(5)]
    jac = lambda v: sp.Matrix.vstack(*[(h*v).T for h in hess[:4]])
    v, w = sp.Matrix([1, 3]), sp.Matrix([-2, 1])
    da, dnu = jac(w), hess[4]*w
    dn = -a*g.inv()*da.T*n + n*sp.Matrix([[0, 1], [-1, 0]])
    dg = da.T*a+a.T*da
    dx = da*g.inv()*nu+a*g.inv()*(dnu-dg*g.inv()*nu)
    for offset, y in (
        (1, sp.Matrix([3, 4])/5), (1, sp.Matrix([6, 8])/5),
        (1, sp.zeros(2, 1)), (0, sp.Matrix([-1, 2])/4), (0, sp.zeros(2, 1))
    ):
        root = sp.sqrt(1-k*(y.dot(y)-offset))
        tau = (y.dot(y)-offset)/(1+root)
        d = n*y-tau*x
        horizontal = a+d*nu.T
        vertical = n-x*y.T/root
        assert (a.T*d+tau*nu).applyfunc(sp.simplify) == sp.zeros(2, 1)
        assert sp.simplify(d.dot(d)-offset-2*tau) == 0
        assert (horizontal.T*horizontal-g-offset*nu*nu.T).applyfunc(sp.simplify) == sp.zeros(2)
        assert (horizontal.T*vertical).applyfunc(sp.simplify) == sp.zeros(2)
        expected = sp.eye(2) + k*y*y.T/root**2
        assert (vertical.T*vertical-expected).applyfunc(sp.simplify) == sp.zeros(2)
        dtau = tau**2*x.dot(dx)/root
        dd = dn*y-dtau*x-tau*dx
        residual = (horizontal*v).dot(dd)+(jac(v)*w).dot(d)+tau*(hess[4]*v).dot(w)
        assert sp.simplify(residual) == 0
    print("Metrics sphere (5)-(6) and upper-dual (2): six identities exact for both offsets.")


def check_schur():
    # Dense rational matrix, general symbolic generator and two moving frames.
    w = sp.Matrix(5, 6, lambda i, j: ((i+2)*(j+3)+i*i+j*j) % 11-5)
    h, c1, c2 = [sp.Matrix(m, m, sp.symbols(f"{name}0:{m*m}"))
                 for name, m in (("h", 6), ("l", 5), ("r", 6))]
    h, c1, c2 = h+h.T, c1-c1.T, c2-c2.T
    k = h+c2
    dw = w*k-c1*w
    d_inv, z = w[:2, :2].inv(), w[2:, :2]
    r = d_inv*w[:2, 2:]
    e = w[2:, 2:]-z*r
    dr = d_inv*(dw[:2, 2:]-dw[:2, :2]*r)
    de = dw[2:, 2:]-dw[2:, :2]*r-z*dr
    rhs_r = (k[:2, 2:]+r*k[2:, 2:]-(k[:2, :2]+r*k[2:, :2])*r
             -d_inv*c1[:2, 2:]*e)
    rhs_e = e*(k[2:, 2:]-k[2:, :2]*r)-(c1[2:, 2:]-z*d_inv*c1[:2, 2:])*e
    assert (dr-rhs_r).applyfunc(sp.expand) == sp.zeros(2, 4)
    assert (de-rhs_e).applyfunc(sp.expand) == sp.zeros(3, 4)
    assert w*sp.Matrix.vstack(-r, sp.eye(4)) == sp.Matrix.vstack(sp.zeros(2, 4), e)
    print("Moving frames (20): both Schur derivatives exact for symbolic generators.")
    print("Corrected low directions: high block zero, low block exactly E.")


def check_transport():
    # The moving-coordinate correction minimizes ‖v‖² + ‖a+Bv‖².
    b = sp.Matrix([[1, 3], [4, 1], [-2, 5], [3, 9]])
    a = sp.Matrix(sp.symbols("a:4"))
    u = (sp.eye(4)+b*b.T).inv()*a
    v = -b.T*u
    assert (v+b.T*(a+b*v)).applyfunc(sp.expand) == sp.zeros(2, 1)
    assert sp.expand(v.dot(v)+(a+b*v).dot(a+b*v)-a.dot(u)) == 0
    x = sp.Symbol("x", real=True)
    for sign in (-1, 1):
        y = x/(1+sign*x)
        assert sp.simplify(y.diff(x) - 1/(1+sign*x)**2) == 0
    print("Relative-margin transport: stationarity and squared speed exact.")
    print("Two-sided clipping derivative exact on both half axes.")


if __name__ == "__main__":
    check_metric()
    check_schur()
    check_transport()
