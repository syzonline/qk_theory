"""Exact algebra and cone bounds for ../q101/lex.md.

    /usr/bin/python3 -IB q101_lex.py > out/q101_lex.txt
"""
import sympy as sp


Q = sp.Rational
L = sp.Matrix([[1, 0, 2], [0, -1, 0], [2, 0, 0]])
Z = sp.diag(1, 1, 0)
GAMMA = sp.diag(1, 1, -Q(1, 4))


def check_dynamics():
    A, B, x, z, beta, ell = sp.symbols("A B x z beta ell", real=True)
    d1, d2, d3, f = sp.symbols("d1 d2 d3 f", real=True)
    C = sp.Matrix([[A, 0, x], [0, B, 0], [x, 0, z]])
    D = sp.Matrix([[d1, 0, f], [0, d2, 0], [f, 0, d3]])
    M = sp.diag(1, 1, -ell) + beta*L
    cp, dp = M*C+C*M, -M*D-D*M
    ap, xp, zp = cp[0, 0], cp[0, 2], cp[2, 2]
    r, y, T = x/A, z/A, x**2/A
    I = ((C-D)*L).trace()
    trace = ((C+D)*L**2).trace()
    ip = 2*I - 4*(1+ell)*x + 4*(d1-d2) + 4*(3-ell)*f + 2*beta*trace
    P = d2-d1-2*f
    pp = -2*P + 2*beta*(d2+3*d1+2*d3+2*f) - 2*(1-beta+ell)*f
    equations = [
        ap/A - (2*(1+beta)+4*beta*r),
        xp/x-ap/A - (-(1+ell)-beta-4*beta*r+2*beta*(1+y)/r),
        (zp-y*ap)/A - (-2*(1+ell+beta+2*beta*r)*y+4*beta*r),
        ((cp-dp)*L).trace()-ip,
        trace - (5*A+B+4*x+4*z+(D*L**2).trace()),
        zp-2*xp*r+ap*r**2+2*(ell+2*beta*r)*(z-T),
        dp[1, 1]-dp[0, 0]-2*dp[0, 2]-pp,
        ip-(2*I-4*(1+ell)*x-4*P+4*(1-ell)*f+2*beta*trace),
        xp-(1+beta-ell)*x-2*beta*(A+z),
        dp[0, 2]+(1+beta-ell)*f+2*beta*(d1+d3),
        2*xp/x-ap/A+2*ell-4*beta/r*(1+y-r**2),
    ]
    assert all(sp.cancel(eq) == 0 for eq in equations)
    kappa = Q(5, 12)
    log_r = -Q(5, 4)+2*kappa
    assert -5+12*kappa == 0 and 2+2*log_r == Q(7, 6)
    print("Flow: eleven exact identities, kappa*=5/12, log(T) rate=7/6.")


def check_bounds():
    eps = Q(1, 1000)
    a_min = 100/eps**2
    lo, hi = Q(3, 8), Q(11, 24)
    assert max(sum(map(abs, L.row(i))) for i in range(3)) <= 3
    assert 4 > 3*eps**2
    assert 1+4*eps+hi*eps/a_min+3*eps**3 < Q(1005, 1000)
    assert 2-eps/4-eps**3-hi*eps/a_min > 1
    # Both exp(-u) and pi_0 are bounded by 2^-20 via e > 2.
    p = Q(1, 2**20)
    assert a_min > 20 and (1-eps)*100/4 > 20 and p < Q(1, 10**6)
    assert hi*(2*p+(hi*eps)**2/3) < eps
    beta = hi*eps
    dr_min = -Q(5, 4)-beta-4*beta*eps+2*(lo-eps)
    dr_max = -1-(1-p)/4+2*hi*(1+eps)
    assert -Q(51, 100) < dr_min and dr_max < -Q(32, 100)
    assert 2+2*dr_min > Q(98, 100) > Q(503, 1000) > Q(1, 2)+6*beta
    assert -2*eps+4*beta*eps < 0
    q_upper = Q(6014, 1000)
    assert 5+Q(1005, 1000)+8*eps+9*eps**3 < q_upper
    err = 2*hi/a_min+p+10*eps**2+2*q_upper*eps+2*hi*(q_upper-6)
    assert err < Q(3, 100)
    assert -5+12*lo == -Q(1, 2) and -5+12*hi == Q(1, 2)
    assert a_min*(Q(1, 2)-err) > hi*Q(51, 100)
    print("Cone: all inward inequalities strict with rational bounds.")
    print(f"  log(r)' in [{dr_min}, {dr_max}], error in I'/x <= {err}.")


def check_starts_and_orbits():
    r0, a0 = Q(1, 2000), 10**9
    t0, x0 = a0*r0**2, a0*r0
    c = sp.Matrix([[a0, 0, x0], [0, a0+4*x0+Q(5, 12)*r0, 0], [x0, 0, 2*t0]])
    d = sp.eye(3)/100
    assert 0 < r0 < Q(1, 1000) and 2*t0/a0 < Q(1, 1000)
    assert t0 > 100 and d.trace() < t0/1000
    assert -((c-d)*L).trace()/r0 == Q(5, 12)
    delta = sp.symbols("delta", positive=True)
    tilt = sp.diag(1, 1+delta, 1)
    for C, D in ((c, d), (sp.eye(3), sp.eye(3)), (tilt, tilt)):
        plus = C.cholesky().T.col_join(sp.zeros(3))
        minus = sp.zeros(3).col_join(D.cholesky().T)
        U, V = plus+minus, plus-minus
        assert U.row_join(V).rank() == 6
        assert U.T*V == C-D
    print("Starts: all three stacked ranks 6, C-D scores exact, first in cone interior.")

    b = 1-3*sp.sqrt(2)/4
    R = sp.diag(1, -1, 1)
    rows = [
        (GAMMA+L, [1, 0, b], [2, 1, 4-2*b]),
        (GAMMA-L, [0, 1, -4], [1, 2, Q(1, 16)]),
        (Z, [1, 2, 0], [1, Q(1, 2), 0]),
    ]
    out = []
    for target, u, v in rows:
        Y = sp.Matrix(u)*sp.Matrix(v).T
        orbit = [Y, Y.T, R*Y*R, R*Y.T*R]
        assert (sum(orbit, sp.zeros(3))-4*target).applyfunc(sp.expand) == sp.zeros(3)
        for X in orbit:
            assert X.rank() == 1 and (X*Z).trace() == 2
            assert all((X-other).applyfunc(sp.expand) != sp.zeros(3) for other in out)
            out.append(X)
    print("Rank-one transfer: 12 distinct rows, all top traces 2, three exact orbit means.")


def check_equal_starts():
    delta, energy = sp.symbols("delta energy", positive=True)
    scale = energy/(2*(3+delta))
    C = scale*sp.diag(1, 1, 1+delta)
    root = C.cholesky().T
    U, V = root.col_join(root), root.col_join(-root)
    perm = sp.eye(3)[:, [0, 2, 1]]
    for u, v in ((U, V), (U*perm, V*perm)):
        assert u.T*v == sp.zeros(3)
        assert u*u.T == U*U.T and v*v.T == V*V.T
        assert sp.simplify((u.T*u).trace()-energy) == 0
        assert sp.simplify((v.T*v).trace()-energy) == 0
    assert perm.T*C*perm == scale*sp.diag(1, 1+delta, 1)
    b = sp.Symbol("b")
    primal = Z/2 + sp.Matrix([[0, b, 0], [b, 0, 0], [0, 0, 0]])
    x0 = sp.Matrix([1, 2, 0])*sp.Matrix([1, Q(1, 2), 0]).T
    R = sp.diag(1, -1, 1)
    assert (primal*x0).trace() == 1+Q(5, 2)*b
    assert (primal*R*x0*R).trace() == 1-Q(5, 2)*b
    print("Equal starts: zero scores, matched energy, both left Grams fixed by the swap.")
    print("Rank-one last orbit: two optimal-primal tests are 1 +/- 5*b/2.")


if __name__ == "__main__":
    check_dynamics()
    check_bounds()
    check_starts_and_orbits()
    check_equal_starts()
