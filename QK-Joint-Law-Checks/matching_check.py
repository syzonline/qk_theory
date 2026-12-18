"""Reproduce the four-mask parity examples and the mixed-law last crossing.

Usage: python matching_check.py
Requires Python 3.10+, NumPy and SciPy. The only output file is matching.csv next
to this script. Index labels in this docstring are one-based.

Each s in {-1,+1}^8 has probability 1/256. For a parity pair P,Q use
i=1+2*[P=-1]+[Q=-1] and flip exactly (i,i+4).
Good law: P=s1 s2 s3 s4 s5, Q=s4 s5 s6 s7 s8.
Bad law: P=s1 s2 s5 s6, Q=s3 s4 s7 s8.
Mix the good law with mass epsilon, the bad law with mass 1-epsilon.
Loss is mean pairwise logistic. At physical time 0, G=0 and both Grams
equal H=I+(3/4)X-(1/2)Z, with X16=X61=+1, X25=X52=-1, other entries 0,
and Z=diag(1,1,0,0,-1,-1,0,0).
All support, character, margin and grouped-gradient tests are integer exact.
Time integrations are numerical checks of the analytical asymptotics.
"""
import csv
from itertools import combinations
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp

r, q = 0.75, 0.50
S = 1 - 2*((np.arange(256)[:, None] >> np.arange(8)) & 1)
I = np.eye(8, dtype=np.int64)
P = np.diag([1, 1, 0, 0, 1, 1, 0, 0])
Z = np.diag([1, 1, 0, 0, -1, -1, 0, 0])
X = np.zeros_like(I)
X[0, 5] = X[5, 0] = 1
X[1, 4] = X[4, 1] = -1
H4 = 4*I + 3*X - 2*Z
assert np.array_equal(X@X, P) and np.array_equal(Z@Z, P)
assert not (Z@X + X@Z).any()
assert np.array_equal((H4-4*I)@(H4-4*I), 13*P) and 13 < 4**2

def character(indices):
    return S[:, np.array(indices)-1].prod(axis=1)

def exact_checks(good):
    pchar, qchar = ((1,2,3,4,5), (4,5,6,7,8)) if good else ((1,2,5,6), (3,4,7,8))
    i = 2*(character(pchar) == -1).astype(int) + (character(qchar) == -1)
    mask = I[i] + I[i+4]
    assert np.all(np.bincount(i, minlength=4) == 64)
    for degree in range(1, (4 if good else 3) + 1):
        for indices in combinations(range(1,9), degree):
            chi = character(indices)
            assert all(chi[i == k].sum() == 0 for k in range(4))
    parity = character((1,2,5,6))
    assert [int(parity[i == k].sum()) for k in range(4)] == (
        [0,0,0,0] if good else [64,64,-64,-64])
    x2 = S[:,:,None]*(S*mask)[:,None,:]  # training matrix times two
    assert np.array_equal(x2.sum(axis=0), 64*I)  # E[X_train] = I/8
    def dots(Y):
        return np.einsum("nab,ab->n", x2, Y)
    active = i < 2
    pair_delta = character((1,6)) - character((2,5))
    assert np.array_equal(dots(P), 2*active.astype(int))
    assert np.array_equal(dots(I-P), 2*(~active).astype(int))
    assert np.array_equal(dots(X), pair_delta*active)
    assert not dots(Z).any()
    # Exact coefficients of the four logistic weights h(m-z), h(m), h(m+z), h(g).
    coeffs = (16*(P-X), 32*P, 16*(P+X)) if good else (0*P, 64*P, 0*P)
    for d, expected in zip((-2,0,2), coeffs):
        assert np.array_equal(x2[active & (pair_delta == d)].sum(axis=0), expected)
    assert np.array_equal(x2[~active].sum(axis=0), 64*(I-P))
    if not good:
        assert np.all(dots(H4) == 8)  # all margins equal 1
    err8 = S*(S@H4)
    assert np.array_equal((err8<0).sum(axis=0), [128,128,0,0,0,0,0,0])
    assert not (err8 == 0).any()
    flip = S * np.array([1,1,1,1,-1,-1,-1,-1])
    assert np.all((flip*(flip@H4))[err8<0] > 0)
    return i

def reduced(A, B, L):
    hp = (1+r)*np.sinh(A+B)  # m+z
    hm = (1-r)*np.sinh(A-B)  # m-z
    m, z = (hp+hm)/2, (hp-hm)/2
    # e^m times each summand of D. epsilon may underflow in its
    # subtraction from 4, but never in the decisive exp(z-L) factor.
    term_plus = np.exp(-z-L-np.logaddexp(0.,-hp))
    term_minus = np.exp(z-L-np.logaddexp(0.,-hm))
    term_zero = (4-2*np.exp(-L))*np.exp(-np.logaddexp(0.,-m))
    scaled_D = term_plus + term_minus + term_zero
    return hp, hm, m, z, (term_plus-term_minus)/scaled_D, scaled_D

def numerical(L, tol):
    # A=2 int a dt, B=2 int b dt. The second state is t*L*e^(-11L/3).
    # A' (physical time) = D/16. The third state t*e^(-m) is a second
    # stable representation of physical time with an independent RHS.
    def rhs(A, y):
        B = y[0]
        hp, hm, m, z, dB, scaled_D = reduced(A,B,L)
        dm = ((1+r)*np.cosh(A+B)*(1+dB) + (1-r)*np.cosh(A-B)*(1-dB))/2
        return [dB, 16*L*np.exp(m-11*L/3)/scaled_D, 16/scaled_D - dm*y[2]]
    def crossing(A, y):
        return (1-r)*np.sinh(A-y[0])/np.sinh(A)-q if A>0 else 1-r-q
    crossing.terminal = True
    crossing.direction = 1
    sol=solve_ivp(rhs, (0, np.arcsinh(12*L+30)), [0.,0.,0.],
                  rtol=tol, atol=tol/100, events=crossing, max_step=.015,
                  method='DOP853')
    assert sol.success and len(sol.t_events[0]) == 1
    Ac=sol.t_events[0][0]
    Bc, scaled_time, J=sol.y_events[0][0]
    hp,hm,mc,zc,dB,scaled_D=reduced(Ac,Bc,L)
    assert abs(hm-q*np.sinh(Ac)) < 1.e-8
    assert (1-r)*np.cosh(Ac-Bc)*(1-dB) - q*np.cosh(Ac) > 0
    assert abs(J*L*np.exp(mc-11*L/3)/scaled_time - 1) < 2.e-6
    return np.array([L,Ac,Bc,np.sinh(Ac)/L,mc/L,zc-L,mc-11*L/3,
                     scaled_time,np.log(scaled_time/L)+11*L/3])

if __name__ == "__main__":
    ia, ib = exact_checks(True), exact_checks(False)
    print("Integer checks passed. Different assignments:", (ia != ib).sum())
    print("Targets: sinh(Ac)/L, mc/L, zc-L, mc-11L/3, t_c L exp(-11L/3)")
    print(16/3, 11/3, np.log(1.5), 11*np.log(1.5)/3, 6/7*1.5**(11/3))
    rows=[]
    for level in (5,10,20,50,100,200,500,1000):
        check=numerical(level,1.e-9)
        row=numerical(level,2.e-12)
        assert np.allclose(row, check, atol=1.e-7, rtol=5.e-7)
        print(level, row[3:8])
        rows.append(row)
    with Path(__file__).with_name("matching.csv").open("w",newline="") as dst:
        out=csv.writer(dst)
        out.writerow(["L","A_cross","B_cross","sinh_A_over_L","m_over_L",
                      "z_minus_L","m_minus_11L_over_3","t_times_L_exp_minus_11L_over_3","log_t"])
        out.writerows(rows)
