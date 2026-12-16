"""Exact 2x2 reduction and alternative eight-bit design. Python 3, NumPy, SymPy."""
from itertools import product
import numpy as np
import sympy as sp


def matrix_identities():
    h, k, d = sp.symbols("h k d")
    x1,x2,y1,y2,f1,f2,g1,g2 = sp.symbols("x1 x2 y1 y2 f1 f2 g1 g2")
    def C(a,b):
        return sp.Matrix([[a,b],[-b,a]])
    def D(a,b):
        return sp.Matrix([[a,b],[b,-a]])
    X,Y,I = C(x1,x2), D(y1,y2), sp.eye(2)
    F = (C(f1,f2) + D(g1,g2))/2
    G,A,K = k*X + h*Y, h*k*I + X*Y, h*k*I + Y*X
    field = {x1:h*f1, x2:h*f2, y1:k*g1, y2:k*g2,
             h:x1*f1+x2*f2, k:y1*g1+y2*g2}
    def dt(p):
        return sum(sp.diff(p,z)*v for z,v in field.items())
    u = h**2 - x1**2 - x2**2
    v = k**2 - y1**2 - y2**2
    assert sp.expand(dt(u)) == sp.expand(dt(v)) == 0
    tests = [G.applyfunc(dt) - A*F - F*K,
             A.applyfunc(dt) - F*G.T - G*F.T,
             K.applyfunc(dt) - F.T*G - G.T*F,
             A**2 - G*G.T - u*v*I,
             K**2 - G.T*G - u*v*I]
    for M in tests:
        assert M.applyfunc(sp.expand) == sp.zeros(2)
    assert sp.expand((u*v).subs({h**2:d**2+x1**2+x2**2, k**2:1+y1**2+y2**2})) == d**2
    print("2x2 differential identities and both residual invariants: exact")


def alternative_design():
    # Integer coefficient c: p=(1+gamma*c/3)/57600.
    signs = np.array(list(product([-1,1],repeat=8)),dtype=np.int64)
    valid = np.array(list(product([0,1],repeat=4))[1:],dtype=np.int64)
    masks = np.array([np.r_[a,b] for a,b in product(valid,repeat=2)])
    s = np.repeat(signs,len(masks),axis=0)
    m = np.tile(masks,(len(signs),1))
    key = s*(1-2*m)
    X2 = s[:,:,None]*(s*m)[:,None,:]
    a,b = m[:,:4],m[:,4:]
    def f3(z):
        size = z.sum(axis=1)
        return 3*(size==1) - 2*(size==2)
    c = s[:,0]*s[:,4]*(np.all(b==[1,0,0,0],axis=1)*f3(a) +
                       np.all(b==[1,1,0,0],axis=1)*f3(1-a))
    values,counts = np.unique(c,return_counts=True)
    assert values.tolist() == [-3,-2,0,2,3]
    print("counts by coefficient 3h/gamma:",dict(zip(values.tolist(),counts.tolist())))
    assert len(c) == 57600 and c.sum() == 0
    def zero_group_sum(features):
        _,idx = np.unique(features,axis=0,return_inverse=True)
        totals = np.zeros(idx.max()+1,dtype=np.int64)
        np.add.at(totals,idx.ravel(),c)
        assert not totals.any()
    zero_group_sum(s)
    zero_group_sum(key)
    block = np.arange(8)//4
    D2 = X2[:,block[:,None]==block[None,:]]
    zero_group_sum(np.c_[D2,m])
    assert not np.einsum("ij,ijkl->ikl", c.reshape(256,225), X2.reshape(256,225,8,8)).any()
    both = np.c_[s,key]
    assert not (both.T@(c[:,None]*both)).any()
    assert np.array_equal(c.reshape(256,225)[::-1],c.reshape(256,225))
    # The previous check verifies global sign symmetry, hence all odd moments vanish.
    hard = m.sum(axis=1)==2
    assert hard.sum() == 4096
    assert np.array_equal(c[hard],3*X2[hard,0,4])
    print("strict positivity iff |gamma| < 1; query, key, (D,m), E[X|s], moments to order 3: exact")
    print("hard layer unchanged, all 4096 coefficients verified")


if __name__ == "__main__":
    matrix_identities()
    alternative_design()
