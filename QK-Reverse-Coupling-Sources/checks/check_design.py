"""Exact enumeration for the eight-bit, one-way QK design. Run with Python 3 + NumPy.

h = gamma * c, gamma = tanh(lambda/2). The audit checks all gamma in the
full-support interval symbolically, using integer coefficients and exponents.
Matrix coordinates here are zero-based. No external data are used.
"""
from itertools import product
from fractions import Fraction
import numpy as np


def rank_mod(A, prime=101):
    """Rank mod a prime is a lower bound on the rational rank."""
    a = A.copy() % prime
    k = 0
    for j in range(a.shape[1]):
        choices = np.flatnonzero(a[k:, j])
        if choices.size == 0:
            continue
        a[[k, k+choices[0]]] = a[[k+choices[0], k]]
        a[k] = a[k] * pow(int(a[k, j]), -1, prime) % prime
        a[k+1:] = (a[k+1:] - a[k+1:, j, None] * a[k]) % prime
        k += 1
    return k


def main():
    signs = np.array(list(product([-1, 1], repeat=8)), dtype=np.int64)
    nonempty = np.array(list(product([0, 1], repeat=4))[1:], dtype=np.int64)
    masks = np.array([np.r_[a,b] for a,b in product(nonempty, repeat=2)])
    s = np.repeat(signs, len(masks), axis=0)
    m = np.tile(masks, (len(signs), 1))
    key = s * (1-2*m)
    x = s[:, :, None] * (s*m)[:, None, :]  # 2X
    assert len(x) == 57600
    c = np.zeros(len(x), dtype=np.int64)
    n = np.array([1,1,0,0])
    e = np.eye(4, dtype=np.int64)
    for a in e:
        for b in e:
            hij = s[:,0]*s[:,4]*b[0]
            for u, factor in [(a,1), (1-a,1), (n,-1), (1-n,-1)]:
                c += factor * hij * np.all(m == np.r_[u,b], axis=1)
    assert set(np.unique(c)) == {-4,-1,0,1,4}
    assert min(c) == -max(c) == -4  # positivity iff |gamma| < 1/4
    print("counts by perturbation coefficient:", dict(zip(*[v.tolist() for v in np.unique(c,return_counts=True)])))
    assert c.sum() == 0
    assert not c.reshape(256,225).sum(1).any()
    assert not np.einsum('ij,ijkl->ikl',c.reshape(256,225),x.reshape(256,225,8,8)).any()
    key_id = ((key+1)//2) @ 2**np.arange(8)
    bykey = np.zeros(256,dtype=np.int64)
    np.add.at(bykey, key_id, c)
    assert not bykey.any()
    t = np.array([1]*4+[-1]*4)
    d = x[:,t[:,None]==t[None,:]]
    _, idx = np.unique(np.c_[d,m], axis=0, return_inverse=True)
    bydm = np.zeros(idx.max()+1,dtype=np.int64)
    np.add.at(bydm, idx.ravel(), c)
    assert not bydm.any()
    pairs = np.c_[s,key]
    assert not (pairs.T @ (c[:,None]*pairs)).any()
    # Global sign reversal preserves c and negates all odd monomials.
    assert np.array_equal(c.reshape(256,225)[::-1], c.reshape(256,225))
    print("normalization, both marginals, (D,m), E[X|s], joint moments through degree 3: exact")
    hard = m.sum(1)==2
    y = x[hard].reshape(-1,64)
    assert len(y) == 4096
    gauge = np.diag(t).ravel()
    eye = np.eye(8,dtype=np.int64).ravel()
    assert (y @ eye == 2).all() and not (y @ gauge).any()
    assert gauge @ (8*eye.reshape(8,8)[4,:,None] @ eye.reshape(8,8)[4,None,:] + np.diag(t)).ravel() == 0
    r, k = y[:,4], m[hard,4]  # 2X_15 and 2X_55
    assert np.array_equal(c[hard],r)
    # Square the positive ratio (1+gamma*r) exp(-lambda*r/2)
    # (1-gamma^2)^(-k/2); lambda=log((1+gamma)/(1-gamma)).
    # Powers of 1+gamma and 1-gamma in the squared ratio must both vanish.
    assert not (2*(r==1) - r - k).any()
    assert not (2*(r==-1) + r - k).any()
    w = Fraction(225,4*len(x))
    assert w == Fraction(1,1024) and w*len(y)==4
    assert np.array_equal(y.sum(0),1024*eye)  # weighted sum X = I/2
    gram = y.T @ y  # 4096*H
    assert rank_mod(gram) == 63  # upper bound 63 from nonzero gauge
    ij = [4,32]
    assert not np.delete(gram[ij],ij,axis=1).any()
    assert np.array_equal(gram[np.ix_(ij,ij)], [[1024,256],[256,1024]])
    print("4096 hard comparisons, tilted weights 1/1024, gradient 0, rank 63, kernel span(T)")
    print("isolated Hessian on (15,51): [[4,1],[1,4]]/16; factor rates 5/8, 3/8")


if __name__ == "__main__":
    main()
