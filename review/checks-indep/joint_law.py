"""Finite checks for the six joint laws. No convex solver or trajectory fitting."""
import csv
from itertools import combinations
from pathlib import Path
import sys

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

SOURCE = Path(__file__).resolve().parents[2] / "QK-Joint-Law-Checks"
sys.path.insert(0, str(SOURCE))
import cycle_check as cycle

with (SOURCE / "primary.csv").open(newline="") as f:
    TABLE = list(csv.DictReader(f))
S = np.array([[int(row[f"s{i}"]) for i in range(1, 9)] for row in TABLE])
I = np.eye(8, dtype=np.int64)
assert S.shape == (256, 8) and np.all(S*S == 1) and len(np.unique(S, axis=0)) == 256
T = np.diag([1]*4 + [-1]*4)
X = np.zeros_like(I)
X[0, 5] = X[5, 0] = 1
X[1, 4] = X[4, 1] = -1
Z = np.diag([1, 1, 0, 0, -1, -1, 0, 0])


def designs():
    for label in "AB":
        yield label, np.array([[int(row[label+"_"+j])-1 for j in "ij"] for row in TABLE])
    for name, chars in [("C", ("12345", "45678")), ("D0", ("1256", "3478"))]:
        p, q = (S[:, [int(i)-1 for i in word]].prod(1) for word in chars)
        idx = (1-p)+(1-q)//2
        yield name, np.column_stack((idx, idx+4))
    for name, key in [("E", "A"), ("F", "B")]:
        yield name, np.array([cycle.selected_pair(s, key) for s in S])


def rows(pair):
    return S[:, :, None]*(S*I[pair].sum(1))[:, None, :]  # 2X_i


def rank(a):
    # The small rational Gram matrix has the same rank as the full real matrix.
    v = a.reshape(len(a), -1)
    return DomainMatrix.from_Matrix(sp.Matrix(v.T @ v)).rank()


def moments(data):
    expected = {"A": (63, 35, 62, 34, 28, 3, 160), "B": (46, 33, 46, 33, 27, 2, 64),
                "C": (56, 32, 55, 31, 24, 5, 128), "D0": (48, 30, 47, 29, 22, 4, 256),
                "E": (60, 35, 59, 34, 27, 4, 256), "F": (60, 34, 59, 33, 26, 4, 256)}
    print("law masks rows/mask rank(X,symX,Z,symZ,skewX) first_nonzero_degree distinct_negative_keys")
    for key, pair in data.items():
        a = rows(pair)
        b = 4*a-I
        ranks = tuple(rank(t) for t in (a, a+a.transpose(0, 2, 1), b,
                                        b+b.transpose(0, 2, 1), a-a.transpose(0, 2, 1)))
        assert np.all(a.sum(0) == 64*I) == (key != "B")
        assert np.all((a*T).sum((1, 2)) == 0)
        cells = np.unique(pair, axis=0)
        part = np.all(cells[:, None, :] == pair, axis=2).astype(int)
        assert np.all(part.sum(1) == 256//len(cells))
        for d in range(1, 9):
            terms = S[:, list(combinations(range(8), d))].prod(axis=2)
            if (part @ terms).any():
                break
        neg = len(np.unique(S*(1-2*I[pair].sum(1)), axis=0))
        assert (*ranks, d, neg) == expected[key]
        print(key, len(cells), part[0].sum(), ranks, d, neg)
        if key in ("C", "D0", "E", "F"):
            v = X if key in ("C", "D0") else cycle.D
            w = (a*v).sum((1, 2))//2
            assert np.all(w*2 == (a*v).sum((1, 2)))
            print("  <witness,X> counts", dict(zip(*[t.tolist() for t in np.unique(w, return_counts=True)])),
                  "mean square", (w*w).mean())
            if key in ("E", "F"):
                assert np.array_equal((a*w[:, None, None]).sum(0), 32*v if key == "E" else 0*v)
                assert not np.any(v[:4, 4:])
                chi = S[(pair == (0, 4)).all(1)][:, [0, 1, 4, 7]].prod(1)
                assert np.all(chi == (-1 if key == "E" else 1))
    assert np.all(data["E"][:, 0] == data["F"][:, 0])
    assert np.all(data["E"][:, 1] != data["F"][:, 1])
    assert np.count_nonzero(data["C"][:, 0] != data["D0"][:, 0]) == 192


def sign(x):
    return S*(S@x)


def design_b(pair):
    a = rows(pair)
    i, j = pair.T
    heavy = (i >= 2) & ((j == 4) | (j == 7))
    d3 = (a.sum(0)+4*a[heavy].sum(0))//64
    assert np.array_equal(64*d3, a.sum(0)+4*a[heavy].sum(0))
    n3 = np.diag([0, 0, 2, 2, 4, 0, 0, 4])
    n3[4, :2] = [2, -2]
    n3 += 2*np.outer(I[5]-I[6], I[5]-I[6])
    for g in (d3, n3):
        assert ((a*g).sum((1, 2)) == 6).all()
    print("B same unit margins, ranks(D,N)", sp.Matrix(d3).rank(), sp.Matrix(n3).rank())
    print("3D\n", d3, "\n3N\n", n3, sep="")
    # Scale the normalized left/right bases by their exact lengths.
    left = np.stack([I[2], I[3], I[4], I[7], I[5]-I[6]], axis=1)
    right = left.copy()
    right[:, 2] = I[0]-I[1]+2*I[4]
    # Over F_23 take sqrt(2)=5, sqrt(3)=7. The denominators are units.
    assert 5**2 % 23 == 2 and 7**2 % 23 == 3
    ell = left*np.array([1, 1, 1, 1, pow(5, -1, 23)])
    rr = right*np.array([1, 1, pow(35, -1, 23), 1, pow(5, -1, 23)])
    m = ell.T @ a @ rr
    ii, jj = np.triu_indices(5)
    sym = (m + m.transpose(0, 2, 1))[:, ii, jj] % 23
    # A nonzero minor proves independence in characteristic zero.
    assert DomainMatrix.from_Matrix(sp.Matrix(sym)).convert_to(sp.GF(23)).rank() == 15
    print("B compressed symmetric rank 15, mod 23")
    classes = [row["class"] for row in TABLE]
    means = [sp.Matrix(a[np.array(classes) == key].sum(0))/classes.count(key)
             for key in ("L5", "L8", "LP", "R5", "R8", "RP")]
    # Integer basis for the eleven score coordinates; Y multiplies e5(e1-e2)^T.
    ep, em, vp, vm = I[0]+I[1], I[0]-I[1], I[5]+I[6], I[5]-I[6]
    basis2 = [2*np.diag(row) for row in [I[2]+I[3], I[7]]]
    basis2 += [np.outer(vm, vm), 2*np.outer(I[4], em), 2*np.outer(I[4], I[4])]
    basis2 += [np.outer(x, y) for x in (ep, em, vp) for y in (ep, vp)]
    # Six rows of the linear map from class masses to field coordinates.
    field2 = np.array([[0,0,0,1,2,2,0,0,0, 2,0], [0,2,0,1,0,2,0,0,0,-2,0],
                       [0,0,2,1,0,2,2,0,0, 0,0], [1,0,0,0,2,0,0,0,0, 0,0],
                       [1,2,0,0,0,0,0,0,0, 0,0], [1,0,2,0,0,0,0,0,2, 0,0]])
    for mean, coef in zip(means, field2):
        assert 4*mean == sp.Matrix(np.einsum("i,ijk->jk", coef, basis2))
    for key in set(classes):
        scores = np.einsum("nij,kij->nk", a[np.array(classes) == key], basis2)
        assert (scores == scores[0]).all()
    print("B six class fields and constant margins on the 11-dimensional subspace: exact")
    k = sp.sqrt(6)/3
    r = sp.Rational(1, 6)
    p = (k-r)/2
    weights = [p, p, r, k-p, 1-p, 1-r]
    assert all(w > 0 for w in weights)
    dual = sum((b*w for b, w in zip(means, weights)), sp.zeros(8))
    assert sp.simplify((dual.T*sp.Matrix(n3)).trace()/3 - 2*sum(weights)) == 0
    eig = (dual.T*dual).eigenvals()
    assert eig == {1: 5, 0: 1, sp.Rational(5, 6): 1, sp.Rational(5, 9): 1}
    print("B selected dual squared singular values", eig)
    # The slow block has left direction (1,1,0), right direction (k,1).
    l = sp.Matrix.hstack(*(sp.Matrix(v)/sp.sqrt(2) for v in (I[0]+I[1], I[0]-I[1], I[5]+I[6])))
    block = l.T*dual*l[:, [0, 2]]
    assert sp.simplify(block-sp.Matrix([[k, r], [0, 1-r], [0, 0]])) == sp.zeros(3, 2)
    assert sp.simplify(block*sp.Matrix([k, 1])) == sp.Matrix([1-r, 1-r, 0])
    # Integer sign proxy on the tie columns: only the e1 (e6+e7)^T term survives.
    tie = sign(n3) == 0
    slow = sign(np.outer(I[0], I[5]+I[6]))
    assert (slow[tie] != 0).all() and tie.sum() == 256
    assert ((sign(n3)<0) & (sign(d3)<0)).sum() == 128
    direct = sign(d3) < 0
    joint = (sign(n3) < 0) | (tie & (slow < 0))
    assert not (sign(d3) == 0).any() and not (direct & ~joint).any()
    for key, flags in [("wrong_D", direct), ("neg_N", sign(n3) < 0), ("ties_N", tie),
                       ("wrong_J_late", joint)]:
        labels = [" ".join(map(str, np.flatnonzero(row)+1)) for row in flags]
        assert labels == [row[key] for row in TABLE]
        print("B", key, flags.sum(), flags.sum(0))
    assert (joint & ~direct).sum() == 128
    flip = np.arange(256)[:, None] ^ np.array([240]*4+[15]*4)
    assert np.array_equal(S[flip[:, 0]], S*T.diagonal())
    for flags in (joint, direct):
        assert not np.any(flags & flags[flip, np.arange(8)])
    # Restricted optimum. 2W represents twice the symmetric displacement per unit t.
    u, v = I[0]-I[1], I[5]+I[6]
    w2 = 2*T-np.outer(u, u)+np.outer(v, v)
    assert np.all((a*w2).sum((1, 2)) == 0)
    # -1/5 < t* = 2sqrt(2)-3 < -1/6. Check the two endpoints by integers.
    for denominator in (5, 6):
        vals = sign(2*denominator*d3-3*w2)
        assert not (vals == 0).any() and np.array_equal(vals < 0, direct)
    diff = n3-d3
    assert np.any((a*(diff+diff.T)).sum((1, 2))) and np.any((a*(diff-diff.T)).sum((1, 2)))
    print("B restricted symmetric minimizer: 256 errors, 0 new; mixed kernel dimensions", 64-46-3-1)


if __name__ == "__main__":
    laws = dict(designs())
    moments(laws)
    design_b(laws["B"])
