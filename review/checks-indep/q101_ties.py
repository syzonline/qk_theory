"""Sign of the subleading margin for both pilot nuclear solutions with ties.

From review/checks-indep:
    python -IB q101_ties.py /tmp/q101/warm > out/q101_ties.csv
See ../q101/gap.md §5. Indices are zero based. Duplicated constraints
are combined for the KKT multipliers and split for the logistic weights.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_certify as cert
from q101_gap import enclosed_solution, UNIT
import numpy as np


def decimal(n, d, upper=False):
    a = -((-n*UNIT)//d) if upper else n*UNIT//d
    return f"{a//UNIT}.{a%UNIT:012d}"


def check(seed, k, warm, i, j):
    C = np.int64(2 * cert.sample(seed, k, True))
    active, rows, use, x, P, Q, t = enclosed_solution(C, warm)
    r, D = len(rows), cert.D
    cert.need(len(use) == r and cert.positive_definite(rows @ rows.T), "independent rows")
    cert.need(int(x.min()) > t, "positive dual")
    G = Q @ P  # Integer numerator with denominator D**2.
    u = 8*t*(r*int(abs(P).max()) + int(abs(Q).max()) + r*t)
    slack = min(C[~active] @ G.ravel()) - 2*D**2 - 64*u
    cert.need(slack > 0, "strict inactivity")
    test = cert.S * (cert.S @ G)
    uncertain = np.argwhere(abs(test) <= 8*u)
    cert.need(len(uncertain) == 2, "number of ties")
    for q, b in uncertain:
        T = np.outer(cert.S[q] * cert.S[q, b], cert.I[b])
        cert.need(np.array_equal(T.ravel(), rows[i] - rows[j]), "test row identity")

    loc = [np.flatnonzero(np.all(C == rows[l], axis=1)) for l in (i, j)]
    ni, nj = map(len, loc)
    a, b = int(x[i]), int(x[j])
    cert.need((b-t)*ni > (a+t)*nj, "positive limiting margin")
    return (seed, k, int(active.sum()), r, decimal(slack, 2*D**2),
            decimal(2*(int(x.min())-t), D),
            *(int(v) for v in uncertain.ravel()), i, j, loc[0][0], loc[1][0], ni, nj,
            decimal(2*(a-t), D), decimal(2*(a+t), D, True),
            decimal(2*(b-t), D), decimal(2*(b+t), D, True),
            decimal((b-t)*ni, (a+t)*nj), decimal((b+t)*ni, (a-t)*nj, True))


if __name__ == "__main__":
    print("seed,k,active_count,distinct_active_count,min_inactive_slack_lower,"
          "min_dual_lower,q1,bit1,q2,bit2,i,j,first_row_i,first_row_j,"
          "multiplicity_i,multiplicity_j,lambda_i_lower,lambda_i_upper,"
          "lambda_j_lower,lambda_j_upper,ratio_lower,ratio_upper")
    for seed, k, i, j in ((124, 1, 40, 14), (116, 2, 52, 51)):
        with np.load(Path(sys.argv[1]) / f"{seed}.npz") as init:
            print(*check(seed, k, init[f"{k}N"], i, j), sep=",")
