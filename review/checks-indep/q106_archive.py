"""Rebuild Mac's stratified samples and certify the hard projection and static tests.

Run from review/checks-indep in a clone containing ba755de:
python -IB q106_archive.py > out/q106_archive.txt
"""
import csv
from collections import Counter
from itertools import product
import json
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import np, solve
import q101_certify as cert
import q101_sampling as hull
from scipy.optimize import nnls

SOURCE = "ba755de48e218fb4ecb983cfb6cec27ab2a59570"
I = np.eye(8, dtype=int)
T = np.diag([1]*4 + [-1]*4)
S = np.array(list(product((-1, 1), repeat=8)))
keys = np.arange(256)
diff = keys[:, None] ^ keys
eligible = np.where((diff >= 16) & ((diff % 16) != 0))[1].reshape(256, 225)


def archive(name):
    path = SOURCE + ":review/checks-indep/out/q101_" + name + ".jsonl"
    raw = subprocess.check_output(["git", "show", path])
    return map(json.loads, raw.splitlines())


def sample(seed, k):
    """Integer 2X in lexicographic sign order. Only the first key is shared."""
    rng = np.random.default_rng(seed)
    rng.standard_normal((32, 8))  # encoder
    first = rng.integers(225, size=256)
    idx = np.empty((256, k), dtype=int)
    idx[:, 0] = first
    if k > 1:
        rng = np.random.default_rng([seed, k])
        for i, a in enumerate(first):
            extra = rng.choice(224, size=k-1, replace=False)
            idx[i, 1:] = extra + (extra >= a)
    neg = eligible[keys[:, None], idx]
    mask = (S[:, None] != S[neg]) * S[:, None]
    return (S[:, None, :, None] * mask[:, :, None, :]).reshape(-1, 64)


def classify(hard):
    """Prove separation, interior, or membership with a supporting plane."""
    A = hull.from_X(hard / 2)
    state = hull._certificate(A, True)
    if state == "projected":
        d = hull.propose(A).eqlin.marginals[1:]
        w = np.rint(2 * d / max(abs(d))).astype(np.int64)
        score = A[1:].T @ w
        assert score.min() < 0 and score.max() == 0
        assert hull.rank_mod(A, 107) == 63
    return state


def depth():
    """Hamiltonian cycle with one negative sign. Flip one edge per query."""
    cycle = np.array([0, 4, 1, 5, 2, 6, 3, 7])
    a, b = cycle, np.roll(cycle, -1)
    parity = S[:, a] * S[:, b]
    target = np.ones((8, 8), dtype=int) - 2*I
    target[:, 0] *= -1
    queries = S[[np.flatnonzero((parity == p).all(1))[0] for p in target]]
    assert np.array_equal(((I[a] + I[b]) * queries) @ queries.T, 2*I)

    # Count the closed halfspace for D = diag(3,-1,-1,-1,0,...)+4 E_31.
    plane = np.diag([3, -1, -1, -1, 0, 0, 0, 0])
    plane[2, 0] = 4
    scores = ((S @ plane) * S) @ (I[:4, None] + I[None, 4:]).reshape(16, 8).T
    assert np.array_equal(np.unique(scores), [-1, 7])
    assert np.array_equal((scores >= 0).sum(1), 4*(S[:, 2] == S[:, 0]))
    print("frame queries", ["".join("+" if s > 0 else "-" for s in q) for q in queries])
    print("closed halfspace", (scores >= 0).sum(), "/", scores.size)


def projection(hard, C):
    """The NNLS support is a proposal. Certify primal and dual by integer KKT."""
    weights = nnls(hard.T, I.ravel(), maxiter=50*len(hard))[0]
    W = hard[weights > 1e-10]
    x, d = cert.integer_solve(W @ W.T, np.full(len(W), 2))
    q = W.T @ x
    assert x.min() > 0 and (W @ q == 2*d).all() and min(hard @ q) >= 2*d
    score = C @ q
    low = min(score)
    degrees = C[:, ::9].sum(1)
    t = max(((2*d - m) / (int(n)*d - m) for n, m in zip(degrees, score) if m < 2*d), default=0.)
    return np.array(q / d, dtype=float).reshape(8, 8), low / (2*d), low >= 2*d, t


def exact_counts(C, nuc):
    g, w = solve(C/2, nuc)
    ix = np.flatnonzero((C @ g - 2 < 2e-5) | (w > 1e-7))
    e, t, status = cert.check(C, np.r_[g, ix, w[ix]], nuc)
    assert status == "unique", status
    return e, t


def check_static(C, state, rec, pilot):
    seed, k = rec["seed"], rec["k"]
    counts = {}
    for label in ("F", "N"):
        g = np.array(rec["G_" + label])
        assert np.min(C @ g.ravel()) >= 2 - 4e-9
        s = S * (S @ g) / 2
        # Rounding of eight entries can change one score by at most 2e-10.
        err, near = int((s < -3e-10).sum()), int((abs(s) <= 3e-10).sum())
        if state != "separated":
            e, t = 0, 1024 if label == "N" else 0
        elif (seed, k) in pilot:
            p = pilot[seed, k]
            e, t = int(p[label+"_errors"]), int(p[label+"_ties_max"])
        else:
            e, t = exact_counts(C, label == "N")
        assert err == rec[label]["errors"] == e, (seed, k, label, err, e)
        assert near == (t if t < 1024 else 0), (seed, k, label, near, t)
        counts.update({label+"_err": e, label+"_near": near, label+"_ties_max": t})
    return counts


def audit(rec, pilot):
    seed, k = rec["seed"], rec["k"]
    C = sample(seed, k)
    rows = C[C[:, ::9].sum(1) == 2]
    hard = np.unique(rows, axis=0)
    assert (len(C), len(rows), len(hard)) == (rec["n_rows"], rec["N2"], rec["N2_distinct"])
    state = classify(hard)
    if state == "projected":
        if seed == 112:
            score = hard[:, 16] - hard[:, 24] - hard[:, 32] + hard[:, 40]
        elif seed == 130:
            score = -hard[:, 3] - hard[:, 11]
        print("supporting plane", k, seed, dict(Counter(score.tolist())))
    outside = state == "separated"
    assert rec["cone"] == (not outside) and (rec["relint_t"] > 1e-9) == (state == "full")
    assert rec["nuc_unique"] == outside
    Q, low, feasible, t = projection(hard, C) if outside else (I, 1., True, 0.)
    dK = np.linalg.norm(I-Q)
    F, N = [np.array(rec["G_"+j]) for j in "FN"]
    shift = np.linalg.norm(F-Q)
    assert rec["PK_feasible"] == feasible and abs(rec["PK_min_margin"] - low) < 1e-8
    assert abs(rec["dist_I_K"] - dK) < 1e-8 and abs(rec["dist_GF_PK"] - shift) < 1e-8
    counts = check_static(C, state, rec, pilot)
    c, b = np.trace(N)/8, (T*N).sum()/8
    dW = np.linalg.norm(N-c*I-b*T)
    dL = np.linalg.norm(N-I-np.clip(b, -1, 1)*T)
    margin = N.diagonal() - (abs(N)*(1-I)).sum(0)
    assert shift <= t*dK + 1e-8 and dL >= (1-t*t)*dK/2 - 1e-8
    assert dW >= np.linalg.norm(Q)*(1-t*t)*dK/(np.sqrt(8)+np.sqrt(8-(1-t*t)*dK**2)) - 1e-8
    assert abs(margin.min() - np.min(S * (S @ N))) < 1e-12
    return dict(k=k, seed=seed, hard=len(rows), distinct=len(hard), hull=state, dK=dK,
                min_PK=low, feasible=int(feasible), correction=shift, upper=t*dK,
                c=c, b=b, dI=np.linalg.norm(N-I), dL=dL, dW=dW,
                worst_r=margin.min(), **counts)


def transition(records):
    data = {r["k"]: r for r in archive("cone") if r["part"] == "cone_pilot"}
    hit = {}
    for k in (7, 8):
        trials = [r["hull"] for r in records if r["k"] == k]
        for seed in range(132, 300):
            C = sample(seed, k)
            trials.append(classify(np.unique(C[C[:, ::9].sum(1) == 2], axis=0)))
        total = Counter(trials)
        hit[k] = total["full"]
        assert hit[k] == round(data[k]["p_cone"] * 200)
        print(k, "seeds 100..299", dict(total))
    print("strict 50% interpolation", 7 + (100-hit[7])/(hit[8]-hit[7]))


def main():
    depth()
    with open("out/q101_pilot.csv") as f:
        pilot = {(int(r["seed"]), int(r["k"])): r for r in csv.DictReader(f)}
    records = [audit(r, pilot) for suffix in ("1-6", "7-16") for r in archive("solve_k"+suffix)]
    with open("out/q106_archive.csv", "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)
    print(SOURCE, len(records), "records")
    print("k C0 C1 C2 feasible F_err F_ties N_err N_near N_ties_max | outside medians dK dI dL dW |b| worst_r")
    for k in sorted({r["k"] for r in records}):
        rows = [r for r in records if r["k"] == k]
        out = [r for r in rows if r["hull"] == "separated"]
        med = [np.median([abs(r[col]) if col == "b" else r[col] for r in out])
               for col in ("dK", "dI", "dL", "dW", "b", "worst_r")] if out else []
        c1 = sum(r["hull"] in ("full", "projected") for r in rows)
        print(k, len(rows)-len(out), c1, sum(r["hull"]=="full" for r in rows),
              *(sum(r[col] for r in rows) for col in ("feasible","F_err","F_ties_max","N_err","N_near","N_ties_max")),
              "|", *(f"{v:.5f}" for v in med))
    print("failed projections", sum(1-r["feasible"] for r in records))
    print("boundary", [(r["k"], r["seed"]) for r in records if r["hull"] == "projected"])
    transition(records)


if __name__ == "__main__":
    main()
