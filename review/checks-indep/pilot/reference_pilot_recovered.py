import os
for name in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[name] = "1"

from itertools import product
import numpy as np

D, EPS = 32, 1e-10
Z = np.array(list(product((-0.5, 0.5), repeat=8)))
ids = np.arange(len(Z))
queries = np.repeat(ids, 8)
bits = np.tile(np.arange(8), len(Z))
negatives = queries ^ (1 << (7 - bits))
test_q = Z[queries]
du = test_q - Z[negatives]
changed_a = bits < 4


def pilot(seed, h):
    rng = np.random.default_rng(seed)
    E = np.linalg.qr(rng.standard_normal((D, 8)), mode="reduced")[0]
    assert np.allclose(E.T @ E, np.eye(8), atol=EPS, rtol=EPS)
    train_neg = []
    for i in ids:
        eligible = np.flatnonzero((ids // 16 != i // 16) & (ids % 16 != i % 16))
        assert len(eligible) == 225
        train_neg.append(rng.choice(eligible))
    # Each row is vec(z_query (z_positive - z_negative)^T).
    V = np.einsum("ni,nj->nij", Z, Z - Z[train_neg]).reshape(len(Z), 64).copy()
    W = rng.standard_normal((2, h, D)) / np.sqrt(D)
    first, second = np.zeros_like(W), np.zeros_like(W)
    for t in range(1, 401):
        Q, K = W @ E
        G = Q.T @ K / np.sqrt(h)
        margin = V @ G.ravel()
        deriv = -1.0 / (1.0 + np.exp(margin))
        grad_G = (deriv @ V).reshape(8, 8) / len(Z)
        scaled = grad_G / np.sqrt(h)
        grad = np.stack((K @ scaled.T, Q @ scaled)) @ E.T
        first = 0.9 * first + 0.1 * grad
        second = 0.999 * second + 0.001 * grad**2
        W -= 0.01 * first / (1 - 0.9**t) / (np.sqrt(second / (1 - 0.999**t)) + 1e-8)

    Q, K = W @ E
    G = Q.T @ K / np.sqrt(h)
    decode_error = 0.0
    for P in (Q, K):
        sv = np.linalg.svd(P, compute_uv=False)
        assert sv[-1] > EPS * sv[0]
        z_hat = Z @ P.T @ np.linalg.pinv(P, rcond=EPS).T
        decode_error = max(decode_error, np.max(np.abs(z_hat - Z)))
    assert decode_error < EPS
    assert np.all(V @ G.ravel() > EPS)

    def margins(matrix):
        return ((test_q @ matrix) * du).sum(axis=1)

    def check(left, right):
        np.testing.assert_allclose(left, right, rtol=EPS, atol=EPS)

    original = margins(G)
    direct = ((test_q @ Q.T) * (du @ K.T)).sum(axis=1) / np.sqrt(h)
    check(original, direct)
    no_ba, no_ab, both = G.copy(), G.copy(), G.copy()
    no_ba[4:, :4] = 0
    no_ab[:4, 4:] = 0
    both[4:, :4] = both[:4, 4:] = 0
    ba, ab, edited = map(margins, (no_ba, no_ab, both))
    check(ba[~changed_a], original[~changed_a])
    check(ab[changed_a], original[changed_a])
    check(edited, np.where(changed_a, ba, ab))
    check(edited + margins(G - both), original)
    for matrix in (no_ba, no_ab, both):
        K_edit = W[1] - np.sqrt(h) * np.linalg.pinv(Q, rcond=EPS).T @ (G - matrix) @ E.T
        check(Q.T @ (K_edit @ E) / np.sqrt(h), matrix)

    rescue = (original < -EPS) & (edited > EPS)
    harm = (original > EPS) & (edited < -EPS)
    tie = (np.abs(original) <= EPS) | (np.abs(edited) <= EPS)
    return (int((original < -EPS).sum()), int((edited < -EPS).sum()),
            int(rescue.sum()), int(harm.sum()), int(tie.sum()))


if __name__ == "__main__":
    print("H,seed,before,after,rescued,harmed,any_tie")
    for width in (16, 32):
        rows = []
        for seed in range(100, 132):
            row = pilot(seed, width)
            rows.append(row)
            print(width, seed, *row, sep=",")
        counts = np.array(rows)
        print(f"# H={width}, runs_with_errors={(counts[:, 0] > 0).sum()}, "
              f"totals={counts.sum(axis=0).tolist()}")
