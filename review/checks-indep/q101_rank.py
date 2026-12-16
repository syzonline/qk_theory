"""Disprove strict rank-one separation of every pilot by finite sign implications.

Only NumPy for reading the exact integer rows and assembling discrete signs.
    python -IB q101_rank.py > out/q101_rank.txt
"""
from pathlib import Path
import numpy as np

OUT = Path(__file__).resolve().parent / 'out'
ALL = 255
VALUE = np.arange(256, dtype=np.int16)
BITS = 1 << np.arange(8, dtype=np.int16)


def read_rows(arr):
    # Normalize s up to its immaterial sign from a nonzero column of C=2X.
    rows = arr.reshape(256, 8, 8).astype(int)
    mask = np.diagonal(rows, axis1=1, axis2=2)
    s = rows[np.arange(256), :, np.argmax(mask, axis=1)]
    assert np.all(abs(s) == 1) and np.all((mask == 0) | (mask == 1))
    assert np.all(rows == s[:, :, None] * (s * mask)[:, None, :])
    xs = (s > 0) @ BITS
    ms = mask @ BITS
    assert np.all((ms & 15) > 0) and np.all((ms & 240) > 0)
    partners = [[] for _ in range(256)]
    for x, m in zip(xs.tolist(), ms.tolist()):
        partners[x].append(m)
        partners[ALL ^ x].append(m)
    assert set(map(len, partners)) == {2}
    return np.array(partners, dtype=np.int16).T


def sign_cases(masks):
    # For each orthant of v modulo simultaneous sign, order the masked vectors
    # coordinatewise. A 256-bit set indicates which query signs have an implication.
    # Compare the two masks of a target separately before taking their union.
    ids = [1 << s for s in range(256)]
    uncertain = 0
    survivors = 0
    for v in range(128):
        neg = (v ^ VALUE) & masks
        pos = masks ^ neg
        active = np.flatnonzero((neg == 0).any(axis=0)).tolist()
        # Each column of a bitset is a query. Lists indexed by bit coordinate
        # require the masked target to be positive or nonnegative, respectively.
        def packed(test):
            return int.from_bytes(np.packbits(test, bitorder='little').tobytes(), 'little')
        plus = [[packed((row & b) != 0) for b in BITS] for row in pos]
        nonneg = [[packed((row & b) == 0) for b in BITS] for row in neg]
        cache = {}

        def implied(x):
            if x in cache:
                return cache[x]
            result = 0
            for source in (0, 1):
                a, c = int(pos[source, x]), int(neg[source, x])
                for target in (0, 1):
                    valid = (1 << 256) - 1
                    for j in range(8):
                        if a & (1 << j):
                            valid &= plus[target][j]
                        elif not c & (1 << j):
                            valid &= nonneg[target][j]
                    result |= valid
            queries = []
            while result:
                y = (result & -result).bit_length() - 1
                result ^= ids[y]
                queries.append(y)
            cache[x] = queries
            return queries

        def consistent(u):
            # If u is fixed, an adjacent change towards its sign cannot
            # turn a positive query score negative.
            queue = active.copy()
            if u is not None:
                queue.append(u)
            seen = 0
            for x in queue:
                if seen & ids[x]:
                    continue
                if seen & ids[x ^ ALL]:
                    return False
                seen |= ids[x]
                queue.extend(implied(x))
                if u is not None:
                    queue.extend(x ^ b for b in (1, 2, 4, 8, 16, 32, 64, 128) if (u ^ x) & b)
            return True

        if consistent(None):
            uncertain += 1
            survivors += sum(consistent(u) for u in range(256))
    return uncertain, survivors


def main():
    with np.load(OUT/'q101_inputs.npz') as states:
        for k in (2, 4, 16):
            assert np.array_equal(states[f'C{k}'][:, ::k], states['C1'])
        for k in (1, 2, 4, 16):
            largest = 0
            for rows in states[f'C{k}']:
                x = rows.astype(np.int64).reshape(-1, 8, 8)
                # C=s a^T, with a=s*m. Verify the average s s^T and bound a a^T.
                norm2 = np.trace(x, axis1=1, axis2=2)
                assert np.all(norm2 >= 2)
                gram = x @ x.transpose(0, 2, 1)
                assert not np.any(gram % norm2[:, None, None])
                assert np.array_equal((gram // norm2[:, None, None]).sum(0),
                                      np.eye(8, dtype=int)*len(x))
                B = (x.transpose(0, 2, 1) @ x).sum(0)
                largest = max(largest, abs(B).sum(1).max())
            assert largest < 8*256*k
            print('k', k, 'maximum masked covariance row 1-norm', largest, '/', 8*256*k)
        print('seed v_orthants_needing_u unexcluded_pairs')
        totals = []
        for seed, x in enumerate(states['C1'], 100):
            pending, survived = sign_cases(read_rows(x))
            print(seed, pending, survived, flush=True)
            assert survived == 0
            totals.append(pending)
        print('Excluded via v alone:', 32*128-sum(totals), 'of', 32*128)
        print('Excluded by fixing u:', sum(totals)*256, 'of', sum(totals)*256)
        print('All first rows are retained at k=2,4,16. No strictly separating rank-one score.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    main()
