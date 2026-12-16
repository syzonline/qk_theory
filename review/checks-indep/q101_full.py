"""Q101 holdout for the full hard-row hull, k=9, seeds 40000 through 48191.

From review/checks-indep:
    /usr/bin/python3 -IB q101_full.py > out/q101_full.txt
    /usr/bin/python3 -IB q101_full.py --summary-only
"""

import argparse
from collections import Counter
import csv
from fractions import Fraction
from multiprocessing import Pool
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import nested
from q101_sampling import from_X, _certificate
from q101_statistics import BASE, SCALE, interval

SEEDS = range(40000, 48192)
K = 9
TAIL = Fraction(1, 10000)
TABLE = BASE / "q101_full.csv"


def trial(seed):
    data = nested(seed, K)
    try:
        A = from_X(data)
        assert A.shape[0] == 63  # constant row and 62 independent coordinates in W
        status = _certificate(A, True)
    except Exception as exc:
        # The plan assigns any failed certificate to the conservative failure count.
        status = "error-" + type(exc).__name__
    return seed, status


def run():
    with TABLE.open("w", newline="") as out, Pool(3) as pool:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(("seed", "status"))
        writer.writerows(pool.imap(trial, SEEDS, chunksize=4))


def summarize():
    with TABLE.open() as data:
        rows = list(csv.DictReader(data))
    assert [int(row["seed"]) for row in rows] == list(SEEDS)
    counts = Counter(row["status"] for row in rows)
    failures = len(rows) - counts["full"]
    # Use only the upper endpoint. interval verifies the rounded tail by integers.
    upper = interval(len(rows), failures, TAIL)[1]
    print("Full 62-dimensional hard-row hull, k=9, one fixed holdout.")
    print(f"Seeds {SEEDS.start}..{SEEDS.stop-1}, n={len(rows)}")
    for status, count in sorted(counts.items()):
        print(status, count)
    print(f"Conservative failures {failures}/{len(rows)} = {failures/len(rows):.9f}")
    print(f"One-sided CP, alpha={TAIL}, outward-rounded and integer-verified")
    print(f"Failure probability <= {upper/SCALE:.6f}")
    print(f"Interior probability >= {(SCALE-upper)/SCALE:.6f}")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Integer hull and binomial checks require assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--summary-only", action="store_true")
    args = parser.parse_args()
    if not args.summary_only:
        run()
    summarize()
