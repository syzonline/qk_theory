"""Upper risk for direct training and lower risk for joint training, k=5..8.

See ../q101/mean.md for the design. The sample command writes the 8 independent
strata to stdout. The report command needs only the three archived CSV files.
    g++ -O3 -std=c++17 -mavx2 q101_screen.cpp -o /tmp/q101_screen
    python3 -IB q101_mean.py sample /tmp/q101_screen --jobs 3 > out/q101_screen.csv
    python3 -IB q101_mean.py report > out/q101_mean.txt
"""
import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import csv
from fractions import Fraction as Q
from math import ceil, comb, expm1, floor, fsum, log, log1p, prod
from pathlib import Path
import subprocess
import sys

OUT = Path(__file__).resolve().parent / "out"
BLOCK = 8192
SIZES = {5: (16, 18), 6: (18, 20), 7: (21, 24), 8: (21, 25)}
RANGES = ((1, 8), (9, 512))
HEADER = "k,x_lo,x_hi,block,seed,draws,hard_pass,fallback_pass,unresolved,positive"
PROB = 10**12
MEAN = 10**9


def strata():
    for k, sizes in SIZES.items():
        for (lo, hi), p in zip(RANGES, sizes):
            yield k, lo, hi, 2**p // BLOCK


def sample(exe, jobs):
    def run(args):
        return subprocess.check_output([str(exe.resolve()), *map(str, args)], text=True)
    chunks = [(k, lo, hi, b, min(8, m-b)) for k, lo, hi, m in strata()
              for b in range(0, m, 8)]
    print(HEADER, flush=True)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i, part in enumerate(pool.map(run, chunks), 1):
            print(part, end="", flush=True)
            if i % 64 == 0 or i == len(chunks):
                print(f"{i}/{len(chunks)} batches", file=sys.stderr, flush=True)


def screens():
    counts = {}
    with (OUT / "q101_screen.csv").open() as f:
        stream = csv.reader(f)
        assert next(stream) == HEADER.split(",")
        for k, lo, hi, blocks in strata():
            a = b = c = d = 0
            for index in range(blocks):
                row = list(map(int, next(stream)))
                seed = 0x5101000000000000 + ((((k-1)*512+lo-1)*512+hi-1) << 32) + index
                assert row[:6] == [k, lo, hi, index, seed, BLOCK]
                hard, extra, unresolved, positive = row[6:]
                assert min(row[6:]) >= 0 and sum(row[6:]) == BLOCK
                a += hard
                b += extra
                c += unresolved
                d += positive
            counts[k, lo] = (blocks * BLOCK, a, b, c, d)
        assert next(stream, None) is None
    return counts


def div_up(a, b):
    return (a+b-1) // b


def pow_up(a, b, n, scale):
    """An integer upper bound for scale*(a/b)^n, rounded up at every product."""
    x = div_up(a*scale, b)
    y = scale
    while n:
        if n & 1:
            y = div_up(y*x, scale)
        x = div_up(x*x, scale)
        n >>= 1
    return y


def cp_upper(n, r):
    """Round a proposed Clopper-Pearson endpoint out and prove its binomial tail."""
    from scipy.stats import beta
    if r == n:
        return Q(1)
    p = ceil(PROB * beta.isf(1/500, r+1, n-r))
    if p >= PROB:
        return Q(1)
    # First term can be tiny when r is large. Keep 4*r extra fractional bits.
    s = 1 << (256 + 4*r)
    term = total = pow_up(PROB-p, PROB, n, s)
    for j in range(r):
        term = div_up(term*(n-j)*p, (j+1)*(PROB-p))
        total += term
    assert 500*total <= s
    return Q(p, PROB)


def zero_column(k):
    """Upper bound on P(a specified column vanishes), paired.md §4.1."""
    z = Q(7*k, 9*120)
    exp_up = 1 + z + z*z/(2*(1-z))
    avg = 0
    for h in range(k+1):
        t = Q(h, 30)
        prob = Q(comb(120,h) * comb(105,k-h), comb(225,k))
        avg += prob * (1-t+t*t/2-t**3/6+t**4/24)
    return Q(ceil(PROB * (avg*exp_up)**256), PROB)


def product_lower(counts):
    """E of nonnegative count, simultaneous lower bounds for t=2^-j."""
    n = sum(counts.values())
    certified = []
    for j in range(13):
        r = 2**j
        v = (fsum(c * log1p(x/r) for x, c in counts.items()) - log(13000))/n
        a = floor(MEAN*r*expm1(v))
        if a <= 0:
            continue
        # Check 13000 * (1+a/(MEAN*r))^n <= product (1+x/r).
        s = 1 << 128
        left = 13000*pow_up(r*MEAN+a, r*MEAN, n, s)
        right = prod(Q(r+x, r)**c for x, c in counts.items() if x)
        assert left <= s*right
        certified.append((Q(a, MEAN), r))
    return max(certified, default=(Q(0), 1))


def joint():
    records = {k: Counter() for k in SIZES}
    for filename, ks in (("paired", (5,6,7)), ("holdout", (8,))):
        with (OUT / f"q101_{filename}.csv").open() as f:
            for row in csv.DictReader(f):
                k = int(row.get("k", "8"))
                if k in ks:
                    a = int(row["N_errors"])
                    assert 0 <= a <= 1792 and a%2 == 0 or a == -1 and row["N_status"] == "unknown"
                    records[k][max(0,a)] += 1
    for k, counts in records.items():
        assert sum(counts.values()) == (131072 if k == 8 else 8192)
    return records


def report():
    data = screens()
    n_draws = sum(row[0] for row in data.values())
    print("k lo hi draws hard_pass fallback_pass unresolved positive CP_upper")
    direct = {}
    for k, lo, hi, _ in strata():
        n, hard, extra, unknown, positive = data[k,lo]
        u = cp_upper(n, unknown+positive)
        print(k, lo, hi, n, hard, extra, unknown, positive, f"{float(u):.12f}")
        direct[k] = direct.get(k, Q(0)) + 2*(hi-lo+1)*u
    print("Draws", n_draws)
    # Already verified in q101_paired.py and q101_holdout.py, stringent family.
    risk = {5: Q("0.080175"), 6: Q("0.019522"), 7: Q("0.001460"), 8: Q("0.00041486")}
    print("k zero_col_upper direct_upper joint_twice_risk joint_product t "
          "gap_ppm_twice_risk gap_ppm_product")
    for k, counts in joint().items():
        lower, r = product_lower(counts)
        zero = zero_column(k)
        u = direct[k] + 1024*zero
        gaps = [floor(10**10*(z-u)/2048)/1e4 for z in (2*risk[k], lower)]
        print(k, f"{float(zero):.12f}", f"{float(u):.12f}", f"{float(2*risk[k]):.9f}",
              f"{float(lower):.9f}", f"1/{r}", *(f"{x:.4f}" for x in gaps))
    common = Q(11,2600)+Q(4,10000)+8*(Q(14,320000)+Q(1,500000))+Q(1,10000)
    fail = common + Q(1,100) + Q(1,30000) + Q(8,500) + Q(4,1000)
    print("C failure bound", fail, "coverage >=", float(1-fail))
    print("C omitting the post hoc product bounds, coverage >=", float(1-fail+Q(4,1000)))


if __name__ == "__main__":
    cmd = argparse.ArgumentParser(description=__doc__)
    sub = cmd.add_subparsers(dest="action", required=True)
    pick = sub.add_parser("sample")
    pick.add_argument("exe", type=Path)
    pick.add_argument("--jobs", type=int, default=3)
    sub.add_parser("report")
    a = cmd.parse_args()
    if a.action == "report":
        report()
    else:
        sample(a.exe, a.jobs)
