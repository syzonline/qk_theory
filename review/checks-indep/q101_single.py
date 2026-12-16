"""Conditional holdout for one Gaussian initialization. See ../q101/design.md.

python -IB q101_single.py draw --jobs 3 > out/q101_single_draws.csv
python -IB q101_single.py prove --jobs 3 > out/q101_single.csv
python -IB q101_single.py report > out/q101_single.txt
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_limits import np, sample, solve
import q101_certify as cert
import q101_statistics as stats
from multiprocessing import Pool
from fractions import Fraction
import argparse
import csv
from itertools import count

SIZES = {1: 120, 2: 32, 3: 32, 4: 32, 5: 48, 6: 32}
OUT = stats.BASE
BITS = 60
TAIL = Fraction(1, 2500)
DRAW_HEADER = 'k,seed,status,negative,ties'
FLOW_HEADER = 'k,seed,negative,q,error_upper,cost_upper,rank6_lower,status'


def start(k):
    return 50000 + 10000*(k - 1)


def proposal(seed, k):
    X = sample(seed, k, False)
    g, w = solve(X, True)
    idx = np.flatnonzero((X @ g < 1 + 1e-5) | (w > 1e-7))
    return np.int64(2*X), np.r_[g, idx, w[idx]]


def draw(k):
    accepted = 0
    rows = []
    for seed in count(start(k)):
        C, warm = proposal(seed, k)
        # A nuclear optimum can be far along the optimal segment. Test the
        # hard-row hull before attempting a unique-root proof in that case.
        same_face = False
        if k >= 5 and abs(np.trace(warm[:64].reshape(8, 8)) - 8) < 1e-4:
            same_face = cert.q101_sampling.recovery(cert.q101_sampling.from_X(C/2), True)
        if same_face:
            e, ties, status = 0, 1024, 'face'
        else:
            e, ties, status = cert.check(C, warm, True)
            if e < 0:
                if cert.q101_sampling.recovery(cert.q101_sampling.from_X(C/2), True):
                    e, ties, status = 0, 1024, 'face'
                else:
                    raise ArithmeticError((k, seed, status))
        rows.append((k, seed, status, e, ties))
        if e > 0:
            accepted += 1
            if accepted == SIZES[k]:
                return rows


def selected():
    with (OUT/'q101_single_draws.csv').open() as f:
        rows = iter(csv.DictReader(f))
        result = []
        for k, n in SIZES.items():
            size = 0
            for s in count(start(k)):
                r = next(rows)
                assert (int(r['k']), int(r['seed'])) == (k, s)
                assert r['status'] in ('unique','rank7','face')
                e = int(r['negative'])
                assert 0 <= e <= 2048 and int(r['ties']) >= 0
                if e > 0:
                    assert r['status'] != 'face'
                    result.append((k, s, e))
                    size += 1
                    if size == n:
                        break
        assert next(rows, None) is None
        return result


def gaussian(seed):
    from flint import arb
    # Normal quantile divided by sqrt(128) = erfinv(2u-1)/8.
    rng = np.random.default_rng([seed, 20261216, 101])
    grid = rng.integers(1 << BITS, size=256, dtype=np.int64)
    W, rad2 = [], arb(0)
    for z in grid:
        lo = arb((int(z) * 2 - (1 << BITS), -BITS))
        hi = lo + arb((1, 1-BITS))
        if lo == -1 or hi == 1:
            raise ArithmeticError('unbounded quantile bin')
        a, b = lo.erfinv()/8, hi.erfinv()/8
        c = float((a+b)/2)
        W.append(c)
        rad2 += (abs(a-c) + abs(b-c))**2
    return np.array(W).reshape(16, 16), rad2.sqrt().upper()


# These constants are candidate proof parameters for the fixed conditional
# sample. They do not alter training inputs, the loss, or any event definition.
SINGULAR = {50041: (2, 90), 50072: (1, 150), 50103: (5, 100)}
EXTRA = {50066: 470, 50070: 996}
LONGER = {50041: 12, 90341: 13, 101005: 13}
LIFT = {50073, 50106, 50108}


def rank_cutoff(C, warm, seed):
    import q101_gap as gap
    if seed == 90559:
        from q101_gap_shape import rank6_lower
        return rank6_lower(C, warm)
    if seed in SINGULAR:
        from q101_gap_singular import rank6_lower
        return rank6_lower(C, warm, *SINGULAR[seed])
    if seed in EXTRA:
        import q101_gap_extra as extra
        cost, F, T, p, Y, L = extra.data(C, warm)
        g = gap.arb(EXTRA[seed])/100000
        c = gap.threshold(g, p, 2, gap.arb.sqrt)
        extra.verify((F/c - T*g)*(g/2), Y, L, g, False)
        return gap.decimal_bound(cost+g)
    P, Q, p, weighted = gap.optimum(C, warm, 2e-7 if seed in {50051, 70046} else 2e-5)
    if seed in LIFT:
        # A reference metric that ignores one weak direction, Eq. (4).
        v = gap.arb_mat(np.linalg.eigh(gap.midpoint(P))[1][:, [0]].tolist())
        B = P + v*v.transpose()
        cert.need(gap.strict_pd(B-gap.IDENTITY/5), "reference metric")
        d = gap.gap_bound(*gap.forms(B, Q), weighted, gap.arb(1)/5, 1)
    else:
        d = gap.gap_bound(*gap.forms(P, Q), weighted, p, 2)
    return gap.decimal_bound(P.trace()+d)


def prove(job):
    import q101_enclose as enc
    from flint import arb, arb_mat, ctx
    k, seed, e = job
    ctx.prec = 120
    prefix = k, seed, e
    C, warm = proposal(seed, k)
    try:
        lower = rank_cutoff(C, warm, seed)
        W, error = gaussian(seed)
        if enc.low_rank_cutoff(W, error) != 6:
            return (*prefix, '-', '-', '-', lower, 'rank')
    except (cert.Unresolved, ArithmeticError, np.linalg.LinAlgError) as err:
        return (*prefix, '-', '-', '-', '-', 'static ' + str(err))
    ctx.prec = 90
    X = arb_mat(C.tolist()) / 2
    J = X.transpose()
    left = [arb_mat(t.tolist()) for t in np.hsplit(W, 2)]
    path = enc.propose(C/2, W, 11, 2e-12)
    if seed in LONGER:
        tail = enc.propose(C/2, path[-1].sum(0), LONGER[seed], 5e-10, start=11)
        path = np.concatenate((path, tail))
    for j, poly in enumerate(path):
        left, error = enc.advance(X, J, poly, j / enc.FREQ, enc.FREQ, left, error)
        q = (j+1)/enc.FREQ
        if not error < arb(1)/100:
            return (*prefix, q, '-', '-', lower, 'tube')
        if q >= 6 and (j+1) % (enc.FREQ//2) == 0:
            cost = enc.cost_bound(left, error, X, spectral=True)
            if cost and Fraction(cost) < Fraction(lower):
                return (*prefix, q, enc.upper(error), cost, lower, 'certified')
    return (*prefix, q, enc.upper(error), cost, lower, 'gap')


def report():
    trials = stats.read('trials')
    flow = stats.read('single')
    assert [(int(r['k']), int(r['seed']), int(r['negative'])) for r in flow] == selected()
    print('k n transferred N_all_lower conditional_lower joint_lower F_nonpositive direct_upper diff_lower paired_count paired_static_lower paired_lower')
    for k, n in SIZES.items():
        group = [r for r in trials if int(r['k']) == k]
        assert [int(r['seed']) for r in group] == list(range(20000, 24096))
        nonpos = sum(int(r['F_errors']) + int(r['F_ties_max']) > 0 for r in group)
        bad = sum(int(r['N_errors']) > 0 for r in group)
        a = stats.interval(4096, bad, Fraction(35, 32000))[0]
        b = stats.interval(4096, nonpos, TAIL)[1]
        good = [r for r in flow if int(r['k']) == k and r['status'] == 'certified']
        assert all(Fraction(r['cost_upper']) < Fraction(r['rank6_lower']) for r in good)
        c = stats.interval(n, len(good), TAIL)[0]
        lo = a*c//stats.SCALE
        only = sum(int(r['N_errors']) > 0 and int(r['F_errors']) == 0
                   and int(r['F_ties_max']) == 0 for r in group)
        x = stats.interval(4096, only, Fraction(1, 30000))[0]
        paired = max(0, lo-b, (c*x-(stats.SCALE-c)*b)//stats.SCALE)
        print(k, n, len(good), f'{a/1e6:.6f}', f'{c/1e6:.6f}', f'{lo/1e6:.6f}',
              nonpos, f'{b/1e6:.6f}', f'{(lo-b)/1e6:.6f}', only, f'{x/1e6:.6f}',
              f'{paired/1e6:.6f}')
    print('Primary simultaneous coverage >= 0.9502 including the static and recovery study.')
    print('Including the extra paired lower bounds: simultaneous coverage >= 0.9500.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run with assertions enabled')
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('command', choices=['draw', 'prove', 'report'])
    p.add_argument('--jobs', type=int, default=1)
    args = p.parse_args()
    if args.command == 'report':
        report()
    else:
        with Pool(args.jobs) as pool:
            if args.command == 'draw':
                print(DRAW_HEADER)
                for block in pool.imap(draw, SIZES):
                    for row in block:
                        print(*row, sep=',', flush=True)
            else:
                print(FLOW_HEADER)
                writer = csv.writer(sys.stdout, lineterminator='\n')
                for row in pool.imap(prove, selected()):
                    writer.writerow(row)
                    sys.stdout.flush()
