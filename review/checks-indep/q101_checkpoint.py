"""Certify joint decisions at first matched-progress crossings for the Q101 pilot.

Use the same k=1 proposals as q101_enclose.py. Supply the static warm-start
directory with --warm if it differs from the proposal directory.
    python -IB q101_checkpoint.py /tmp/q101/warm --ks 1 > out/q101_checkpoint_pilot.csv
"""
from pathlib import Path
import argparse
from multiprocessing import Pool
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
import q101_proxy as proxy
import q101_enclose as vf
from q101_enclose import A, Mat, Poly, frob, np, FREQ
from q101_face import lower
from q101_path import jobs, options

CHECKPOINTS = [1, 2, 3, 4, 5, 6, 8, 16, 32, 64, 128]


def limit_set(args, seed, k):
    with np.load(args.warm / f'{seed}.npz') as inputs:
        warm = inputs[f'{k}N']
    C = np.int64(2 * vf.sample(seed, k, True))
    G = proxy.nuclear(C, warm)
    scores = [m * int(i) for m, i in zip((proxy.SIGNS * G).entries(), proxy.cert.S.ravel())]
    lim = np.array([t < 0 for t in scores])
    signs = (int(lim.sum()), sum(t.contains(0) for t in scores))
    if proxy.cert.check(C, warm, True)[:2] != signs:
        raise ArithmeticError('limit signs')
    return lim


def crossing(delta, P, target):
    # Upper/lower bounds apply on the entire step, including all possible roots.
    U, V = [[Mat(c[:, s:s + 8].tolist()) for c in P] for s in (0, 8)]
    G = vf.jet_mul([X.transpose() for X in U], V)
    alpha = Poly([x.trace() / 8 for x in G])
    size = (sum(frob(x) for x in U)**2 + sum(frob(x) for x in V)**2).sqrt()
    err = delta * (size + delta / 2)
    da = err / A(8).sqrt()
    if alpha[0] + vf.norm(alpha.coeffs()[1:]) + da < target:
        return
    slope = alpha[1] - vf.norm(alpha.derivative().coeffs()[1:])
    if not (slope > 0 and alpha(1) - da > target):
        raise ArithmeticError(('ambiguous step', target))
    center = A(0)
    for _ in range(5):
        center = (center - (alpha(center) - target) / alpha.derivative()(center)).mid()
    if not abs(center) <= 1:
        raise ArithmeticError(('root estimate outside segment', target))
    radius = (abs(alpha(center) - target) + da) / slope
    x = A(center, radius.upper())
    value = G[-1]
    for coeff in G[-2::-1]:
        value = value * x + coeff
    margins = [m * int(s) for m, s in zip((proxy.SIGNS * value).entries(), proxy.cert.S.ravel())]
    gap = min(abs(m).lower() for m in margins) - A(8).sqrt() * err
    if not gap > 0:
        raise ArithmeticError(('indeterminate test', target, gap))
    return np.array([m < 0 for m in margins]), lower(gap)


def validate(job):
    args, seed, k = job
    _, left, delta, X, J, path = vf.problem(args, seed, k)
    lim = limit_set(args, seed, k)
    result = []
    initial = (left[0].transpose() * left[1]).trace() / 8
    if not initial + delta * (sum(frob(x) for x in left) + delta) < CHECKPOINTS[0]:
        raise ArithmeticError('initial trace')
    for j, p in enumerate(path):
        _, left, delta, _ = vf.step_bound(X, J, p, j / FREQ, FREQ, left, delta)
        if not delta < A(1) / 100:
            raise ArithmeticError(('tube', seed, k, j))
        while len(result) < len(CHECKPOINTS):
            target = CHECKPOINTS[len(result)]
            try:
                decision = crossing(delta, p, target)
            except ArithmeticError as ex:
                raise ArithmeticError((seed, k, j, ex)) from ex
            if decision is None:
                break
            negative, gap = decision
            result.append((seed, k, args.variant, target, int(negative.sum()),
                           int((negative & lim).sum()), int(lim.sum()), gap))
        if len(result) == len(CHECKPOINTS):
            return result
    raise ArithmeticError(('trajectory incomplete', seed, k))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--warm', type=Path)
    args = options(parser, default_ks=(1,))
    args.warm = args.warm or args.directory
    print('seed,k,variant,alpha,errors,shared,limit,abs_doubled_gap_lower', flush=True)
    with Pool(args.jobs) as pool:
        for group in pool.imap(validate, jobs(args)):
            for result in group:
                print(*result, sep=',', flush=True)
