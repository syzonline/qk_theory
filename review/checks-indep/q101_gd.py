"""Interval certificates for the original k=1 fixed-step pilot gradients.

From review/checks-indep:
    python -IB q101_gd.py --jobs 2 > out/q101_gd.csv
See ../q101/gd.md. Every comparison for accepting a trajectory is by Arb.
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_gap import np, arb, arb_mat, ctx, strict_pd, midpoint, cert, decimal_bound
from q101_limits import sample
import argparse
from multiprocessing import Pool
import csv

OUT = Path(__file__).resolve().parent / "out"
HEADER = "seed,eta,steps,radius_upper,loss_upper,step_size_bound,lambda_over_eta_loss,trace_bound,direct_hessian_upper"
ZERO = arb(0)
I16 = arb_mat(np.eye(16, dtype=int).tolist())


def frob(A):
    return sum((x*x for x in A.entries()), ZERO).upper().sqrt().upper()


def direct_bound(C):
    # X = C/2. Upper bound on the Frobenius norm of the direct Hessian.
    A = C.T @ C
    return arb(int(np.sum(A*A))).sqrt().upper()/(16*len(C))


def inertia(U, V, radius, size, rate, loss):
    delta = U*U.transpose()-V*V.transpose()
    margin = (2*size+radius)*radius
    # Certify strict positivity on an eight-dimensional trial subspace.
    best = None
    for side in (delta, -delta):
        eig, basis = np.linalg.eigh(midpoint(side))
        if eig[8] <= 0:
            continue
        Q = arb_mat(basis[:, 8:].tolist())
        lam = arb(float(eig[8])*0.99)
        if strict_pd(Q.transpose()*(side-I16*lam)*Q):
            low = (lam-margin).lower()
            if best is None or low > best:
                best = low
    return best/(rate*loss) if best is not None else ZERO


def verify(args):
    seed, step = args
    ctx.prec = 88
    rate = arb(step)
    with np.load(OUT/"q101_inputs.npz") as stored:
        W = stored["pilot"][seed-100]
        C = stored["C1"][seed-100].astype(np.int64)
    cert.need(np.array_equal(C, 2*sample(seed, 1, True)), "pilot features")
    U, V = [arb_mat(v.tolist()) for v in np.hsplit(W, 2)]
    radius = arb(1)/10**9
    N = len(C)
    direct = direct_bound(C)
    cert.need(2*direct < 1, "direct descent")
    X = arb_mat(C.tolist())/2
    Xt = X.transpose()
    # Squared parameter-gradient lengths for all distinct training examples.
    R = C.reshape(-1, 8, 8)
    A = R@R.transpose(0, 2, 1)
    B = R.transpose(0, 2, 1)@R
    D = arb_mat(np.column_stack([A.reshape(N,64), B.reshape(N,64)]).tolist())/4
    max_trace = ZERO
    for n in range(10001):
        size = (frob(U)**2+frob(V)**2).sqrt().upper()
        shift = 4*(size+radius/2)*radius
        factor = shift.exp().upper()
        G = U.transpose()*V
        scores = X*arb_mat(64, 1, G.entries())
        e = [(-m).exp() for m in scores.entries()]
        if n and n % 250 == 0:
            loss = (factor*sum(e, ZERO)/N).upper()
            bound = (16*rate*loss*(1+(size+radius)**2/2)).upper()
            if 4096*loss < 1 and 5*bound < 1:
                ratio = inertia(U, V, radius, size, rate, loss)
                if ratio > 2:
                    return (seed, step, n, decimal_bound(radius, True), decimal_bound(loss, True),
                            decimal_bound(bound, True), decimal_bound(ratio), decimal_bound(max_trace, True),
                            decimal_bound(direct, True))
        w = [v/(1+v) for v in e]
        mean = (sum(w, ZERO)/N).upper()
        trace = rate*factor*mean*16*(size+radius)**2
        if not trace < 2:
            grams = (U.transpose()*U).entries()+(V.transpose()*V).entries()
            lengths = (D*arb_mat(128, 1, grams)).entries()
            # ||W J_i||^2 <= length_i + 32 (size+radius/2) radius.
            pad = 32*(size+radius/2)*radius
            tr = sum((wi*(1-wi)*(li+pad) for wi,li in zip(w,lengths)), ZERO)
            trace = rate*factor*tr/N
        cert.need(trace < 2, f"Jacobian trace at {seed}, step {step}, n {n}")
        max_trace = max(max_trace, trace.upper())
        F = arb_mat(8, 8, (Xt*arb_mat(N,1,w)).entries())/N
        growth = 1+rate*(frob(F)+4*mean*(factor-1))
        Un = U + (V*F.transpose())*rate
        Vn = V + (U*F)*rate
        U,V = Un.mid(), Vn.mid()
        radius = (growth*radius + frob(Un-U)+frob(Vn-V)).upper()
    raise ArithmeticError((seed, step, "late certificate unresolved"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--seeds", type=int, nargs="+", default=range(100,132))
    args = parser.parse_args()
    print(HEADER,flush=True)
    with Pool(args.jobs) as pool:
        wr = csv.writer(sys.stdout, lineterminator="\n")
        for row in pool.imap(verify, ((s,t) for s in args.seeds for t in (1.,.5))):
            wr.writerow(row)
            sys.stdout.flush()
