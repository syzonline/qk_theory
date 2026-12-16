"""Two refinements of a rank-six gap by constraining the normalized error matrix.

See ../q101/single.md §3.3. Run with python-flint:
    python -IB q101_gap_shape.py > out/q101_gap_shape.txt
"""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_gap import (np, arb, arb_mat, cert, ctx, optimum, forms, midpoint,
                      strict_pd, threshold, decimal_bound)


def step(P, Q, F, T, R, p, g, c, mass, lower, sep, verbose):
    H = F/c + R*(mass/g)
    # Only the trial direction of the 64-dimensional quadratic inequality
    # is proposed by eigendecomposition. The rounding is arbitrary.
    L = np.linalg.inv(np.linalg.cholesky(midpoint(H)))
    trial = L.T @ np.linalg.eigh(L @ midpoint(T) @ L.T)[1][:, -1]
    v = arb_mat(trial[:, None].tolist())
    b = T*v
    norm2 = (v.transpose()*b)[0, 0]
    cert.need(norm2 > 0, "nonzero relative displacement")
    residual = T - (b*b.transpose())/norm2
    cert.need(strict_pd(H - T*lower - residual*sep), "shape inequality")

    # Check both signs of the largest and second-largest eigenvalue of
    # P^(-1/2) S P^(-1/2) by inertia. A PSD rank-one update removes at most one.
    largest = arb(475)/1000
    second = arb(386)/1000
    A = Q.transpose()*arb_mat(trial.reshape(8, 8).tolist())
    S = (A+A.transpose())/(2*norm2.sqrt())
    for sign in (-1, 1):
        cert.need(strict_pd(P*largest - S*sign), "first spectral bound")
        B = P*second - S*sign
        u = arb_mat(np.linalg.eigh(midpoint(B))[1][:, [0]].tolist())
        cert.need(strict_pd(B + u*u.transpose()), "second spectral bound")

    delta = ((g-lower)/sep).sqrt()
    pair = largest+second
    cert.need(pair*delta < (2-pair**2).sqrt(), "monotone trace bound")
    tau = (pair + delta*(2-pair**2).sqrt())/2
    new_mass = 1/tau**2
    new_c = (1+g/p)*tau**2 + (largest+delta)*tau
    if verbose:
        print("delta_upper", decimal_bound(delta, True),
              "mass_lower", decimal_bound(new_mass),
              "c_upper", decimal_bound(new_c, True))
    return new_c, new_mass


def rank6_lower(C, warm, verbose=False):
    P, Q, p, R = optimum(C, warm)
    F, T = forms(P, Q)
    g = arb(49)/10000
    c, mass = threshold(g, p, 2, arb.sqrt), arb(2)
    for lo, gap in [(345, 4800), (422, 6500)]:
        c, mass = step(P, Q, F, T, R, p, g, c, mass, arb(lo)/100000,
                       arb(gap)/100000, verbose)
    cert.need(strict_pd(F/c+R*(mass/g)-T*g), "refined gap")
    return decimal_bound(P.trace()+g)


if __name__ == "__main__":
    from q101_single import proposal
    ctx.prec = 120
    print("seed 90559 k 5")
    print("rank6_lower", rank6_lower(*proposal(90559, 5), verbose=True))
