"""Check the uniform bounds and example coefficients in review/q101/slow.md.

From review/checks-indep run python3 -IB q101_slow.py > out/q101_slow.txt.
All inequalities here use rational arithmetic, with no trajectory integration.
"""
from fractions import Fraction as F
from math import ceil, floor


def uniform_constants():
    # r <= 1/2, eta^2 >= 2r. Use the largest possible epsilon and 1/a.
    eps = F(1, 20000)
    inv_a = F(1, 128)
    inv_eta2_a = F(1, 128)
    assert 8*eps < 1 and 64*F(1, 2)/(2*10000**2) < 1  # |w|, |eta d|^2
    b_scale = 1 + 8*inv_a
    d_scale = 8*inv_eta2_a
    assert b_scale + d_scale <= 2 and 2*b_scale + d_scale <= 3
    assert 1 + 3*eps + eps**2 < 2 and 1 - 2*eps >= F(1, 2)
    assert 8*(1 + F(3, 2)) <= 20  # ||A|| <= sqrt(2) < 3/2
    assert 3**2 + 2**2 == 13
    assert 40 + 26*(1 + 20*eps) <= 100 and 4*(1 + 20*eps) <= 100
    assert 100*2*eps**2 < F(1, 4) and 1+22*eps < 2
    assert 100*3/F(3, 4) == 400
    assert F(4, 64) + F(800, 10000) < F(1, 4)  # bound in (6) divided by r
    assert -4 + b_scale + 800*eps < -1 < -8*inv_a
    assert -4 + d_scale + 800*eps < -1 < -8*inv_eta2_a
    print("Uniform inequalities (4)-(6) verified using r <= 1/2.")


def coefficient(kappa):
    p2, q2 = kappa, 1-kappa
    eta2 = 2*q2
    assert 1 - eta2 - p2 + q2 == 0 and p2/(p2+q2) == kappa
    # d0 = w0 = 0 and the full-rank Gram construction, rho = beta.
    a0, e0, beta = 10**6, 1, F(1, 10**6)
    z0 = F(e0, a0)
    r = min(p2, q2)
    assert a0 > 64/r and 0 < z0 < r/10000 and beta/e0 < r/10000
    bound = F(4, a0) + 800*z0/kappa + 800*beta/(q2*e0)
    assert 0 < bound < 1
    # 1-B <= exp(-B) <= exp(B) <= 1/(1-B), with outward rounding.
    lower = floor(10**6 * (1-bound))
    upper = ceil(10**6 / (1-bound))
    exponent = 8*kappa
    assert exponent.denominator == 1
    print(f"{str(kappa):>4}   [{lower}, {upper}]   10^(-{exponent})")


if __name__ == "__main__":
    uniform_constants()
    print("a0=10^6, e0=1, beta=10^(-6), w0=d0=0")
    print("kappa  bounds in ppm for (a/a0)^kappa z(a)/z0, including its limit")
    print("At a/a0=10^8, z(a)/z0 lies in [lower, upper] * 10^(-6) * last column.")
    for numerator in (1, 2, 4, 6, 7):
        coefficient(F(numerator, 8))
    print("Direct flow at a/a0=10^8: z(a)/z0 = 10^(-8).")
