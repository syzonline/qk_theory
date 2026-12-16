"""Rational bounds in start-risk.md. Run python3 -IB q101_start_risk.py > out/q101_start_risk.txt."""
from fractions import Fraction as F
from math import comb, factorial, isqrt

N = 7
L = 400


def sqrt_bounds(q):
    scale = 10**60
    a = isqrt(q.numerator * scale**2 // q.denominator)
    return F(a, scale), F(a+1, scale)


def atan_inverse(k):
    # Alternating series at 1/k.
    lo = sum(F((-1)**i, (2*i+1)*k**(2*i+1)) for i in range(60))
    return lo, lo + F(1, 121*k**121)


a, b = atan_inverse(5)
c, e = atan_inverse(239)
pi_lo, pi_hi = 16*a - 4*e, 16*b - 4*c
rt_lo, rt_hi = sqrt_bounds(F(2))


def test_bounds(h):
    # At d=8 and h=2m the beta integral simplifies to a finite sum.
    assert h % 2 == 0
    u = sum(comb(2*i, i) * F(7, 32)**i for i in range(h//2))
    return F(1, 2) - u/(4*rt_lo), F(1, 2) - u/(4*rt_hi)


def simplex_moments(N):
    # coeff[j] of (sum (2i)!/i! x^i)^N, truncated at L.
    fac = [factorial(i) for i in range(N+2*L+1)]
    f = [fac[2*i]//fac[i] for i in range(L+1)]
    coeff = f
    for _ in range(N-1):
        coeff = [sum(f[i]*coeff[j-i] for i in range(j+1)) for j in range(L+1)]
    den = fac[N+2*L]
    arr = [fac[N]*fac[j]*coeff[j]*(den//fac[N+2*j]) for j in range(L+1)]
    moments = []
    while arr:
        moments.append(arr[0])
        arr = [x-y for x, y in zip(arr, arr[1:])]
    assert moments[0] == den and moments[1] == den - den*2*N//((N+1)*(N+2))
    return moments, den


moments, den = simplex_moments(N)


def column_bounds(h):
    # Success C * E[sum (a)_i / i! ((1-Q)/2)^i], a=(h+7)/2.
    t = h + N
    if t % 2 == 0:
        m, r = t//2, (h-1)//2
        C = F(2)**(N-m) * factorial(m-1)*4**r*factorial(r)/(factorial(2*r)*factorial(N))
        clo, chi = C/pi_hi**4, C/pi_lo**4
        A, shift = 1, 1
    else:
        m, r = (t-1)//2, h//2
        C = F(2)**(N-m) * factorial(2*m)/(4**m*factorial(m)*factorial(r-1)*factorial(N))
        clo, chi = C/(rt_hi*pi_hi**3), C/(rt_lo*pi_lo**3)
        A, shift = comb(2*m, m), 3
    # Common denominator for all positive terms.
    coeff, total = A, A*moments[0]
    for j in range(1, L+1):
        coeff, rem = divmod(coeff*(t+2*j-2)*(1 << (shift-1)), 2*j)
        assert rem == 0
        total = (total << shift) + coeff*moments[j]
    denom = den * A * (1 << (shift*L))
    ratio = F(t+2*L, 4*(L+1))
    assert ratio < 1
    tail = F(coeff*moments[-1], denom)*ratio/(1-ratio)
    return 1 - chi*(F(total, denom)+tail), 1 - clo*F(total, denom)


def pair_upper(h=106, mesh=250):
    # Independent proof at h=106, with m=6 external coordinates.
    assert h%2 == 0 and mesh%5 == 0
    m, a = 6, (h+6)//2
    b, denom = simplex_moments(m)
    C = F(2**m*(a-1)*(a-2)*(a-3), factorial(m))
    K = 10**18
    table = [[comb(k+j-1, j)*v for j,v in enumerate(b)] for k in (a,a+1)]
    ratio = F(a+1+L, 2*(L+1))
    assert ratio < 1

    def down(x):
        return F(x*K//1, K)

    def upper(x):
        return -down(-x)

    def integrals(j):
        # u=1-s. Returns bounds on g(s) and an upper bound on D(s).
        u = F(mesh-j,mesh)
        v = u*u/(1+u*u)
        p,q = v.numerator,v.denominator
        qpow = [1]
        for _ in range(L):
            qpow.append(qpow[-1]*q)
        E = []
        for k,coeff in enumerate(table, a):
            top = coeff[-1]
            for i in range(L-1,-1,-1):
                top = p*top + coeff[i]*qpow[L-i]
            tail = coeff[-1]*p**L*ratio/(1-ratio)
            factor = C*u**m/((1+u*u)**k * denom*qpow[L])
            E.append((down(factor*top/pi_hi**3),upper(factor*(top+tail)/pi_lo**3)))
        return 1-E[0][1], 1-E[0][0], (h+m)*E[1][1]-h*E[0][0]

    ell = h//2-1
    density = F(2*4**ell,comb(2*ell,ell))/pi_lo
    def mass(j):
        return upper(density*(1-F(j,mesh)**2)**(ell-1))
    total = 0
    previous = integrals(0)[0]
    stop = 3*mesh//5
    for j in range(1,stop+1):
        s = F(j,mesh)
        low,g,D0 = integrals(j)
        Dmax = D0 + m*(g-previous)
        total += mass(j-1)*(g*g + s*s*Dmax*Dmax/(2*m)+s**4*g)/mesh
        previous = low
    return total + mass(stop)*F(2,5)


if __name__ == '__main__':
    print('d=8. Decimal displays rounded for readability. All comparisons use rational bounds.')
    print(' h        single    E[count out of 2048]   column-any    full-any upper')
    for h in [8, 16, 32, 64, 80, 96, 104, 106, 108, 128, 160, 192, 256]:
        p, p_hi = test_bounds(h)
        x, y = column_bounds(h)
        assert 0 < p <= p_hi and p_hi-p < F(1,10**40)
        assert 0 < x <= y < 1 and y-x < F(1,10**23)
        print(f'{h:3}  {float(p):14.9g}   {float(2048*p):14.9g}  {float(x):14.9g}  {float(min(1,8*y)):14.9g}')
    pair = pair_upper()
    low106 = 8*column_bounds(106)[0]-28*pair
    high108 = 8*column_bounds(108)[1]
    print('h=106 pair upper',float(pair),'full-any lower',float(low106))
    print('h=107 column-any',float(column_bounds(107)[0]),'full-any upper',float(8*column_bounds(107)[1]))
    print('h>=108 full-any upper',float(high108))
    assert pair < F(16430,10**8)
    assert low106 > F(5108,10**5) > F(1,20) > F(4899,10**5) > high108
