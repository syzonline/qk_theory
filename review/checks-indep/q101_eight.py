"""Exact finite checks of eight.md. Run python3 -IB q101_eight.py > out/q101_eight.txt."""
from fractions import Fraction as F
from itertools import combinations_with_replacement, product
from math import comb


def compression():
    # Each block has risk 0, 1/2 or 1. Setting the d witness risks to 1
    # maximizes the threshold for failure, conditional on retaining the witnesses.
    n, d = 48, 8
    assert F(1, 2) - F(1, 8) - F(1, 4) == F(1, 8)
    assert F(1, 4) / F(1, 8)**2 == 16
    worst = (F(0), 0, 0)
    patterns = 0
    for full in range(n - d + 1):
        for half in range(n - d - full + 1):
            risk = d + full + F(half, 2)
            if risk < 4 * d:
                continue
            # Omitted risk X + Y/2, X~Bin(full,1/2) and Y~Bin(half,1/2).
            miss = sum(comb(full, x) * comb(half, y)
                       for x in range(full + 1) for y in range(half + 1)
                       if 4 * (2 * x + y) < 2 * risk)
            failure = F(miss, 2**(full + half))
            assert failure <= 16 / risk <= F(1, 2)
            worst = max(worst, (failure, full, half))
            patterns += 1
    print('split, conditional on keeping witnesses:', n, 'blocks,', d, 'witnesses')
    print('risk profiles at R>=4d:', patterns, 'max P(omitted risk < R/4):', worst[0])
    print('worst profile (risk-1, risk-1/2) outside witnesses:', worst[1:])


def interpolation():
    lo, mid, hi = F(55, 100), F(56, 100), F(57, 100)
    power = mid**2 + (hi - mid) / (1 - mid)
    assert power < F(7, 20)
    assert mid / (11200 * (mid - lo)**2) <= F(1, 2)
    assert (1 + mid**2) / 256**2 < F(1, 2) * (mid - lo)**2 / (1 + (mid - lo)**2)
    print('tilt exponent:', power, '< 7/20, large-ut cutoff 11200, upper truncation 256')
    # Finite regression test, not the proof of a universal interpolation constant.
    # For a fixed discrete X the worst ratio occurs just before a support jump.
    signs = list(product((-1, 1), repeat=8))
    smallest, cases = F(1), 0
    for coeff in combinations_with_replacement(range(5), 8):
        values = [sum(a * b for a, b in zip(coeff, s)) for s in signs]
        for level in set(values):
            if level <= 0:
                continue
            prob = F(sum(x >= level for x in values), len(values))
            moderate = F(sum(20 * x >= 11 * level for x in values), len(values))
            smallest = min(smallest, moderate**20 / prob**7)
            cases += 1
    assert smallest == F(1, 2)**52
    print('8 signs, coefficient multisets in {0,...,4}, positive support jumps:', cases)
    print('min P(X>=.55t)^20/P(X>=t)^7 on this family:', smallest, '= 2^-52')


def margins():
    # Two target columns with |sum| >= .55 diag before changing signs.
    # Each original off-diagonal sum includes at most two internal terms.
    T = 2000
    a = T * 21 // 20
    bound = 2 * (F(9, 20) * a + 4 * T // 1000) + 2 * T // 1000
    assert bound == F(955, 1000) * T < T
    largest = 0
    for signs in product((-1, 1), repeat=3):
        for cross in product((-2, 2), repeat=6):
            internal = [signs[i] * sum(signs[(i + j + 1) % 3] * cross[2 * i + j]
                                        for j in range(2)) for i in range(3)]
            # Partner diagonal is subtracted. Its external term can be nonpositive.
            worst = 2 * a - 2 * (F(55, 100) * a - 4) + sum(internal)
            largest = max(largest, worst)
    assert largest == bound
    assert F(16)**2 / 64 == 4
    assert 1 + (F(7, 10) - 1) / 2 == F(85, 100)
    print('max three scores minus partner diagonal after aligning external signs:', largest, '<', T)
    print('column-count power before logarithms: 17/20, coverage tail power: 4')


def critical_powers():
    rho = F(1, 1000)
    eps, radius, small, risk = rho / 2, rho / 4, rho / 8, rho / 8
    assert F(195, 100) < 2 - rho
    width = 2 - rho - (F(1, 2) - eps)
    entropy = 2 * (width - (F(1, 2) - radius))
    assert entropy == 2 - rho / 2 < 2 - risk
    assert 1 - 2 * radius + 2 * small == 1 - rho / 4 < 1
    assert 2 - risk + 2 * small > 2
    print('critical powers for width, entropy, pooled count, tiny-column tail:',
          *(str(t) for t in [width, entropy, 2 - risk, 2 - risk + 2 * small]))


if __name__ == '__main__':
    compression()
    interpolation()
    margins()
    critical_powers()
