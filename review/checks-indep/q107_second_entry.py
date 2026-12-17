"""Finite-time entry diagnostics for balanced trajectories at alpha=256.

Read the archived norms directly, without integrating or fitting a limit.
The arithmetic and the trajectory samples are floating-point.
"""
import json
from math import exp, expm1, log1p, sqrt
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent


def barrier(row, radius, beta=.1, alpha=256.):
    k = row['k']
    M = radius + row['Ystar_norm']
    G = row['res']['factored']['256.0']
    r0 = G['dev']
    b0 = abs(G['T_coef']/alpha)
    lo, hi = row['Kc_eig']
    ell = 8*log1p(lo*(expm1(-2*radius)+2*radius)/32)
    initial = 8*log1p(hi*(expm1(2*r0)-2*r0)/32)
    eps, delta = M/alpha, alpha**-2
    tail = 16*exp(-alpha+2*M) + 32*256*k*exp(-(1-beta)*alpha/2 + 6*M)
    h = ((16+delta)*eps + sqrt(8)*(1+beta)*delta)/8
    return [radius-r0, ell-initial, 1-tail/delta, 1-h,
            (beta-b0)*(1-h)-(1+beta)*h,
            (1-beta-eps)*ell/radius - eps - (1+beta+eps)*delta]


if __name__ == '__main__':
    print('k,seed,radius,r_slack,energy_slack,tail_slack,clock_lower,b_slack,gradient_slack')
    for k in (8, 12, 16, 32):
        path = f'ba755de:review/checks-indep/out/q101_flows_k{k}.jsonl'
        rows = subprocess.check_output(['git', 'show', path], cwd=HERE).splitlines()
        for row in map(json.loads, rows):
            if row['regime'] == 'ii':
                continue
            radius = 1.5
            print(k, row['seed'], radius,
                  *(f'{x:.9g}' for x in barrier(row, radius)), sep=',')
