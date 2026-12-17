"""Read Mac X108–110 via git show and compare with our existing certificates.

From review/checks-indep, with commit af24f96 available:
    /usr/bin/python3 -IB q109_archive.py > out/q109_archive.txt
"""
import csv
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from q106_archive import I, S, T, hull, np, sample
from q107_second import model

MAC = 'af24f96112a26d830d7fe0710272340fd8ba6c58'


def read_mac(name):
    path = f'{MAC}:review/checks-indep/out/{name}.jsonl'
    return list(map(json.loads, subprocess.check_output(['git', 'show', path], cwd=HERE).splitlines()))


def local(name):
    with (HERE/'out'/name).open() as f:
        return {(int(r['k']), int(r['seed'])): r for r in csv.DictReader(f)}


def second():
    # Yinnet normalizes both errors by ||e1(0)||. Mac uses ||e1(b)||.
    data = local('q107_second.csv')
    print('X108: k n max_abs_diff(b, e2_norm_at_0, normalized_error_256) R2_new(1024)/R2_new(2048) range')
    for k in (12, 16, 32):
        errors, ratios = [], []
        for row in read_mac(f'q101_crosscheck_second_k{k}'):
            seed = row['seed']
            y = data[k, seed]
            z = row['res']['256.0']
            _, coeff, _, _ = model(sample(seed, k)/2)
            e10, e20, _ = coeff(0.)
            e1, _, _ = coeff(z['b'])
            delta = z['err_new']*np.linalg.norm(e1)/np.linalg.norm(e10) - float(y['corrected_b'])
            errors.append([z['b']-float(y['b']), np.linalg.norm(e20)-row['e2_new_norm'], delta])
            ratios.append(row['res']['1024.0']['R2_vs_new']/row['res']['2048.0']['R2_vs_new'])
        diff = np.max(np.abs(errors), axis=0)
        print(k, len(errors), *(f'{x:.4g}' for x in diff), f'{min(ratios):.4f}', f'{max(ratios):.4f}')
        assert len(errors) == 4 and max(diff) < 1e-6


def anchors():
    cert = local('q106_archive.csv')
    pilot = local('q101_pilot.csv')
    anchors = read_mac('q109_anchors')
    reported = {r['k']:r for r in anchors if r['part']=='carry'}
    rows = read_mac('q101_solve_k1-6') + read_mac('q101_solve_k7-16')
    assert len(rows) == len(cert) == 352
    assert {(r['k'], r['seed']) for r in rows} == set(cert)
    # Integer 2X, certify the common first-key submatrix over a prime field.
    first = {s:sample(s, 1) for s in range(100, 132)}
    assert all(hull.rank_mod(x, 107) == 64 for x in first.values())
    outside = recovered = infeasible = 0
    ties = []
    print('X109: k mean_sym_share T_energy_share F sym skew N diag within cross | N_only sym_hits skew_hits sym_new_other | infeasible_sym skew')
    for k in sorted(reported):
        total = np.zeros(7, dtype=int)
        counts = np.zeros(6, dtype=int)
        energy, along_t = 0., 0.
        fractions = []
        for row in (r for r in rows if r['k']==k):
            seed = row['seed']
            a = cert[k, seed]
            x = sample(seed, k)
            assert np.array_equal(x[::k], first[seed])
            assert int(a['feasible']) == row['PK_feasible']
            infeasible += not row['PK_feasible']
            assert (a['hull']=='full') == (row['relint_t'] > 1e-9)
            assert a['hull'] in ('separated','full','projected')
            off = a['hull']=='separated'
            assert off == (not row['cone']) == row['nuc_unique']
            if off:
                outside += 1
                if (k,seed) in pilot:
                    assert pilot[k,seed]['N_status']=='unique'
                if int(a['N_ties_max']):
                    ties.append((k,seed,int(a['N_ties_max'])))
            else:
                recovered += 1
            f, n = (np.array(row['G_'+j]) for j in 'FN')
            d = n-f
            sym = (d+d.T)/2
            skew = d-sym
            diag = I*sym
            cross = sym*(T.diagonal()[:, None] != T.diagonal())
            norm2 = (d*d).sum()
            fractions.append((sym*sym).sum()/norm2)
            energy += norm2
            along_t += (d*T).sum()**2/8
            variants = np.stack([f, f+sym, f+skew, n, f+diag, f+sym-diag-cross, f+cross])
            err = (S @ variants)*S < -2e-10  # twice the test margin
            assert err[0].sum() == int(a['F_err']) and err[3].sum() == int(a['N_err'])
            total += err.sum(axis=(1,2))
            extra = err[3] & ~err[0]
            bad = (x @ variants[1:3].reshape(2,64).T).min(axis=0) < 2-2e-7
            counts += [extra.sum(), (extra & err[1]).sum(), (extra & err[2]).sum(),
                       (err[1] & ~err[0] & ~err[3]).sum(), *bad]
        ref = reported[k]
        assert len(fractions) == 32 and abs(np.mean(fractions)-ref['sym_share_mean']) < 1e-12
        assert list(total) == [ref['errors'][j] for j in ('F','sym','skew','N','diag','within','cross')]
        print(k, f'{np.mean(fractions):.6f}', f'{along_t/energy:.6f}', *total, '|', *counts[:4], '|', *counts[4:])
    tie_cert = local('q101_ties.csv')
    assert sorted(ties) == sorted((k,s,2) for k,s in tie_cert)
    assert all(float(r['ratio_lower']) > 1 for r in tie_cert.values())
    print('X110: 32 common submatrices rank 64 mod 107, all 352 contain their first submatrix')
    print('outside C0 / recovered C1 / failed projections', outside, recovered, infeasible)
    print('outside C0: N ties (k,seed,n)', sorted(ties), 'all certified ratios > 1')


if __name__ == '__main__':
    print('Mac source', MAC)
    second()
    anchors()
