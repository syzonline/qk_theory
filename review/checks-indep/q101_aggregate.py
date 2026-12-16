"""Link the original Q101 pilot's static, dynamic, and readout certificates.

Python 3.10 or later, no external dependencies.
    python -IB q101_aggregate.py > out/q101_flow_summary.txt
"""
import csv
from decimal import Decimal as D
from pathlib import Path

OUT = Path(__file__).resolve().parent / 'out'
SEEDS = range(100, 132)
KS = (1, 2, 4)
VARIANTS = ('pilot', 'whiten', 'symmetric', 'symmetric32')


def read(name, ks=()):
    with (OUT / f'q101_{name}.csv').open() as data:
        rows = list(csv.DictReader(data))
    index = {(int(r['seed']), int(r['k'])): r for r in rows}
    if len(index) != len(rows) or (ks and set(index) != {(s, k) for k in ks for s in SEEDS}):
        raise ValueError(f'unexpected seed and k coverage: {name}')
    return index


def check_static(pilot):
    ties = read('ties')
    assert set(ties) == {key for key, r in pilot.items()
                         if r['N_status'] == 'unique' and int(r['N_ties_max'])}
    for (s, k), row in pilot.items():
        assert int(row['F_ties_max']) == 0
        if k == 16:
            assert row['N_status'] == 'face' and row['F_status'] == 'identity'
            assert int(row['N_ties_max']) == 1024
            assert int(row['F_errors']) == int(row['N_errors']) == 0
        else:
            assert row['N_status'] == row['F_status'] == 'unique'
            if (s, k) in ties:
                assert int(row['N_ties_max']) == 2 and D(ties[s, k]['ratio_lower']) > 1


def check_trajectories():
    original, extra = read('gap', KS), read('gap_extra')
    radius = read('inradius', (16,))
    print('variant k n exclude_rank smallest_rank_cut_minus_cost largest_tube latest_q')
    for variant in VARIANTS:
        data = read('enclose_' + variant, KS)
        for k in KS:
            rows, margins = [], []
            rank = 7 if variant.startswith('symmetric') else 6
            for s in SEEDS:
                key = s, k
                r = data[key]
                rows.append(r)
                assert r['status'] == 'certified' and r['variant'] == variant and int(
                    r['exclude_rank']) == rank
                assert 0 < D(r['error_upper']) < D('.01') and D(r['q']) > 0
                lower = D(r['rank_cost_lower'])
                assert lower in [D(t[key][f'rank{rank}_lower']) for t in (original, extra) if key in t]
                cost = D(r['cost_upper'])
                assert D(original[key]['nuclear_lower']) <= cost < lower
                margins.append(lower - cost)
            print(variant, k, len(rows), rank, min(margins), max(D(r['error_upper']) for r in rows),
                  max(D(r['q']) for r in rows))
    print('variant k n smallest_eta largest_cost smallest_sigma largest_tube latest_q')
    for variant in VARIANTS:
        data = read('face_' + variant, (16,))
        for key, r in data.items():
            assert r['status'] == 'certified' and r['variant'] == variant
            assert 0 < D(r['error_upper']) < D('.01') and D(r['q']) > 0
            assert D(radius[key]['eta_lower']) >= D('.06')
            assert 8 <= D(r['cost_upper']) <= D('8.02') and D(r['sigma_lower']) >= D('.25')
        print(variant, 16, len(data), min(D(r['eta_lower']) for r in radius.values()),
              max(D(r['cost_upper']) for r in data.values()), min(D(r['sigma_lower']) for r in data.values()),
              max(D(r['error_upper']) for r in data.values()), max(D(r['q']) for r in data.values()))


def outcomes(pilot):
    print('Eventual strict errors per variant, one count per test (32 x 2048). No late ties.')
    print('k joint_total joint_bad_draws direct_total direct_bad_draws')
    for k in (*KS, 16):
        values = [k]
        for name in ('N_errors', 'F_errors'):
            counts = [int(pilot[s, k][name]) for s in SEEDS]
            values.extend((sum(counts), sum(x > 0 for x in counts)))
        print(*values)


def checkpoints(pilot):
    print('Matched first crossings for k=1. All tests have nonzero margins.')
    print('flow alpha errors shared only_now only_late bad_draws no_overlap smallest_abs_doubled_gap')
    for variant in ('direct', *VARIANTS):
        direct = variant == 'direct'
        source = 'direct' if direct else 'checkpoint_' + variant
        with (OUT / f'q101_{source}.csv').open() as data:
            rows = list(csv.DictReader(data))
        index = {(int(r['seed']), D(r['alpha'])): r for r in rows}
        levels = [5, D('5.97')] if direct else [1, 2, 3, 4, 5]
        levels += [6, 8, 16, 32, 64, 128]
        assert len(index) == len(rows) and set(index) == {(s, a) for s in SEEDS for a in levels}
        if direct:
            print('Initial direct errors, shared, interval minimum over [0.5, 5.96]',
                  sum(int(index[s, 5]['initial_errors']) for s in SEEDS),
                  sum(int(index[s, 5]['initial_intersection']) for s in SEEDS),
                  min(D(r['interval_doubled_gap_lower']) for r in rows))
        for a in levels:
            totals = [0] * 6
            lower = []
            for s in SEEDS:
                r = index[s, a]
                assert int(r['k']) == 1
                count = int(r['errors'])
                if direct:
                    shared, late = int(r['intersection']), int(r['limit_errors'])
                    assert min(D(r[key]) for key in ('interval_doubled_gap_lower',
                                                     'initial_abs_doubled_gap_lower')) > 0
                    lower.append(D(r['min_abs_doubled_gap_lower']))
                else:
                    assert r['variant'] == variant
                    shared, late = int(r['shared']), int(r['limit'])
                    lower.append(D(r['abs_doubled_gap_lower']))
                assert late == int(pilot[s, 1]['F_errors' if direct else 'N_errors'])
                assert 0 <= shared <= min(late, count) and late + count - shared <= 2048
                values = [count, shared, count - shared, late - shared, count > 0, shared == 0]
                totals = [x + y for x, y in zip(totals, values)]
            assert min(lower) > 0
            print(variant, a, *totals, min(lower))


def proxy(pilot):
    data = read('proxy', KS)
    print('Penalty grid 1 1/2 1/4 1/10 1/20 0. Only counts of strictly negative tests.')
    print('k grid_totals nonmonotone_draws zero_only N_only F_only F_with_N_sym0 N_with_F_sym0')
    grid = ('e_1', 'e_2', 'e_4', 'e_10', 'e_20', 'e_0')
    for k in KS:
        group = [{j: int(v) for j, v in data[s, k].items()} for s in SEEDS]
        totals = {j: sum(r[j] for r in group) for j in group[0]}
        for s, r in zip(SEEDS, group):
            assert r['e_1'] == int(pilot[s, k]['F_errors']) and r['N_errors'] == int(pilot[s, k]['N_errors'])
            assert r['share_lo'] > 500000 and r['distance_lo'] > 0
        nonmonotone = sum(any(r[a] > r[b] for a, b in zip(grid, grid[1:])) for r in group)
        print(k, *(totals[j] for j in grid), nonmonotone, totals['zero_only'],
              totals['N_errors'] - totals['e_0'] + totals['zero_only'], totals['F_only'],
              totals['F_with_N_sym0'], totals['N_with_F_sym0'])
        for measure in ('share', 'distance'):
            lo = D(totals[measure + '_lo']) / 32000000
            hi = D(totals[measure + '_hi']) / 32000000
            print(' mean', measure, 'in', lo, hi)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    pilot = read('pilot', (*KS, 16))
    check_static(pilot)
    check_trajectories()
    outcomes(pilot)
    checkpoints(pilot)
    proxy(pilot)
