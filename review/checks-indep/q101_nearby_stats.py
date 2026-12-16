"""One-sided confidence decisions for the perturbed-model follow-up.

Run in review/checks-indep: python -IB q101_nearby_stats.py > out/q101_nearby.txt
"""
import csv
from fractions import Fraction
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from q101_statistics import BASE, interval, SCALE

TAIL = Fraction(1, 2600)  # 0.005/13
SIDE = {'F3': 'lo', 'F4': 'hi', 'F5': 'hi', 'F6': 'hi', 'F7': 'hi', 'F8': 'hi',
        'N5': 'lo', 'N6': 'hi', 'N7': 'hi', 'N8': 'hi', 'H9': 'hi'}


def count(r, name):
    if name == 'H9':
        assert r[name] in ('0', '1')
        return int(r[name] == '0')
    assert r[name] in ('positive', 'negative', 'hull', 'tie', 'unknown')
    if SIDE[name] == 'lo':
        return int(r[name] == 'negative')
    return int(r[name] not in ('positive', 'hull'))


def load(start, name):
    with (BASE / name).open() as data:
        records = list(csv.DictReader(data))
    assert [int(r['seed']) for r in records] == list(range(start, start + 4096))
    return records


def report():
    trials = load(30000, 'q101_nearby.csv')
    print('Simultaneous coverage >= 99.5%. One-sided failure budget 1/2600.')
    print('arm side n count outward_bound ties unknown')
    for name, side in SIDE.items():
        rows = trials
        for step in range(2):
            bad = sum(count(r, name) for r in rows)
            val = interval(len(rows), bad, TAIL)[int(side == 'hi')]
            print(name, side, len(rows), bad, f'{val / SCALE:.6f}', sum(r[name] == 'tie' for r in rows),
                  sum(r[name] == 'unknown' for r in rows))
            if (side == 'lo' and val > SCALE // 20) or (side == 'hi' and val <= SCALE // 20):
                break
            if step or name not in ('F4', 'N6'):
                raise ArithmeticError(('unresolved', name))
            rows = trials + load(34096, 'q101_nearby_extra.csv')
    print('5% thresholds for all later k: direct 4, joint 6.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python assertions')
    report()
