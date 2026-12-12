"""Reproduce the finite limits, the projected-shell bound and exact pair checks."""
import argparse
import json
from pathlib import Path

import numpy as np

from planes import HERE, REPO, c, check, prove
from witnesses import midpoint_test, verify_points


def comparison():
    shell = c.geometry()[0]
    projections, mult = np.unique(shell[:, 8:], axis=0, return_counts=True)
    lengths = c.norm2(projections)
    counts = {}
    for value, copies in ((0, 240), (64, 16), (96, 2), (128, 1)):
        mask = lengths == value
        check((mult[mask] == copies).all(), 'Unexpected projection multiplicity')
        counts[value] = int(mask.sum())
    check(counts == {0: 1, 64: 4320, 96: 61440, 128: 4320}, 'Projection counts')
    data = json.loads((REPO / 'common/cohn_20261212.json').read_text())
    table = {row['dimension']: row for row in data['bounds']}
    # Results after the pinned table, as of repository commit 44b6670.
    improved = {28: 224656, 29: 232515, 30: 249336, 31: 251942,
                35: 415384, 43: 2921383, 45: 7655929}
    rows = []
    for d in range(25, 49):
        low = improved.get(d, table[d]['lower_bound'])
        m = d - 16
        cap = counts[128] + 2*counts[96] + 2*m*counts[64] + table[m]['upper_bound']
        check((low > cap) == (d >= 32), 'Transfer threshold')
        rows.append(dict(d=d, lower=low, cohn_lower=table[d]['lower_bound'],
                         upper=table[d]['upper_bound'], projection_upper=cap,
                         outside_needed_to_improve=max(0, low+1-cap)))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=4)
    parser.add_argument('--precision', type=int, choices=(32, 64), default=32)
    parser.add_argument('--export', type=Path, help='optional directory for reconstructed arrays')
    parser.add_argument('--only', choices=('proof', 'points', 'table', 'signs'))
    parser.add_argument('--write', type=Path, help='save a new receipt instead of comparing')
    args = parser.parse_args()
    check(args.workers >= 1, 'At least one worker')
    if args.export:
        args.export.mkdir(parents=True, exist_ok=True)
    result = {}
    if args.only in (None, 'table'):
        result['table'] = comparison()
    if args.only in (None, 'proof'):
        result['limits'] = prove(args.workers)
        print('Finite search passed', result['limits'], flush=True)
        result['balanced_midpoints'] = midpoint_test()
    if args.only in (None, 'points'):
        result['witnesses'] = verify_points(args.workers, args.precision, args.export)
    if args.only in (None, 'signs'):
        from signed_layer import exchanges
        result['signed_layer'] = exchanges(args.workers, args.precision, args.export)
    if args.write:
        args.write.write_text(json.dumps(result, indent=2) + '\n')
    else:
        stored = json.loads((HERE / 'verification.json').read_text())
        if not args.only:
            check(result.keys() == stored.keys(), 'Receipt sections')
        for key in result:
            check(result[key] == stored[key], f'Receipt mismatch in {key}')
    print('PASS', ', '.join(result))


if __name__ == '__main__':
    main()
