"""Run with the path to version1/certificates/data/d27_coordinates.npz."""
import argparse
import collections
import hashlib
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np

SOURCE_SHA = 'ad94d28223a03a19907c5c2f15cea02ae2f499d48e7c4f180c7196ba6ceca708'
OCTAD = (0, 2, 4, 5, 6, 10, 11, 23)
EXPECTED = {8: (4752, 4424, 8306, -2), 10: (16256, 15672, 87626, -2),
            11: (29944, 28976, 297510, -2), 12: (48344, 45960, 1112651, -2)}


def inputs(source, work):
    assert hashlib.sha256(source.read_bytes()).hexdigest() == SOURCE_SHA
    with np.load(source, allow_pickle=False) as data:
        x = data['points'].astype(np.int32)
    assert x.shape == (210108, 27) and np.all((x*x).sum(1) == 128)
    complement = sorted(set(range(24)) - set(OCTAD))
    pure = (x[:, complement] == 0).all(1)
    axes = list(OCTAD) + [24, 25, 26]
    h = x[pure][:, axes]
    a = np.unique(x[~pure][:, axes], axis=0)
    assert len(h) == 476 and len(a) == 2895 and not np.any(h % 2) and not np.any(a % 2)
    h //= 2
    a //= 2
    # Cauchy-Schwarz clears every shorter exterior projection.
    a = a[(a*a).sum(1) > 8]
    assert len(a) == 2646
    for points in (a, h):
        assert set(map(tuple, points)) == set(map(tuple, -points))
    np.random.default_rng(42).shuffle(a)
    np.savetxt(work/'exterior.txt', a, fmt='%d')
    np.savetxt(work/'kernel.txt', h, fmt='%d')
    return h


def priced_classes(work, h, budget):
    owners = {tuple(x): i for i, x in enumerate(h)}
    opp = [owners[tuple(-x)] for x in h]
    rays = {}
    with (work/'rays.txt').open() as stream:
        for line in stream:
            vals = list(map(int, line.split()))
            raw, cost, blockers = vals[:11], vals[11], vals[12:]
            assert len(blockers) == cost and cost <= budget
            divisor = math.gcd(*raw)
            for sign in (1, -1):
                x = tuple(sign * k // divisor for k in raw)
                b = blockers if sign == 1 else [opp[k] for k in blockers]
                key = sum(1 << k for k in b)
                assert x not in rays or rays[x] == key
                rays[x] = key
    for x in h:
        rays.pop(tuple(x // math.gcd(*x)))
    groups = collections.defaultdict(list)
    for x, mask in rays.items():
        groups[mask].append(x)
    for xx in groups.values():
        x = np.asarray(xx, dtype=np.int64)
        gram = x @ x.T
        n = gram.diagonal()
        assert np.all(gram > 0) and np.all(4 * gram**2 > n[:, None] * n[None, :])
    return len(rays), groups


def connected_unions(work, groups, budget):
    with (work/'blockers.txt').open('w') as stream:
        for mask in sorted(groups):
            owners = [i+1 for i in range(476) if (mask >> i) & 1]
            print(len(owners), *owners, file=stream)
    exe = work/'count'
    source = Path(__file__).with_name('connected.cpp').resolve()
    subprocess.run(['c++', '-std=c++17', '-O3', str(source), '-o', exe], check=True)
    output = subprocess.check_output([exe, work/'blockers.txt', str(budget)], text=True)
    return tuple(map(int, output.split()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('coordinates', type=Path)
    parser.add_argument('--budget', type=int, choices=sorted(EXPECTED), default=max(EXPECTED))
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        h = inputs(args.coordinates, work)
        scanner = work/'scan'
        source = Path(__file__).with_name('shell_scan.cpp').resolve()
        subprocess.run(['c++', '-std=c++17', '-O3', '-march=native', str(source), '-o', scanner], check=True)
        result = subprocess.check_output([scanner, str(args.budget)], cwd=work, text=True)
        assert int(result) == 387071038
        rays, groups = priced_classes(work, h, args.budget)
        unions, best = connected_unions(work, groups, args.budget)
        assert (rays, len(groups), unions, best) == EXPECTED[args.budget]
        print(f'{result.strip()} numerator vectors, {rays} new directions, {len(groups)} blocker classes, '
              f'{unions} connected unions, maximum nonempty surplus {best}')


if __name__ == '__main__':
    main()
