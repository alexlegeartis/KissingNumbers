"""Independent coordinate test. Supply --before to compare the original layers."""
import os
for var in ['OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[var] = '1'
import numpy as np
from pathlib import Path
import math
import argparse
import subprocess
import tempfile
from collections import Counter

HERE = Path(__file__).resolve().parent


def require(good, error):
    if not good:
        raise ValueError(error)


def long_rows(x, rays):
    if not len(rays):
        return
    require(rays.dtype == np.int32 and rays.shape[1] == x.shape[1], 'Ray format')
    lengths = [sum(int(v) ** 2 for v in row) for row in rays]
    require(min(lengths) > 0 and max(lengths) * 128 < 2**104, 'Dot precision')
    # Strict inequalities. All partial dot products fit exactly in binary64.
    bound = np.array([math.isqrt(32 * a - 1) for a in lengths])
    for i in range(0, len(x), 4096):
        dots = rays.astype(float) @ x[i:i+4096].astype(float).T
        require((dots.max(1) <= bound).all(), 'Long vs fixed')
    r = rays.astype(object)
    gram = r @ r.T
    for i in range(len(r)):
        for j in range(i):
            v = int(gram[i, j])
            require(v <= 0 or 4*v*v < lengths[i]*lengths[j], 'Long vs long')


def fixed_test(x, work):
    n, d = x.shape
    require(x.dtype == np.int8 and x.ndim == 2, 'Row format')
    path = work / 'degree.bin'
    subprocess.run([work / 'check', str(n), str(d), path], input=x.tobytes(), check=True)
    return np.fromfile(path, dtype=np.int32)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--before', action='store_true')
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    os.environ['OMP_NUM_THREADS'] = str(args.threads)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        subprocess.run(['g++', '-std=c++17', '-O3', '-march=native', '-fopenmp',
                        HERE/'check.cpp', '-o', work/'check'], check=True)
        for file, target in [('code26', 201236), ('code27', 210108), ('code28', 225072),
                             ('core26', 200912), ('core27', 209232), ('core28', 221904)]:
            obj = np.load(HERE / (file+'.npz'), allow_pickle=False)
            x, r = obj['fixed'], obj['rays']
            d = x.shape[1]
            require(len(x) + len(r) == target and int(file[-2:]) == d, 'Size')
            deg = fixed_test(x, work)
            long_rows(x, r)
            print('PASS', file, target, target*(target-1)//2, 'pairs', flush=True)
            if args.before and file.startswith('code'):
                from assemble import layers, make
                _, _, before, _ = layers(d)
                original, rr = make(d, before)
                other = fixed_test(original, work)
                long_rows(original, rr)
                after, before_hist = Counter(map(int, deg)), Counter(map(int, other))
                require(after != before_hist, 'No degree distinction')
                k = max(after.keys() | before_hist.keys(),
                        key=lambda v: abs(after[v] - before_hist[v]))
                print('Degree', k, 'multiplicity before', before_hist[k],
                      'after', after[k], flush=True)


if __name__ == '__main__':
    main()
