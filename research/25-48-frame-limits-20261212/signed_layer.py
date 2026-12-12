"""Reproduce the 32D signing and the two finite exchange exclusions."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np

from planes import HERE, REPO, check
from witnesses import all_pairs, signed32


def exchanges(workers, precision, export):
    package = REPO / 'verifications/improved/dim32-35-signed-layers/nonantipodal32'
    cert = json.loads((package / 'certificate32_352992_fixed_body_explicit.json').read_text())
    fixed = cert['full_even_supports']
    check(len(set(fixed)) == len(fixed) == 1704 and
          all(0 < m < 2**32 and m.bit_count() == 8 for m in fixed), 'Fixed octads')
    original = np.array(sorted(cert['exceptional_signed_points']), dtype='u4')
    with np.load(HERE / 'signs32.npz') as data:
        alternate = data['pts']
    check(duplicate_free(original) and duplicate_free(alternate), 'Invalid sign masks')
    check(set(original[:, 0]) == set(alternate[:, 0]), 'Changed exceptional supports')
    changed = len(set(map(tuple, alternate)) - set(map(tuple, original)))
    centroids = []
    for layer in (original, alternate):
        x = signed32(layer)
        check(x.shape == (352992, 32), 'Wrong total')
        centroids.append(int(np.square(x.sum(axis=0)).sum()) // 4)
    check(changed == 480 and centroids == [512, 4096], 'Invariants')
    # The geometry routine uses norm 128, the native signed-layer files use 32.
    points = x.astype('i1')
    proof = all_pairs(points, precision, workers)
    proof['coefficient_sha256'] = sha256(points.tobytes()).hexdigest()
    if export:
        np.savez_compressed(export / 'alternate32.npz', points=points)
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        with (tmp / 'inputs').open('w') as stream:
            for mask in fixed:
                print(mask, file=stream)
            for layer in (original, alternate):
                np.savetxt(stream, layer, fmt='%d')
        subprocess.run(['g++', '-O3', '-std=c++17', '-march=native', '-fopenmp',
                        str(HERE / 'exchanges.cpp'), '-o', 'exchange'], cwd=tmp, check=True)
        run = subprocess.run(['./exchange', 'inputs'], cwd=tmp, check=True, text=True,
                             env={**os.environ, 'OMP_NUM_THREADS': str(workers)},
                             stdout=subprocess.PIPE)
        results = np.fromstring(run.stdout, sep=' ', dtype=int).reshape(2, 2, 4)
        check((results[:, :, :2] == [[171, 24], [4869, 14]]).all(), 'Exchange limits')
    return dict(changed=changed, squared_sum_at_norm32=centroids,
                alternate_verification=proof,
                searches=[dict(supports=int(rows[0, 0]), deletion_budget=int(rows[0, 1]),
                               candidates=rows[:, 2].tolist(), calls=rows[:, 3].tolist())
                          for rows in results.transpose(1, 0, 2)])


def duplicate_free(layer):
    return (layer.dtype == np.uint32 and layer.shape == (1824, 2) and
            len(set(map(tuple, layer))) == 1824 and
            all(int(mask).bit_count() == 8 and minus & mask == minus for mask, minus in layer))
