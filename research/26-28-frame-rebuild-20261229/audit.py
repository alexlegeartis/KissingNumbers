"""Verify the common bounds for all joint choices, in addition to verify.py."""
import os
for var in ['OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS']:
    os.environ[var] = '1'
from concurrent.futures import ThreadPoolExecutor
import argparse
import numpy as np
from assemble import I, J, HERE, layers, geometry, label, key, require, make, changed
from families import families
from verify import long_rows


def shell_pairs(shell, pool):
    x = shell.astype(np.float32)
    def batch(i):
        u = x[i:i+512]
        row = u @ u.T
        require((row.diagonal() == 128).all(), "Shell norm")
        require(not np.bitwise_and(row.astype(np.int16), 31).any(), "Shell multiples")
        np.fill_diagonal(row, 0)
        require(row.max() <= 64, "Shell pair")
        for j in range(i+512, len(x), 4096):
            cross = u @ x[j:j+4096].T
            require(cross.max() <= 64, "Shell cross pair")
            require(not np.bitwise_and(cross.astype(np.int16), 31).any(), "Cross multiples")
    list(pool.map(batch, range(0, len(x), 512)))


def audit(d, pool):
    shell, U, W, V = geometry()
    base, groups, prior, moving = layers(d)
    current = np.load(HERE / f'code{d}.npz')
    fixed, rays = make(d, current['choice'])
    require(np.array_equal(fixed, current['fixed']) and np.array_equal(rays, current['rays']),
            "Selected example")
    # verify.py checks this example, including base against itself.
    require(np.array_equal(fixed[:len(base)], base), "Base included")
    ground = base[(base[:, 24:] == 0).all(1), :24]
    outside = base[(base[:, 24:] != 0).any(1)]
    require(np.isin(key(ground), key(shell)).all(), "Equator")
    active = np.unique(np.concatenate([f for f, v, t in groups]))
    hit = (ground[:, I]**2).sum(1) == 64
    require(not np.isin(label(ground[hit][:, I]), active).any(), "Ground disjoint")
    # Each changed coordinate is a midpoint, with exactly its two owners removed.
    # Check every possible dot product against the off-equator background by blocks.
    left = outside[:, I].astype(np.float32)
    right = outside[:, J].astype(np.float32)
    tails = outside[:, 24:].astype(np.float32)
    require(np.all((base**2).sum(1) == 128), "Norm")
    for f, y, t in groups:
        require((t @ t.T == np.eye(2) * 32).all(), "Tails")
        require(len(f) == 32 and len(np.unique(y, axis=0)) == 64, "Distinct choices")
        require(((y[:, 0] ^ y[:, 1]) == f).all(), "Frame incidence")
        require((np.diff(f) > 0).all(), "Frame order")
        for v in y:
            # One site has orthogonal first-block lines. Across sites, bound the
            # products by 32 on the outside and by 32 in the first block.
            for j in [0, 1]:
                r = V[v[j]]
                require((r*r).sum(1).min() == 32 and
                        (abs(r @ r.T) + (W[f, 0] @ W[f].reshape(-1, 16).T)
                         .reshape(len(f), len(f), 32).max(2) <= 32 + 64*np.eye(len(f))).all(),
                        "Within group")
        for j, g in enumerate(f):
            upper = (right @ W[g].T).max(1)
            require((upper + abs(left @ U[g].T).max(1) <= 64).all(), "Restored equator")
            for k, s in enumerate(t):
                root = V[np.unique(y[:, k, j])]
                val = upper + np.abs(left @ root.T).max(1) + abs(tails @ s)
                require(val.max() <= 64, "External contacts")
    # Distinct signed line pairs identify the active group of an added lift.
    lines = np.vstack([t for f, v, t in groups])
    require(len(np.unique(np.vstack([lines, -lines]), axis=0)) == len(lines)*2,
            "Distinct tails")
    options = families(groups)
    require((options == prior).all(1).any() and (options == current['choice']).all(1).any(),
            "Chosen options")
    if moving is not None:
        def check_set(i):
            f, v, t = groups[0]
            x = changed(26, [(f, v[i], t)])
            long_rows(np.vstack([base, x]), moving[i])
        list(pool.map(check_set, range(64)))
    print("All options verified", d, len(options), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--threads', type=int, default=8)
    args = parser.parse_args()
    with ThreadPoolExecutor(max_workers=args.threads) as pool:
        shell_pairs(geometry()[0], pool)
        for d in [26, 27, 28]:
            audit(d, pool)
