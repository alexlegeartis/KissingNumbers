"""Verify the 42D exchange and identify the starting direction for each fitted ray."""
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
exchange = run_path(str(HERE.parent / 'dim41-42-neighbor-exchanges' / 'verify.py'))
old = exchange['old']


def check_seeds():
    with np.load(old.AFF / 'configuration_42.npz', allow_pickle=False) as data:
        gram = data['gram'].astype(np.int64)
        heads = exchange['plane'](data['heads'].astype(np.int64))
        radii = data['radii']
        prior = data['residues'][radii == 12]
    with np.load(HERE / 'delta42.npz', allow_pickle=False) as patch:
        groups = old.bounded(patch['groups'], len(heads) - 1)
        bodies = old.bounded(patch['remove'], 32767)
        new = old.bounded(patch['rays'], 10**12)
        seeds = old.bounded(patch['seeds'], 32767)
        h = old.bounded(patch['seed_heads'], 12)

    assert groups.shape == (43605,) and bodies.shape == (43605, 40)
    assert (groups[-30:] == 183).all() and (radii[183] == 10)
    assert (radii[groups] == 14).sum() == 40777
    assert (radii[groups] == 12).sum() == 2798
    assert seeds.shape == (2937, 40) and h.shape == (2937, 2)
    assert len(np.unique(seeds, axis=0)) == len(seeds)
    assert np.abs(gram).max() <= 100
    assert ((seeds @ gram * seeds).sum(1) == 36).all()
    assert set(map(tuple, h)) == {(8, 0), (-4, 12), (-4, -12)}
    classes = set(map(tuple, seeds % 3))
    assert len(classes) == 18 and classes.isdisjoint(map(tuple, prior % 3))
    assert len(np.unique(np.column_stack((seeds % 3, h)), axis=0)) == 18

    # The first rays come from the short bodies. The others correspond in
    # order to removals outside family 183. Each cosine must exceed 99/100.
    initial = np.vstack((np.column_stack((24 * seeds, h)),
                         np.column_stack((24 * bodies[:-30], heads[groups[:-30]]))))
    assert new.shape == initial.shape
    metric = np.zeros((42, 42), np.int64)
    metric[:40, :40] = gram
    metric[40:, 40:] = np.diag([18, 6])
    for i in range(0, len(new), 1024):
        a = initial[i:i+1024]
        b = new[i:i+1024]
        # At most 42 terms, each bounded by 100 * 10**12, in a linear form.
        assert np.abs(a).max() <= 10**12
        u = (a @ metric).astype(object)
        v = (b @ metric).astype(object)
        xy = (u * b).sum(1)
        assert (xy > 0).all()
        assert (10000 * xy**2 > 9801 * (u * a).sum(1) * (v * b).sum(1)).all()


if __name__ == '__main__':
    check_seeds()
    exchange['main'](HERE, {42: 1992777}, __doc__)
