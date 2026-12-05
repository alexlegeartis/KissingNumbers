"""Verify that all listed midpoint bodies come from the three larger packings."""

from pathlib import Path
import hashlib

import numpy as np

from verify import HERE, ROOT, shell

ARCHIVES = (
    ('dim28-takhanov-root-exchange/data/coordinates28_223528.npz',
     '3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2', 25600),
    ('dim29-takhanov-auxiliary-exchange/data/coordinates29_232154.npz',
     '5daac8c4449cfaff1e9b73d8d7de9baced5a54f92e84f45a28cc8764a5b5cbd4', 32603),
    ('dim30-row-midpoint-packing/data/coordinates30.npz',
     '3f875bd8ad5f3dff28f3c3dcdcf8fcea32774cb1f7c610f4115d8828de47a4b7', 46685),
)


def atlas():
    with np.load(HERE / 'data/midpoint_atlas.npz', allow_pickle=False) as data:
        body, owner = data['body'], data['endpoints']
    assert body.shape == (70272, 24) and owner.shape == (70272, 2)
    stock = shell()[owner].astype('i8')
    assert (owner >= 0).all() and (stock[:, 0]*stock[:, 1]).sum(1).min() == 64
    assert ((stock[:, 0]*stock[:, 1]).sum(1) == 64).all()
    assert (stock.sum(1) == 2*body).all()
    return body, owner


def main():
    body, _ = atlas()
    orig = []
    for path, digest, population in ARCHIVES:
        full = ROOT / 'verifications/improved' / path
        assert hashlib.sha256(full.read_bytes()).hexdigest() == digest
        with np.load(full, allow_pickle=False) as data:
            a = data['points'].astype('i8')
        stock = np.unique(a[(a[:, 24:]**2).sum(1) == 32, :24], axis=0)
        assert len(stock) == population and np.all((stock**2).sum(1) == 96)
        orig.append(stock)
    union = np.unique(np.concatenate(orig), axis=0)
    assert np.array_equal(union, np.unique(body, axis=0)) and len(union) == len(body)
    print(f'Atlas verified {len(body)} distinct bodies from {len(orig)} inputs')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    main()
