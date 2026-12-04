"""Shared, exact norm-128 coordinate utilities for the six-dimensional campaign."""

from pathlib import Path
import hashlib
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
HIGH = {
    28: ('dim28-takhanov-root-exchange/data/coordinates28_223528.npz', 223528, '3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2'),
    29: (None, 232248, None),
    30: ('dim30-row-midpoint-packing/data/coordinates30.npz', 248506, '3f875bd8ad5f3dff28f3c3dcdcf8fcea32774cb1f7c610f4115d8828de47a4b7'),
    31: ('dim30-31-midpoint-exchanges/data/coordinates31_251524.npz', 251524, '8d8b36e55e86965edb61774bfaf5e39e9a55ede31d6545b7ceadb72f7acacbc5'),
}
COUNTS = {26:201212, 27:210108, **{d:y[1] for d,y in HIGH.items()}}


def keys(x):
    return np.ascontiguousarray(x,dtype='<i2').view(f'V{2*x.shape[1]}').ravel()


def canonical(x):
    return np.ascontiguousarray(x[np.lexsort(x.T[::-1])],dtype='<i2')


def digest(x):
    return hashlib.sha256(canonical(x).tobytes()).hexdigest()


def points(path):
    with np.load(path,allow_pickle=False) as z:
        scale = {32:2,128:1}[int(z['squared_norm'])] if 'squared_norm' in z else 1
        x = z['points']
        assert x.dtype.kind in 'iu' and abs(x).max() <= 16
        return scale*x.astype(np.int16)


def base(d, cert26=None, cert29=None):
    if d < 28:
        sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
        from native import load
        _, x, frac, den = load(d,cert26)
    else:
        local, n, sha = HIGH[d]
        if d == 29:
            path = cert29
        else:
            path = ROOT/'verifications/improved'/local
            assert hashlib.sha256(path.read_bytes()).hexdigest() == sha
        x = points(path)
        assert len(x) == n
        if d == 29:
            assert digest(x) == 'd6f3754adc286769336958904d2fd3f1d8e4d735b13cbda12ad1718cae1836ed'
        frac, den = np.zeros((0,d),dtype=np.int16),np.empty(0,dtype=np.int16)
    assert len(x)+len(frac) == COUNTS[d] and x.shape[1] == d
    assert np.all((x.astype('i8')**2).sum(1)==128)
    return x.astype(np.int16),frac.astype(np.int16),den.astype(np.int16)


def save(path, x, frac=None, den=None, **meta):
    if frac is not None and len(frac):
        meta.update(fraction_numerators=frac, fraction_denominators=den)
    np.savez_compressed(path,points=x.astype(np.int16),squared_norm=128,
                        inner_product_limit=64,coordinate_denominator=2,**meta)
