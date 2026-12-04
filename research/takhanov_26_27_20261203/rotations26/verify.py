"""Replay with python verify.py /path/to/Takhanov/version2/certificates."""
import argparse
import hashlib
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np


def row_words(array):
    data = np.ascontiguousarray(array, dtype=np.int16)
    return data.view(np.dtype((np.void, 2 * data.shape[1]))).ravel()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificates", type=Path)
    folder = parser.parse_args().certificates.resolve()
    sys.path.insert(0, str(folder))
    from common import I, J, leech_shell

    path = folder / 'data/d26_coordinates.npz'
    if hashlib.sha256(path.read_bytes()).hexdigest() != '48181388295b4a427ebe509724a8138a3a97000fb67e5aa9e92262fe40970025':
        raise ValueError('Wrong Takhanov v0.2 coordinate archive')
    with np.load(path, allow_pickle=False) as data:
        n, d = data['numerators'], data['denominators']
    off = (n[:, 24:] != 0).any(axis=1)
    assert np.all(d[~off] == 1) and len(n) == 201212
    exterior, den = n[off], d[off]
    roots = leech_shell().astype(np.int32)
    rows = roots[(roots[:, I]**2).sum(axis=1) == 64]
    h, hi = np.unique(rows[:, I], axis=0, return_inverse=True)
    u, ui = np.unique(rows[:, J], axis=0, return_inverse=True)
    deleted = ~np.isin(row_words(rows), row_words(n[~off, :24]))
    assert (len(rows), len(h), len(u), len(exterior), deleted.sum()) == (69120, 2160, 4320, 9132, 4160)
    assert np.all((u*u).sum(axis=1) == 64)
    with tempfile.TemporaryDirectory() as work:
        dest = Path(work)
        arrays = {
            'groups': np.stack((hi, ui, deleted), axis=1),
            'octad': h @ exterior[:, I].T,
            'complement': u @ exterior[:, J].T,
            'tail': 8 * exterior[:, 24:],
            'denominator': den,
        }
        for name, array in arrays.items():
            assert np.max(np.abs(array)) <= 100000
            array.astype(np.int32).tofile(dest / name)
        source = Path(__file__).with_name('verify.cpp').resolve()
        subprocess.run(['c++', '-std=c++17', '-O3', str(source), '-o', 'sector_verify'], cwd=dest, check=True)
        subprocess.run(['./sector_verify'], cwd=dest, check=True)


if __name__ == '__main__':
    main()
