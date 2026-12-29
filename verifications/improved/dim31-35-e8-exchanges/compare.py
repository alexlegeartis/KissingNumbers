"""Optional comparison with the specific LoopOPT archive used for the search."""
import argparse
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np

from verify import BLOCK, HERE, PACKETS, SPLIT, YU, require

DIGEST = '8de68564d345d52a15cb409ad00d85d6a7abe56a805e56d24285306055b1b3d7'


def labels(points):
    # Decode each eight-coordinate block, then swap the two four-bit fields.
    groups = BLOCK['alphabet']()
    keys = np.concatenate(groups).astype('i1').view('V8').ravel()
    values = np.repeat(np.arange(len(groups)), list(map(len, groups)))
    order = keys.argsort()
    blocks = points[:, :32].copy().view('V8')
    ix = order[np.searchsorted(keys[order], blocks)]
    require(np.all(keys[ix] == blocks), 'unknown block')
    x = values[ix]
    return (16*(x % 16) + x//16).astype('u1')


def exchange(old, new):
    return len(old-new), len(new-old)


def words(rows):
    return {r.tobytes().hex() for r in rows}


def compare(archive, d, save):
    with np.load(BytesIO(archive.read(f'points/d{d}.npz')), allow_pickle=False) as data:
        points = data['x']
    require(points.shape == (YU[d], d), 'reference population')
    if save and d == 32:
        require(points.dtype == np.int8, 'expected signed bytes')
        with save.open('xb') as f:
            points.tofile(f)
    if d == 31:
        old = set(archive.read('d31-four.txt').decode('ascii').splitlines())
    else:
        body = labels(points)
        frame = {bytes(w).hex() for w in SPLIT['forms']['frame']()}
        all_four = words(body[np.all(body != 0, axis=1)])
        require(frame <= all_four, 'frame in reference')
        old = all_four - frame
    new = set((HERE / f'd{d}.txt').read_text(encoding='ascii').splitlines())
    changes = [exchange(old, new)]
    if d > 32:
        layers = (HERE / f'lines{d}.txt').read_text(encoding='ascii').strip().split('\n\n')
        for u, layer in zip(PACKETS['LINES'][d], layers, strict=True):
            mask = np.all(points[:, 32:] == u, axis=1)
            changes.append(exchange(words(body[mask]), set(layer.splitlines())))
    print(f'{d}D  {len(points)} reference points  (removed, added) by layer  {changes}')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--save32', type=Path, help='new file for the original 32D signed bytes')
    args = parser.parse_args()
    raw = args.archive.read_bytes()
    require(sha256(raw).hexdigest() == DIGEST, 'different archive revision')
    with ZipFile(BytesIO(raw)) as archive:
        for d in YU:
            compare(archive, d, args.save32)
