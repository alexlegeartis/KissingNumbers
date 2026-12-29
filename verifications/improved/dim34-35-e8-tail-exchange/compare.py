#!/usr/bin/env python3
"""Measure the coordinate exchange against the preceding joint exchanges."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / 'dim33-35-e8-joint-exchanges' / 'verify.py'))
NEW = run_path(str(HERE / 'verify.py'))
EXPECTED = {34: (249170, 249440), 35: (34080, 34224)}


def coordinates(code, d, dest):
    claim = next(c for c in json.loads((code['HERE'] / 'claims.json').read_text())
                 if c['dimension'] == d)
    dest.mkdir()
    result = code['verify'](d, dest)
    data = (dest / f'd{d}.bin').read_bytes()
    NEW['require'](result == claim and sha256(data).hexdigest() == claim['sha256'],
                   f'coordinate digest in {d}D')
    # The preceding 34D code has no long-tail coefficient.
    if d == 34 and code is OLD:
        short = np.frombuffer(data, dtype=np.int8).reshape(-1, 34)
        data = np.pad(short, ((0, 0), (0, 1))).tobytes()
    return np.frombuffer(data, dtype='V35')


def main():
    for d, (removed, added) in EXPECTED.items():
        with TemporaryDirectory() as tmp:
            old = coordinates(OLD, d, Path(tmp) / 'before')
            new = coordinates(NEW, d, Path(tmp) / 'after')
        common = np.intersect1d(old, new, assume_unique=True).size
        NEW['require']((len(old)-common, len(new)-common) == (removed, added),
                       f'exchange in {d}D')
        print(f'PASS  {d}D  {common} kept  {removed} removed  {added} added  '
              f'net +{added-removed}', flush=True)


if __name__ == '__main__':
    main()
