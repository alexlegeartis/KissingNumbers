#!/usr/bin/env python3
"""Compare exported points as sets with the preceding 31D, 34D and 35D codes."""
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory

import numpy as np


HERE = Path(__file__).resolve().parent
NEW = run_path(str(HERE / 'verify.py'))
OLD = {31: NEW['BASE']['OLD'], 34: NEW['TAIL'], 35: NEW['TAIL']}


def coordinates(code, d, dest):
    claim = next(c for c in json.loads((code['HERE'] / 'claims.json').read_text())
                 if c['dimension'] == d)
    dest.mkdir()
    result = code['verify'](d, dest)
    data = (dest / f'd{d}.bin').read_bytes()
    result['sha256'] = sha256(data).hexdigest()
    NEW['require'](result == claim, f'coordinate digest in {d}D')
    return np.frombuffer(data, dtype='V31' if d == 31 else 'V35')


def main():
    for d, code in OLD.items():
        with TemporaryDirectory() as tmp:
            old = coordinates(code, d, Path(tmp) / 'before')
            new = coordinates(NEW, d, Path(tmp) / 'after')
        common = np.intersect1d(old, new, assume_unique=True).size
        removed, added = len(old)-common, len(new)-common
        NEW['require'](len(old) == NEW['BEFORE'][d] and added > removed, f'exchange in {d}D')
        print(f'PASS  {d}D  {common} kept  {removed} removed  {added} added  '
              f'net +{added-removed}', flush=True)


if __name__ == '__main__':
    main()
