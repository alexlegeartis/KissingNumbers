"""Reconstruct the projected 41D families and check the integer exchange."""
import argparse
import importlib.util
import json
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import numpy as np


HERE = Path(__file__).resolve().parent
PARENT = HERE.parent / 'dim41-45-coupled-exchanges'
spec = importlib.util.spec_from_file_location('coupled', PARENT/'verify.py')
coupled = importlib.util.module_from_spec(spec)
spec.loader.exec_module(coupled)


def verify(args):
    # This replaces the previous exchange on the same projected families.
    pin = '3aefb185461e52af9de83eace3b44b7f2f11171ada39da821a2fcb55b4a85713'
    source = coupled.old.AFF / 'configuration_42.npz'
    assert sha256(source.read_bytes()).hexdigest() == pin
    with np.load(HERE/'delta41.npz', allow_pickle=False) as patch:
        assert patch['rays'].shape == (153, 41)
        assert patch['remove'].shape == (114, 40)
        assert patch['groups'].shape == (114,)
        with ThreadPoolExecutor(args.workers) as pool:
            n = coupled.affine(41, patch, args, pool) + len(patch['rays'])
    assert n == 1_460_103
    assert json.loads((HERE/'claims.json').read_text()) == [
        dict(dimension=41, projected=1460064, removed=114, inserted=153, comparison=1460076,
             lower_bound=n, gain=n-1460076)]
    print(f'41D verified {n:,} points', flush=True)


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--cache')
    parser.add_argument('--cxx', default='g++')
    args = parser.parse_args()
    assert args.workers > 0
    verify(args)
