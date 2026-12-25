"""Reconstruct the incumbent phase code and check the new 90D witness."""
import base64
import hashlib
import json
import os
from pathlib import Path
import struct
import subprocess
import tempfile
import zlib

HERE = Path(__file__).resolve().parent


def replay(repo=None):
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    phase = (HERE / 'phase.b64').read_bytes()
    base = (HERE / 'base.json').read_bytes()
    comparison = (HERE / 'comparison.json').read_bytes()
    if repo:
        folder = repo / 'verifications/improved'
        prior = folder / 'dim90-qr16-constant-rails'
        assert (prior / 'phase.b64').read_bytes() == phase
        assert (prior / 'claims.json').read_bytes() == comparison
        assert (folder / 'dim86-90-qr-pless-phase7906/claims.json').read_bytes() == base
    before = json.loads(base)['lower_bounds']['90']
    old = json.loads(comparison)['lower_bounds']['90']
    assert before == 21956420122 and old == before+2189*2
    raw = zlib.decompress(base64.b64decode(phase))
    def trits(n):
        assert 0<=n<3**15
        return ''.join(str(n//3**i % 3) for i in reversed(range(15)))
    data = ''.join(trits(x)+'\n' for x, in struct.iter_unpack('<I',raw)).encode()
    assert hashlib.sha256(data).hexdigest()=='220a8d800eaaf391898b424e5e27f54fe957c4f0548d6ce980e9b488637ab369'
    witness = HERE / 'rails.bin'
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / 'verify90'
        subprocess.run([os.environ.get('CXX','g++'),'-O3','-std=c++17',
                        str(HERE/'verify.cpp'),'-o',str(exe)],check=True)
        log = subprocess.check_output([str(exe),str(witness)],input=data).decode()
    count = struct.unpack_from('<I',witness.read_bytes(),8)[0]
    total = before+count*2
    assert 'AUDIT PASS' in log and log.strip().endswith(f'exact_total={total}') and total>old
    print(log.strip())
    return dict(dimension=90,comparison=old,base=before,donor_pairs=count,
                added=2*count,removed=0,lower_bound=total,gain=total-old)


if __name__ == '__main__':
    print(replay())
