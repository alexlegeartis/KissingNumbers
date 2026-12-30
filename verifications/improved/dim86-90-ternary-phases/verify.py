"""Reproduce the 90D configuration and the incremental phase gains in 86-88D."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations
from pathlib import Path
import json
import os
import shlex
import struct
import subprocess
import tempfile
from qr90.support import supports

if not __debug__:
    raise RuntimeError('Assertions are required')
HERE = Path(__file__).resolve().parent
QR = HERE / 'qr90'


def phase(n):
    suffix = '' if n == 15 else '12'
    def read(name):
        s = (QR / (name + suffix + '.txt')).read_text().splitlines()
        assert all(len(x) == n and set(x) <= set('012') for x in s)
        return [tuple(map(int, x)) for x in s]
    words = read('representatives')
    for v in read('generator'):
        words = [tuple((a + k*b) % 3 for a, b in zip(w, v))
                 for k in range(3) for w in words]
    assert len(set(words)) == len(words) == {15: 10206, 12: 756}[n]
    lines = ''.join(''.join(map(str, w))+'\n' for w in sorted(words)).encode()
    # Digests of the independently downloaded lists, headers removed.
    assert sha256(lines).hexdigest() == {
        15: '10ee2759b6eea260a30b9aed3cd638a6aba92bef322938a528f3a4630a83ba7b',
        12: '94e60ba3aa872e59dae6c34426bee6865afa0630d0508564464df9cf86343b40'}[n]
    if n == 12:
        assert min(sum(a != b for a,b in zip(w,v)) for w,v in combinations(words,2)) == 5
    # The C++ replay checks all 52,076,115 pairs for n=15.
    return lines


def small_layers():
    # Adapted from dim86-87-90-rotated-plane-trades/verify.py.
    squares = set(supports())
    assert len(squares) == 3465
    triples = [q for b in squares for q in combinations(b, 3)]
    assert len(triples) == len(set(triples))
    missed = set(combinations(range(45),3)) - set(triples)
    assert len({p for t in missed for p in combinations(t,2)}) == 3*len(missed)
    five = [tuple(map(int, l.split())) for l in (QR/'five45.txt').read_text().splitlines()]
    assert all(len(b)==5 and tuple(sorted(set(b)))==b and 0<=b[0]<b[-1]<45 for b in five)
    fs = [t for b in five for t in combinations(b,3)]
    assert len(fs) == len(set(fs))
    assert all(q not in squares for b in five for q in combinations(b,4))
    pairs = {p for b in five for p in combinations(b,2)}
    three = [q for q in missed-set(fs) if all(p in pairs for p in combinations(q,2))]
    assert (len(five),len(three),len(pairs)) == (864,131,990)
    # Unit entries at 15+90k, 150 and 165 degrees respectively.
    assert 24 < 45 and 12**2*3 < (45-24)**2
    assert 4*F(15,2)**2 == 5*45 and 4*27 < 3*45
    assert 4*F(9,2) < 5*4 and 4*3 == 3*4
    assert 3 < F(7,4)**2 and 2+F(7,4) == F(15,4)
    assert 4*F(3,2) == 3*2 and 4*12 <= 2*45
    return 128*len(squares)+2*90*89-4*len(pairs)+16*len(five)+8*len(three)


def run():
    data = phase(15)
    p15, p12 = data.count(b'\n'), phase(12).count(b'\n')
    witness = QR/'rails.bin'
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp)/'qr90'
        subprocess.run([*shlex.split(os.environ.get('CXX','c++')), '-O3', '-std=c++17',
                        '-march=native',str(QR/'verify.cpp'),'-o',str(exe)],check=True)
        s = subprocess.check_output([str(exe),str(witness)],input=data).decode()
        print(s.strip())
    count = struct.unpack_from('<I',witness.read_bytes(),8)[0]
    core = 2*3**21 + p15*130944
    assert count == 1793 and 'AUDIT PASS' in s
    assert s.strip().endswith(f'core_with_donors={core+2*count}')
    small = small_layers()
    assert small == 470452
    total = core+2*count+small
    parent = json.loads((HERE.parent/'dim89-96-heads-and-rows'/'claims.json').read_text())
    old, = [r['lower_bound'] for r in parent if r['dimension'] == 90]
    assert old == 21956429442
    assert old == 2*3**21 + 7906*130944 + 9320 + small
    assert 100*core >= old*101
    # In 86-88D inherit the registered geometries, the two Pless counts
    # per row and all phase sizes other than those for lengths 12 and 15.
    results = []
    def read(name):
        return json.loads((HERE.parent / name / 'claims.json').read_text())
    hist = read('dim86-87-remarked-square') + [read('dim88-full-pless-chord-marks')]
    stock = read('dim86-90-qr-pless-phase7906')['lower_bounds']
    rotated = {r['dimension']:r['lower_bound'] for r in
               read('dim86-87-90-rotated-plane-trades')['dimensions']}
    for row in hist:
        d = row['dimension']
        ref = stock[str(d)]
        n15, n12 = row['histogram'][0], row['histogram'][3]
        assert ref == rotated.get(d,row['lower_bound']) + n15*(7906-7812)
        assert row['sparse'] == sum(x*t for x,t in zip(row['histogram'],
                                      [7812,6561,2187,729,729,243,81,27,9,3]))
        gain = n15*(p15-7906)+n12*(p12-729)
        results.append(dict(dimension=d, comparison=ref, outer15=n15, outer12=n12,
                            lower_bound=ref+gain, gain=gain, inherited=True))
    results.append(dict(dimension=90, comparison=old, core=core, small=small, qr16=2*count,
                        lower_bound=total, gain=total-old))
    for r in results:
        print('FINAL',r['dimension'],r['lower_bound'],'gain',r['gain'],
              f"{100*r['gain']/r['comparison']:.6f}%")
    return results


if __name__ == '__main__':
    assert run() == json.loads((HERE/'claims.json').read_text())
    print('PASS 86-88D phase substitutions and 90D shortened QR48 configuration')
