#!/usr/bin/env python3
"""Replay the 68D row-89 insertion against the pinned verified predecessor."""
import gzip
import json
from hashlib import sha256
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

assert __debug__
P = Path(__file__).resolve().parent
R = P.parent
old = 'dim65-68-dg-retained-atlas'
tri = 'dim65-68-dg-diagonal-triples'
dg = 'dim66-68-dg-rephased-banks'
sources = {
    'cubic80.txt': ('dim63-67-signed-overlap', 'cubic80.txt', '5173adcf040a2c2978522f781aef88cab6cbfad7c7bcde6f1c99584554f32c8f'),
    'signed_witness.txt': ('dim63-67-signed-overlap', 'signed_witness.txt.gz', '5173fabd124bd23e077d00c956534e7f56543101b28903cbac017ed252c34be7'),
    'tagged_witness.txt': ('dim63-68-affine-hyperplane-heads', 'tagged_witness.txt.gz', 'cb51472a7bcbe09f85728b54f74ff1780afaf3a817f4bc442dd7d8b65ba26fb2'),
    'hyperplane_heads.txt': ('dim65-68-complete-hyperplane-atlas', 'hyperplane_heads.txt', 'e615223cf61ab75b2a923cc3ecc68b314f6a826c10428b67b5ff10b9da7e21fb'),
    'joint_witness.txt': ('dim65-68-complete-hyperplane-atlas', 'joint_witness.txt', '311ebf0e8de26703fc4f3b790a0f8d81e2f5c183eb154dd2131d530714b409ec'),
    'restored68.txt': (old, 'restored68.txt', '66e410c145caafbca1fa019dd4fc88ee60be320310f82c894f29c6636857ae6d'),
    'phase68.json': (old, 'phase68.json', '580fbcc1ebe442ea2283de43e84d67651694d7cd389b8bb21a10b0bb1d07eebb'),
    'assignment.txt': (old, 'assignment.txt', '12b23c1814c6b4879195c12619b899a77d4a2f614f4d462c79ec65be06bbade7'),
    'rephase.json': (tri, 'rephase.json', '0bf244360341e40af9db0841812dc16aa8c2dd2ab8a0af063c11ad44eafb1da8'),
    'triple_assignment.txt': (tri, 'triple_assignment.txt', '54e0fe8ccb6fb903f3cc49757d7758a8d931ae19dce03c749d8e63dc2ba27806'),
    'atlas46.inc': (tri, 'atlas46.inc', 'bbb75ee55eb6f91581bb1f391924500c809b97fb81e5fee02f0f012a86684a42'),
    'verify_atlas46.cpp': (tri, 'verify_atlas46.cpp', 'c181791c9969abafd5d46d64794026e6ddcde8b617dde264db980c206febced5'),
    'selection.json': (dg, 'selection.json', 'da20256d1199ab1840c2ed48668256c174c79290f7d0f79e29d3b4e36a04656d'),
    'translates.json': (dg, 'translates.json', 'e96849592a1cac8688bb295aabd5586c2b2e5438beac0be5042b87cf058a000c'),
}
with TemporaryDirectory() as td:
    T = Path(td)
    for target, (folder, name, digest) in sources.items():
        b = (R/folder/name).read_bytes()
        if name.endswith('.gz'):
            b = gzip.decompress(b)
        assert sha256(b).hexdigest() == digest, name
        (T/target).write_bytes(b)
    rephase = json.loads((T/'rephase.json').read_text())
    x = int(json.loads((T/'phase68.json').read_text())['edgebits'], 16)
    for at in rephase['edge_xor_positions']:
        x ^= 1 << at
    (T/'phase.txt').write_text(''.join(str((x >> i) & 1) for i in range(31512)) + '\n')
    (T/'recover.txt').write_text(''.join(f'{i}\n' for i in rephase['recovered_bank_indices']))
    a = (T/'assignment.txt').read_text().splitlines()
    a[0] = '46'
    a[-1] = ' '.join(map(str, sorted(map(int, (T/'triple_assignment.txt').read_text().splitlines()[-1].split()))))
    (T/'assignment.txt').write_text('\n'.join(a) + '\n')
    (T/'trans.txt').write_text(''.join(f'{i} {v}\n' for i, v in json.loads((T/'translates.json').read_text())['68']))
    (T/'donors68.txt').write_text(''.join(' '.join(map(str,[l,*t]))+'\n'
                                        for l,q,*t in json.loads((T/'selection.json').read_text())['68']))
    # Rely on already certified incumbent-incumbent inequalities. This
    # instrumented predecessor reconstructs identical supports and signs.
    src = (T/'verify_atlas46.cpp').read_text()
    dense = 'for(unsigned d:D){U z=eval(d);for(unsigned i=(d==0);i<Q.size();i++)assert(popcount(z^Q[i])>=16);}'
    assert src.count(dense) == 1
    src = src.replace(dense, '')
    marker = ' size_t checked=0;'
    assert src.count(marker) == 1
    (T/'scan.cpp').write_text(src.split(marker)[0] + '\n#include "insertion.inc"\n}\n')
    (T/'insertion.inc').write_bytes((P/'insertion.inc').read_bytes())
    run(['g++','-O3','-march=native','-mbmi2','-std=c++20',str(T/'scan.cpp'),'-o',str(T/'scan')],check=True)
    lines = check_output([str(T/'scan')],cwd=T,text=True).splitlines()
    assert sum(line.startswith('GEOMETRY ') for line in lines) == 1
    bad = [set() for _ in range(24)]
    for line in lines:
        if line.startswith('CLASH '):
            _, row, tail, phase, i = line.split()
            assert int(row)==89 and int(tail)==int(phase)
            bad[int(tail)].add(int(i))
    expected = {3492,10263,10678,24486,25856,26583}
    assert all(v == expected for v in bad)
    before = json.loads((R/dg/'claims.json').read_text())['lower_bounds']['68']
    assert before == 486029082
    assert (24-len(expected))*2048 == 36864
    result = before + (24-len(expected))*2048
    assert result == 486065946
    print(f'PASS 68D {result}: added 24 atlas fibres, deleted 6 signed sparse banks.')
