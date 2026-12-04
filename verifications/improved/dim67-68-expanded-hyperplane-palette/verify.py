#!/usr/bin/env python3
"""Replay the literal hyperplane palettes and charge exact sparse deletions."""
import json
from hashlib import sha256
from pathlib import Path
from subprocess import check_output
import sys

assert __debug__
P = Path(__file__).resolve().parent
claims = (P.parent/'dim67-68-multi-atlas-replacement'/'claims.json').read_bytes()
assert sha256(claims).hexdigest() == '08a8d5eb747e02ae90e1cca4928f289f4db3765ddc9cd5f963f6063b74dbfc5c'
incumbent = json.loads(claims)['lower_bounds']
prior = P.parent/'dim68-row89-reinsertion'
src = (prior/'verify.py').read_bytes()
assert sha256(src).hexdigest() == 'b5bf8d721cb7657bc590469ccbc0ab8fc69d899917a2f36fd921b7c9d05fdb60'
prefix = src.decode().split("    (T/'insertion.inc').write_bytes", 1)[0]
assert len(prefix) < len(src)
prefix = prefix.replace('Path(__file__).resolve().parent', 'PACKAGE')
# The row-89 interpreter pins a different whole-file digest.
# Pin the committed file and replay each dimension's predecessor control.
prefix = prefix.replace('e96849592a1cac8688bb295aabd5586c2b2e5438beac0be5042b87cf058a000c',
                        'cd99a16bed0e5c87ffa811962776b09a1ec4f60c13a89df7dacf8e8b0740a623')
more = """
    (T/'insertion.inc').write_bytes(('#define DIM %d\\n'%DIMENSION).encode()+(HERE/'check.inc').read_bytes())
    (T/'witness.txt').write_bytes((HERE/f'witness{DIMENSION}.txt').read_bytes())
    run(['g++','-O3','-march=native','-mbmi2','-std=c++20',str(T/'scan.cpp'),'-o',str(T/'scan')],check=True)
    OUTPUT.append(check_output([str(T/'scan')],cwd=T,text=True))
"""
for dim in map(int,sys.argv[1:] or ['67','68']):
    assert dim in (67,68)
    out = []
    code = prefix.replace("['68']",f"['{dim}']") + more
    exec(compile(code,'atlas-palette-replay','exec'),dict(HERE=P, PACKAGE=prior, OUTPUT=out, DIMENSION=dim))
    lines = [line for line in out[0].splitlines() if line.startswith('RESULT ')]
    assert len(lines) == 1
    a,r,b,s,d,n = map(int, lines[0].split()[1:])
    assert n == incumbent[str(dim)] + d
    report = dict(dimension=dim, lower_bound=n, increase=d, fibres_added=a, fibres_removed=r,
                  additional_signed_sparse_banks_removed=b,rephased_signed_sparse_banks=s)
    assert report == json.loads((P/f'verification{dim}.json').read_text())
    print(json.dumps(report,sort_keys=True))
