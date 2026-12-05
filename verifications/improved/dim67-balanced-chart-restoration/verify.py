#!/usr/bin/env python3
"""Replay the 67D atlas and verify the six new Hamming charts."""
import json
from hashlib import sha256
from pathlib import Path

assert __debug__
P = Path(__file__).resolve().parent
atlas = P.parent / 'dim67-68-expanded-hyperplane-palette'
pins = {
    'check.inc': '057cdcd85c07c14c4a34777db5eda2ef86f9dae533ff33a5e6f247cd1b084c26',
    'verify.py': 'f250f6196abd59ba57375a4d231509d53c7cf5f7021ed11c4fd4e6508e474d55',
    'witness67.txt': '6bc38f028ca5c5ecd50acf505ef48a5909c7f2d5815ac1dcf63b9382d1ee5e63',
    'verification67.json': 'ffdaab5ea1d98ea3eaeb7f68f101dd824a48671d9ec233dc618cb2f2c272dd91',
}
for name, digest in pins.items():
    assert sha256((atlas / name).read_bytes()).hexdigest() == digest, name
source = (atlas / 'verify.py').read_text()
marker = 'for dim in map(int,sys.argv[1:] or'
assert source.count(marker) == 1
stage = source.split(marker,1)[0].replace('Path(__file__).resolve().parent','ATLAS',1)
env = dict(ATLAS=atlas)
exec(compile(stage,'pinned-atlas-reconstruction','exec'),env)
patch = (atlas/'check.inc').read_bytes()
assert patch.endswith(b'}\n')
patch = b'#define DIM 67\n' + patch[:-2] + (P/'rechart.inc').read_bytes() + b'}\n'
more = """
    (T/'insertion.inc').write_bytes(PATCH)
    (T/'witness.txt').write_bytes((ATLAS/'witness67.txt').read_bytes())
    run(['g++','-O3','-mbmi2','-std=c++20',str(T/'scan.cpp'),'-o',str(T/'scan')],check=True)
    OUTPUT.append(check_output([str(T/'scan')],cwd=T,text=True))
"""
out = []
prefix = env['prefix'].replace("['68']", "['67']")
exec(compile(prefix + more,'literal-67D-sparse-refill','exec'),
     dict(ATLAS=atlas,PACKAGE=env['prior'],PATCH=patch,OUTPUT=out))
lines = out[0].splitlines()
a,r,b,s,d,n = map(int,next(line for line in lines if line.startswith('RESULT ')).split()[1:])
assert (a,r,b,s,d,n) == (182,48,6,50,262144,454682888)
assert n == json.loads((atlas/'verification67.json').read_text())['lower_bound']
prior = P.parent / 'dim67-pointwise-sparse-refill'
old = (prior/'verification.json').read_bytes()
assert sha256(old).hexdigest() == '984761a15412cc2477f4ca531c7d2737e64538ebbf94534a2ff95a72bd8715f1'
old_counts = dict(json.loads(old)['refilled_banks'])
by_bank = [list(map(int,line.split()[1:])) for line in lines if line.startswith('RECHART_BANK ')]
nfill,total,gross_add,gross_remove = map(int,next(line for line in lines if line.startswith('RECHART_TOTAL ')).split()[1:])
assert len(by_bank)==8 and all(row[1]==old_counts[row[0]] for row in by_bank)
assert all(row[2]==2048 for row in by_bank) and nfill==len(by_bank)*2048
assert gross_add==sum(row[2]-row[3] for row in by_bank)
assert gross_remove==sum(row[1]-row[3] for row in by_bank)
incumbent=json.loads(old)['lower_bound']
assert total==n+nfill and total==incumbent+gross_add-gross_remove
report=dict(dimension=67,lower_bound=total,incumbent=incumbent,increase=total-incumbent,
            added=gross_add,removed=gross_remove,refilled_banks=by_bank)
claim=P/'verification.json'
assert report==json.loads(claim.read_text())
print(json.dumps(report,sort_keys=True))
