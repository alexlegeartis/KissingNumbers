#!/usr/bin/env python3
"""Replay 68D hyperplanes and certify an extra six sparse sign banks."""
from hashlib import sha256
from pathlib import Path
import json

assert __debug__
P=Path(__file__).resolve().parent
atlas=P.parent/'dim67-68-expanded-hyperplane-palette'
pins = {
    'check.inc': '057cdcd85c07c14c4a34777db5eda2ef86f9dae533ff33a5e6f247cd1b084c26',
    'verify.py': 'f250f6196abd59ba57375a4d231509d53c7cf5f7021ed11c4fd4e6508e474d55',
    'witness68.txt': '1d58faaf3ab832f1ab5d9fad64748c592cd3b73a923c3e79cf872284d14eef59',
    'verification68.json': 'aa90a4ea3743ae3c5e130c49eeb5c91f7dec3377430fc4c9a56eb34604acaa09',
}
for name,digest in pins.items():
    assert sha256((atlas/name).read_bytes()).hexdigest()==digest,name
source=(atlas/'verify.py').read_text()
assert source.count('for dim in map(int,sys.argv[1:] or')==1
stage=source.split('for dim in map(int,sys.argv[1:] or',1)[0].replace('Path(__file__).resolve().parent','ATLAS',1)
env=dict(ATLAS=atlas)
exec(compile(stage,'pinned-atlas-reconstruction','exec'),env)
patch=(atlas/'check.inc').read_bytes()
assert patch.endswith(b'}\n')
patch=b'#define DIM 68\n'+patch[:-2]+(P/'outer.inc').read_bytes()+(P/'refill.inc').read_bytes()+b'}\n'
more="""
    (T/'insertion.inc').write_bytes(PATCH)
    (T/'witness.txt').write_bytes((ATLAS/'witness68.txt').read_bytes())
    (T/'outer_witness.txt').write_bytes((HERE/'outer_witness.txt').read_bytes())
    run(['g++','-O3','-march=native','-mbmi2','-std=c++20',str(T/'scan.cpp'),'-o',str(T/'scan')],check=True)
    OUTPUT.append(check_output([str(T/'scan')],cwd=T,text=True))
"""
out=[]
exec(compile(env['prefix']+more,'outer-bank-replay','exec'),
     dict(ATLAS=atlas,HERE=P,PACKAGE=env['prior'],PATCH=patch,OUTPUT=out))
lines=out[0].splitlines()
a,r,b,s,d,n=map(int,next(l for l in lines if l.startswith('RESULT ')).split()[1:])
assert n==json.loads((atlas/'verification68.json').read_text())['lower_bound']
banks,bound=map(int,next(l for l in lines if l.startswith('OUTER ')).split()[1:])
assert bound==n+2048*banks
saved,total=map(int,next(l for l in lines if l.startswith('REFILL ')).split()[1:])
assert total==bound+saved
report=dict(dimension=68,lower_bound=total,incumbent=n,increase=total-n,
            added_banks=banks,refilled_points=saved)
assert report==json.loads((P/'verification.json').read_text())
print(json.dumps(report,sort_keys=True))
