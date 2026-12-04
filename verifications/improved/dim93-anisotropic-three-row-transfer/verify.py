"""Replay the new 93D interfaces; old-old validity is inherited."""
from hashlib import sha1
from pathlib import Path
import json, subprocess, sys
P=Path(__file__).resolve().parent
L='dim93-z8-long-radius-shell/'
S='dim93-z8-split-d5-heads/'
A='dim91-92-anisotropic-three-row/'
R='dim89-96-rs-axis-code-repack/'
pins={
    "dim93-z8-long-radius-shell/README.md": "0d435a1f84ff0402121e2e9acba052c90e085398",
    "dim93-z8-split-d5-heads/README.md": "1c0895fbbc68f5a497f2cdecdb34270e9da84ab3",
    "dim89-96-rs-axis-code-repack/README.md": "8c51adb336f99560ba70dc07e5c6b05da326cb80",
    "dim91-92-anisotropic-three-row/witness.txt": "f26a2c72da089df9985b6c58d031902eee18e24f",
    "dim91-92-anisotropic-three-row/verify.py": "c74060ab60c17113b782aefcc693920ed01b2202",
    "dim93-z8-long-radius-shell/verify.mjs": "1f726dce97d14c489c70fc568e875a1eb1a3b77a",
    "dim93-z8-long-radius-shell/claims.json": "5fa2e769e1aa495b29cdb900f53461b62d6db5cc",
    "dim93-z8-split-d5-heads/claims.json": "057264f13287959703d734315d608a6bfeeffaed",
    "dim89-96-rs-axis-code-repack/claims.json": "1b78a7a50a09fcbe7e032369d6770a4c8ce395da",
    "dim91-92-anisotropic-three-row/claims.json": "33ca9e1d8d981a80bc9f5806f1f550219e989e99"
}
def require(x):
    if not x:
        raise ValueError('93D transfer certificate failed')
raw={}
for path,digest in pins.items():
    b=(P.parent/path).read_bytes()
    require(sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==digest)
    raw[path]=b
check = subprocess.run([sys.executable,str(P.parent/A/'verify.py')],stdout=subprocess.PIPE,check=True)
inc=json.loads(check.stdout)
require(inc['modes']==17 and inc['points_per_mode']==64)
short=json.loads(raw[S+'claims.json'])
parent=json.loads(raw[L+'claims.json'])
rs=next(r for r in json.loads(raw[R+'claims.json'])['claims'] if r['dimension']==93)
require(rs['repacked_modes']==850 and rs['per_mode']==5248)
require(short['dense']==46*8**10 and short['retained_sparse']==153534224)
require(short['new_head_incident_roots']==1800)
require(short['dense']+short['retained_sparse']+short['new_head_incident_roots']==short['lower_bound'])
require(parent['previous']==short['lower_bound'] and parent['retained_body_only']==short['retained_sparse'])
require(parent['retained_dense']==short['dense'] and parent['retained_roots']==short['new_head_incident_roots'])
require(parent['gain']==32*25*1024 and parent['lower_bound']==parent['previous']+parent['gain'])
for line in raw[A+'witness.txt'].splitlines():
    v=list(map(int,line.split()))[6:]
    require(sorted(v)==[1,2,2])
    new_squared=4*sum(a*a for a in v)
    dense_raw=4*sum(v)
    root_raw=2*max(v)
    require(4*dense_raw**2<=new_squared*88)
    require(5*4*dense_raw**2<=new_squared*636)
    require(4*root_raw**2<=new_squared*2)
gain=inc['modes']*inc['points_per_mode']
out=dict(dimension=93,previous=parent['lower_bound'],gain=gain,lower_bound=parent['lower_bound']+gain)
require(out==json.loads((P/'claims.json').read_bytes()))
print(json.dumps(out,indent=2))

