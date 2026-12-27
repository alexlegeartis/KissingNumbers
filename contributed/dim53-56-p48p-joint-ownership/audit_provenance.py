#!/usr/bin/env python3
"""Independent exact provenance and integer Gram audit; run from package root."""
import hashlib,json
from pathlib import Path
import numpy as np
here=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
for s in (here/'SHA256SUMS').read_text().splitlines():
 h,n=s.split('  ',1);assert sha((here/n).read_bytes())==h,n
pins={'signed_20261226/kr.npz':'ee554e941b4e9da37a141a1ba6823ca57d461927','signed_20261226/p48p_gram.npy':'cbb3b00bbecad6666e0e287ab0760806ae2a51bf'}
for n,h in pins.items():
 b=(here/n).read_bytes();assert hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==h
g=np.load(here/'signed_20261226/p48p_gram.npy',allow_pickle=False);z=np.load(here/'signed_20261226/kr.npz',allow_pickle=False)
assert np.array_equal(g,z['gram']) and np.array_equal(g,g.T)
a=g.astype(object).tolist();den=1;piv=[]
for k in range(48):
 v=a[k][k];assert v>0;piv.append(v)
 for i in range(k+1,48):
  for j in range(k+1,48):
   y=a[i][j]*v-a[i][k]*a[k][j];assert y%den==0;a[i][j]=y//den
 den=v
assert piv[-1]==1
p=here/'joint_20261226';r=json.loads((p/'fresh-replay.json').read_text());old=json.loads((p/'exact.json').read_text())
assert r['dimensions']==old['dimensions'] and r['controls']==old['controls'] and r['shared_class']==old['shared_class']
assert all(r['controls'].values()) and r['shared_class']=={'pairs':135490491,'maximum':2}
assert r['verifier_sha256']==sha((p/'exact.py').read_bytes()) and r['joint_sha256']==sha((p/'joint.json').read_bytes())
for d,N,C in [(53,52744740,52744738),(54,53006672,53006555),(55,53445925,53445426),(56,54362027,54359819)]:
 q=r['dimensions'][str(d)];assert q['count']==52416000+q['signed_heads']-q['equatorial_retirements']+q['pure_points']+q['exceptional_points']==N
 assert q['gain']==N-C and q['tail_rank']==d-48 and q['addition_collisions']==0
 print(d,N,'gain',N-C)
assert sum(q['addition_pair_checks'] for q in r['dimensions'].values())==157003991
assert sum(q['exceptional_ordinary_pair_checks'] for q in r['dimensions'].values())==652578544
assert sum(q['exact_isometries'] for q in r['dimensions'].values())==239
print('PASS: hashes, exact Gram positive leading minors and determinant one, all receipt and count checks. Run joint_20261226/exact.py for complete geometric replay.')

