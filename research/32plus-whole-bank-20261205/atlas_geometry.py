"""Enumerate high-degree translations on all 126 affine hyperplanes."""
from argparse import ArgumentParser
from pathlib import Path
from itertools import combinations
import numpy as np
import json
import sys
V=Path(__file__).resolve().parents[2]/'verifications/improved'
parser=ArgumentParser(description=__doc__)
parser.add_argument('dimension',type=int,choices=(67,68))
parser.add_argument('output',type=Path,help='write the exact census arrays to this NPZ')
args=parser.parse_args()
nt=6 if args.dimension==67 else 24
def mon(w,lo,hi): return [x for x in range(1<<w) if lo<=x.bit_count()<=hi]
def truth(m,n): return sum(1<<i for i in range(n) if (i&m)==m)
def span(xs):
 a=np.zeros(1<<len(xs),np.uint32)
 for j,v in enumerate(xs): a[1<<j:2<<j]=a[:1<<j]^v
 return a
def anf(y,hi):
 y=list(y)
 for b in range(len(y).bit_length()-1):
  for j in range(len(y)):
   if j&(1<<b): y[j]^=y[j^(1<<b)]
 return sum(y[z]<<k for k,z in enumerate(hi))
def res(mm,ind,out):
 return [anf([(x&m)==m for x in ind],out) for m in mm]
def project(w,m):
 ans=0
 for j,x in enumerate(m):
  if w>>j&1: ans^=x
 return ans
C6,C5,C4=mon(6,3,3),mon(5,3,5),mon(4,3,4)
H=np.loadtxt(V/'dim65-68-complete-hyperplane-atlas/hyperplane_heads.txt',dtype=int)
P=np.loadtxt(V/'dim63-67-signed-overlap/cubic80.txt',dtype=int)
TR=(V/'dim65-68-dg-diagonal-triples/triple_assignment.txt').read_text().splitlines()
IX=list(map(int,TR[-1].split()))
M={i:z for i,*z in [list(map(int,l.split())) for l in TR[1:22]]}
DG=json.loads((V/'dim66-68-dg-rephased-banks/selection.json').read_text())[str(args.dimension)]
T=np.array([[(a if i==j else 0) for i in range(4)] for j in range(4) for a in [-2,2]]+[[2*(i>>j&1)-1 for j in range(4)] for i in range(16)],dtype=np.int32)
S=[[i for i in range(64) if (int(i&m).bit_count()&1)==k] for m,k,_,_ in H]
old={i:((4650 if i==38 else int(H[i,2])) if args.dimension==67 else
        (686 if i in (72,73) else 138 if i==89 else int(H[i,2]))) for i in IX}
synd=[sum(((m&i)==i)<<j for j,m in enumerate(C5)) for i in range(32)]
d=np.full(65536,255,np.uint8); d[0]=0
layer=np.zeros(1,np.uint32)
for k in range(1,33):
 nl=[]
 for s in synd:
  zz=layer^s
  zz=zz[d[zz]==255]
  d[zz]=k
  nl.append(zz)
 layer=np.concatenate(nl)
 if not len(layer):break
assert d.max()<=8
union4=np.zeros(65536,np.uint32)
for q in combinations(range(32),4):
 a=b=0
 for i in q: a^=synd[i]; b|=1<<i
 union4[a]|=b
def intersect(h,j):
 A,B=S[h],S[j]
 f=[x for x in A if x in B]
 if not f:return None
 assert len(f)==16
 o=f[0]; L=[0]
 for x in f:
  x^=o
  if x not in L:L.extend([x^y for y in L])
 D=[o^x for x in L]
 return [res(C5,[K.index(x) for x in D],C4) for K in (A,B)]
def dense(h):
 R=res(C6,S[h],C5)
 p=np.array([project(int(x),R) for x in P],np.uint32)
 z=np.arange(65536,dtype=np.uint32)
 for k,x in enumerate(p):
  e=d[z^x]
  w=sum(1<<S[h].index(t) for t in M.get(k,[]) if t in S[h])
  z=z[(e>=4)&((e&1)==0)&((e!=4)|((union4[z^x]&w)==0))]
 return R,z
def donors(R,z):
 good=np.ones((len(z),nt),np.bool_)
 for g,q,*v in DG:
  delta=d[z^project(g,R)].astype(int)
  rhs=9*(6400+np.dot(v,v))
  ip=(320-20*delta[:,None])+T[:nt]@v
  good&=(ip<=0)|(ip*ip<=rhs)
 return good
def allgeom():
 live={}
 for h,c in old.items():
  R=res(C6,S[h],C5)
  live[h]=donors(R,np.array([c],np.uint32))[0]
 assert sum(v.sum() for v in live.values())==({67:264,68:1058}[args.dimension])
 out={}
 for h in range(126):
  R,z=dense(h); good=donors(R,z)
  af=good.copy()
  ct=np.zeros(good.shape,dtype=np.uint8)
  for j in live:
   if h==j: continue
   F=intersect(h,j)
   if F:
    a,b=F
    p=span(a)[z]
    q=project(old[j],b)
    same=p==q
    ct+=same[:,None]&live[j][None,:]
    af[same]&=~live[j]
  assert not np.any((ct==0)&good&~af)
  assert not np.any((ct!=0)&af)
  nc=af.sum(axis=1)
  if h in old:
   assert af[np.where(z==old[h])[0][0]].sum()==live[h].sum()
  out[h]={'z':z,'good':good,'cost':ct}
  if nc.max(initial=0)>0:
   base=int(live[h].sum()) if h in live else 0
   print(h,len(z),base,'allowed',nc.max(),'labels',int(np.count_nonzero(nc)),
         'DG-clear tail phases',int(good.sum()),'at most one old collision',int((good&(ct<=1)).sum()),flush=True)
 total=sum(int(w['good'].sum()) for w in out.values())
 assert total=={67:23630,68:82278}[args.dimension]
 print('DG-clear tail phases across all 126 hyperplanes:',total)
 np.savez_compressed(args.output,**{f'{h}_{k}':v for h,x in out.items() for k,v in x.items()},
  **{f'{h}_live':v for h,v in live.items()})
 return out
if __name__=='__main__': allgeom()
