# Offline replay. Run in a scratch directory with d28.npz.
import hashlib
assert hashlib.sha256(open("d28.npz","rb").read()).hexdigest()=="3556adb1c32b26116bd83df0793e4eca0b007ca1c751da47c50d3e37cb66d5d2"
import itertools as I, time
from collections import Counter
import numpy as np
t0=time.monotonic()
P=np.load('d28.npz',allow_pickle=False)['points'].astype(np.int16)
T=P[:,24:].astype(int)
eq=P[np.all(T==0,axis=1),:24]
M=P[(T*T).sum(1)==32]
Tm=M[:,24:].astype(int)
M=M[Tm[np.arange(len(Tm)),(Tm!=0).argmax(1)]>0]
print('equator',len(eq),'pair reps',len(M),flush=True)
keep=set(map(tuple,eq.tolist()))
masks=[0]
for j in range(12):
 g=(1<<23)|sum(1<<((k+j)%23) for k in (0,2,4,5,6,10,11));masks+=[w^g for w in masks]
V=[]
for a,b in I.combinations(range(24),2):
 for x,y in I.product((-8,8),repeat=2):
  r=[0]*24;r[a]=x;r[b]=y;V.append(tuple(r))
for w in masks:
 z=[j for j in range(24) if w>>j&1]
 if len(z)==8:
  for v in range(256):
   if v.bit_count()%2:continue
   r=[0]*24
   for i,j in enumerate(z):r[j]=-4 if v>>i&1 else 4
   V.append(tuple(r))
 r=[2 if w>>j&1 else -2 for j in range(24)]
 for j in range(24):
  h=r.copy();h[j]*=-3;V.append(tuple(h))
assert len(set(V))==196560 and keep.issubset(V)
O=np.array(sorted(set(V)-keep),dtype=np.int16); print('owners eligible', len(O),flush=True)
F=O.astype('f')
E=np.full((len(M),2),-1,dtype=np.int32)
idx={tuple(r):i for i,r in enumerate(O)}
h=Counter()
for i in range(0,len(M),256):
 B=M[i:i+256,:24]; U=B.astype('f')@F.T
 for k in range(len(B)):
  c=np.flatnonzero(U[k]==96.)
  pp=[]
  for j in c:
   z=idx.get(tuple(2*B[k]-O[j]))
   if z is not None and j<z:
    x,y=O[j].astype('i'),O[z].astype('i')
    assert x@x==128 and y@y==128 and x@y==64 and np.array_equal(x+y,2*B[k])
    pp.append((j,z))
  h[len(pp)]+=1
  if len(pp)==1:E[i+k]=pp[0]
print('owner decompositions',dict(h),'elapsed',time.monotonic()-t0,flush=True)
deg=Counter(E[E>=0].ravel().tolist()); print('degree census',dict(Counter(deg.values())),flush=True)
np.savez_compressed('edgegate.npz',edges=E,points=M,roots=O,equator=eq)
from collections import Counter, defaultdict
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching,connected_components
D=np.load('edgegate.npz')
M=D['points']; E=D['edges']; Q=D['equator']; nroot=len(D['roots'])
B=(M[:,24]!=0)
idx=np.flatnonzero(B)
q=Q.astype('f').T.copy()
rows=[]; cols=[]
for j in range(0,len(idx),128):
 r,c=np.nonzero(M[idx[j:j+128],:24].astype('f')@q==64)
 rows.append(r+j);cols.append(c)
G=csr_matrix((np.ones(sum(map(len,rows)),dtype='b'),(np.concatenate(rows),np.concatenate(cols))),shape=(len(idx),len(Q)))
P=maximum_bipartite_matching(G,perm_type='column')
assert len(P)==len(idx)
good=P>=0
A=M[idx[good],:24].astype('i'); H=Q[P[good]].astype('i')
assert np.all((A*H).sum(1)==64) and len(set(P[good]))==good.sum()
mark=np.zeros(len(M),dtype=bool)
mark[idx[good]]=True
print('axis e0, affected',len(idx),'max equator matching',int(good.sum()),'matched rule baseline',223528-len(idx)-int(good.sum()),flush=True)
GE=csr_matrix((np.ones(len(E),dtype='b'),(E[:,0],E[:,1])),shape=(nroot,nroot))
nc,components=connected_components(GE,directed=False)
ec=np.bincount(components[E[:,0]],minlength=nc)
print('components edge sizes',dict(sorted(Counter(ec).items())),flush=True)
np.savez_compressed('metadata.npz',marked=mark,affected=B,components=components,matched_indices=idx[good],matched_roots=P[good])
from collections import Counter, defaultdict
from itertools import combinations
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching
D=np.load('edgegate.npz')
MD=np.load('metadata.npz'); M=D['points']; E=D['edges']; Q=D['equator']; comps=MD['components']
by=defaultdict(list)
for i,e in enumerate(E):by[comps[e[0]]].append(i)
q=Q.astype('f').T.copy()
for axis in range(4):
 B=(M[:,24+axis]!=0); idx=np.flatnonzero(B)
 if axis==0: matched=int(MD['marked'].sum())
 else:
  R=[]; C=[]
  for j in range(0,len(idx),128):
   r,c=np.nonzero(M[idx[j:j+128],:24].astype('f')@q==64)
   R.append(r+j); C.append(c)
  G=csr_matrix((np.ones(sum(map(len,R)),dtype='b'),(np.concatenate(R),np.concatenate(C))),shape=(len(idx),len(Q)))
  P=maximum_bipartite_matching(G,perm_type='column')
  good=P>=0; A=M[idx[good],:24].astype('i'); H=Q[P[good]].astype('i')
  assert np.all((A*H).sum(1)==64) and len(set(P[good]))==good.sum()
  matched=int(good.sum())
 assert matched==len(idx)
 exact=0; generous=0; patterns=Counter()
 for ed in by.values():
  es=[set(map(int,p)) for p in E[ed]]
  A=[j for j,i in enumerate(ed) if B[i]]; N=[j for j,i in enumerate(ed) if not B[i]]
  if len(ed)!=4:
   generous+=2*min(len(A),len(set.union(*[es[j] for j in A]))//2) if A else 0
   continue
  best=0
  for k in range(1,len(A)+1):
   for j in combinations(A,k):
    J=set.union(*[es[x] for x in j])
    if len(J)!=2*k: continue
    z=2*k-sum(bool(J&es[x]) for x in N)
    best=max(best,z)
  exact+=best
  patterns[(len(A),best)]+=1
 base=223528-len(idx)-matched
 print(axis,'projected pair gate',base,'affected',len(idx),'matched',matched,'four-cycles gain',exact,'other generous',generous,'bound',base+exact+generous,'patterns',dict(patterns),flush=True)
from collections import Counter, defaultdict
from itertools import product
import numpy as np
D=np.load('edgegate.npz'); MD=np.load('metadata.npz')
M=D['points'].astype('i'); E=D['edges']; O=D['roots'].astype('i'); comps=MD['components']; by=defaultdict(list)
for i,e in enumerate(E): by[comps[e[0]]].append(i)
def variants(i,axis):
 v=M[i]; w=np.delete(v,24+axis); z=np.r_[w[:24],-w[24:]]; u=np.zeros(27,dtype=np.int32)
 if v[24+axis]==0:
  return [[],[(4*w,u)],[(4*z,u)],[(4*w,u),(4*z,u)]]
 p=O[E[i,0]]-O[E[i,1]]
 b=np.r_[p,[0,0,0]].astype('i')
 return [[],[(4*w,b)],[(4*w,-b)],[(4*z,b)],[(4*z,-b)],[(4*w,b),(4*z,-b)],[(4*w,-b),(4*z,b)]]
def isok(x,y):
 A,B=x; C,D=y
 L=int(A@C+2*(B@D)); R=int(A@D+B@C); S=1024-L
 if R==0: return S>=0
 if R>0: return S>=0 and 2*R*R<=S*S
 return S>=0 or 2*R*R>=S*S
def cycle(ed,axis):
 V=[variants(i,axis) for i in ed]
 es=[set(map(int,p)) for p in E[ed]]
 av=[M[i,24+axis]!=0 for i in ed]
 W={}
 for j in range(4):
  for k in range(j):
   incident=bool(es[j]&es[k])
   for x,xv in enumerate(V[j]):
    for y,yv in enumerate(V[k]):
     if incident and len(xv)==len(yv)==2 and (av[j] or av[k]):
      W[j,k,x,y]=False
     else: W[j,k,x,y]=all(isok(a,b) for a,b in product(xv,yv))
 best=0
 for ch in product(*(range(len(z)) for z in V)):
  z=sum(len(V[l][c]) for l,c in enumerate(ch))
  if z<=best:continue
  if all(W[j,k,ch[j],ch[k]] for j in range(4) for k in range(j)):best=z
 return best
expected=[202816,202696,202592,202712]
for ax in range(4):
 n1=0;n2=0; patterns=Counter()
 for ed in by.values():
  nb=sum(M[i,24+ax]==0 for i in ed)
  if len(ed)!=4:
   A=[i for i in ed if M[i,24+ax]!=0]
   n2+=2*nb+2*len(A)
  else:
   out=cycle(ed,ax)
   n1+=out;patterns[(4-nb,out)]+=1
 assert 172328+n1+n2==expected[ax]
 print(ax,'component bound',172328+n1+n2,'four-cycle',n1,'other generous',n2,'pattern',dict(patterns),flush=True)
