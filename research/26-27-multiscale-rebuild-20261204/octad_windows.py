import sys,collections,itertools,multiprocessing,json
from pathlib import Path
import numpy as np
import argparse
import paths  # Locate the authenticated native input module.
from native import load

parser = argparse.ArgumentParser(description='Price and exhaust two-mask windows in octad census donors.')
parser.add_argument('dimension', type=int, choices=(26, 27))
parser.add_argument('certificate', type=Path)
parser.add_argument('directories', nargs='+', type=Path)
parser.add_argument('--cap', type=int, default=8)
parser.add_argument('--workers', type=int, default=10)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
if not __debug__ or not 1 <= args.cap <= 12 or not 1 <= args.workers <= 126:
    raise SystemExit('Run with assertions enabled, cap in 1..12 and workers in 1..126.')
D,cap = args.dimension,args.cap
S,X,frac,den=load(D,args.certificate)
NF=len(X)
files=sorted(p for directory in args.directories for p in directory.glob('octad*.npz'))

def scan(p):
 z=np.load(p,allow_pickle=False);v=z['directions'];k=z['support'];
 if not len(v):return []
 U,index=np.unique(X[:,k],axis=0,return_inverse=True);ordering=np.argsort(index);counts=np.bincount(index,minlength=len(U)); cuts=np.r_[0,np.cumsum(counts)];a=(v.astype(np.float32)@U.astype(np.float32).T>64);b=v.astype('i8') @ frac[:,k].T>64*den;
 cost=a@counts+b.sum(1);out=[]
 for i in np.flatnonzero(cost<=cap):
  slots=np.flatnonzero(a[i]);ids=np.r_[*(ordering[cuts[j]:cuts[j+1]] for j in slots),np.flatnonzero(b[i])+NF].astype('i8');
  A=np.zeros(D,dtype='i2');A[k]=v[i];out.append((tuple(A),tuple(sorted(ids.tolist()))));
 return out

with multiprocessing.get_context('fork').Pool(args.workers) as p:
 candidates={}
 for cs in p.imap_unordered(scan,files,chunksize=1):
  for v,k in cs:
   assert candidates.get(v,k)==k;candidates[v]=k
print(D,'candidate cap',cap,'archives',len(files),'distinct new',len(candidates),'tolls',collections.Counter(map(len,candidates.values())),flush=True)
if not candidates:sys.exit(0)
dkeys=sorted({x for t in candidates.values() for x in t});old={k:i for i,k in enumerate(dkeys)}; v=np.array(list(candidates),dtype='i2'); mp={}; by=collections.defaultdict(list); byold=collections.defaultdict(list)
for i,t in enumerate(candidates.values()):
 u=tuple(old[k] for k in t);m=sum(1<<j for j in u);by[m].append(i);mp[m]=u
for m,t in mp.items():
 for x in t:byold[x].append(m)

def collect(m):
 out=[]; s=m
 while s:
  out.extend(by.get(s,()));s=(s-1)&m
 out.extend(by.get(0,()));return out

def search(m):
 ids=collect(m);need=m.bit_count()+1
 if len(ids)<need:return None
 a=v[ids];G=(a@a.T<=64);a0=[int.from_bytes(b,'little') for b in np.packbits(G,axis=1,bitorder='little')]
 def rec(H,k,sol):
  if k==0:return sol
  if H.bit_count()<k:return None
  p=H; order=[];seq=[];cc=0
  while p:
   tr=p;cc+=1
   while tr:
    l=tr&-tr;j=l.bit_length()-1;p^=l;tr^=l;tr&=~a0[j];order.append(j);seq.append(cc)
  for i,q in zip(reversed(order),reversed(seq)):
   if q<k:return None
   yes=rec(H&a0[i],k-1,sol+[ids[i]])
   if yes is not None:return yes
   H^=1<<i
  return None
 s=rec((1<<len(ids))-1,need,[]);
 return None if s is None else (m,s)

def examine(ms):
 for m in ms:
  res=search(m)
  if res is not None:return res

def emit(found):
 m,p=found; rm=[k for j,k in enumerate(dkeys) if m>>j&1];mark=np.ones(NF,bool);fm=np.ones(len(frac),bool);mark[[i for i in rm if i<NF]]=False;fm[[i-NF for i in rm if i>=NF]]=False; new=v[p];out=np.r_[X[mark],new];
 assert len(new)>len(rm)
 assert np.all(new.astype('i8')@X[mark].astype('i8').T<=64)
 assert np.all(new.astype('i8')@frac[fm].T<=64*den[fm]);assert np.all(np.triu(new@new.T,1)<=64)
 size=len(out)+int(fm.sum());print('RECORD CANDIDATE',D,size,'GAIN',len(new)-len(rm),len(new),len(rm),flush=True)
 np.savez_compressed(args.output.with_suffix('.proposal.npz'),points=out,
                     fraction_numerators=frac[fm],fraction_denominators=den[fm],remove=rm,add=new)

W=set(mp)
for vv in byold.values():
 sm=[m for m in vv if m.bit_count()<cap]
 for a,b in itertools.combinations(sm,2):
  m=a|b
  if m.bit_count()<=cap:W.add(m)

orders=sorted(W,key=lambda m:(m.bit_count(),m));print('windows',len(W),flush=True)
with multiprocessing.get_context('fork').Pool(args.workers) as p:
 for i,a in enumerate(p.imap_unordered(examine,[orders[j:j+128] for j in range(0,len(orders),128)])):
  if a is not None:emit(a);break
  if i%500==0:print('checked',i*128,flush=True)
 else:
  result={'dimension':D,'total_blocker_cap':cap,'distinct_donors':len(v),
          'input_archives':len(files),'tested_windows':len(W),'gain':0}
  args.output.write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
  print('no gain in',len(W),'windows',flush=True)
