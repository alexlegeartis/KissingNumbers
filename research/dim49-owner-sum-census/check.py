from pathlib import Path
import io,gzip,hashlib,json,numpy as np,time
root=Path(__file__).resolve().parents[2]
p=root/'verifications/improved/dim49-60-p48-signed-refill/p48_signed_class_lns.npz'
raw=p.read_bytes();assert hashlib.sha256(raw).hexdigest()=='ee848a6940bed96246dd3cdfa9e64eb10abd768757b40f86d7d6f114b1f54480'
patch=(root/'verifications/improved/dim49-joint-signed-exchange/trade.json.gz').read_bytes();assert hashlib.sha256(patch).hexdigest()=='a88a834814f31d844f5ef095d9164640fa201bdf13d289a7fa8c4b553a12ed91'
z=json.loads(gzip.decompress(patch))
Q=np.load(io.BytesIO(raw)); X=Q['points'].astype('i8'); G=Q['gram'].astype('i8')
keep=np.ones(len(X),bool);keep[z['removed_indices']]=False
X=np.r_[X[keep],np.array(z['added'],'i8')];XG=X@G;n=len(X)
assert n==15656 and 48*np.max(abs(XG))*np.max(abs(X))<2**53
D=np.empty((n,n),'i1');Y=X.T.astype('f8')
for i in range(0,n,384):
 a=XG[i:i+384].astype('f8')@Y
 assert np.max(a)<=6 and np.min(a)>=-6 and np.all(np.diag(a[:,i:i+a.shape[0]])==6)
 D[i:i+a.shape[0]]=a
 a[np.arange(a.shape[0]),i+np.arange(a.shape[0])]=0
 assert np.max(a)<=2
print('matrix exact',n,flush=True)
P=np.packbits(D>=1,axis=1)
Q=np.packbits(D>=2,axis=1)
U=np.array([int(i).bit_count() for i in range(256)],dtype='u1')
# Endpoints sum 6+(-2)=4 but do not satisfy the off-diagonal bitset condition. Count EXTERNAL blockers only here.
# First 96 packed bytes (768 owners) commonly reject most. Remaining edges exact.
maxd=48
hist=np.zeros(maxd+1,dtype='i8');edges=0;t=time.monotonic()
for i in range(n):
 js=np.flatnonzero(D[i,i+1:]==-2)+i+1
 edges+=len(js)
 cnt=np.zeros(len(js),'i2')
 for k in range(0,P.shape[1],96):
  if not len(js):break
  s=slice(k,k+96)
  masks=(Q[i,s]&P[js,s])|(P[i,s]&Q[js,s])
  cnt+=U[masks].sum(axis=1,dtype='i2')
  ok=cnt<=maxd
  js=js[ok];cnt=cnt[ok]
 for j,c in zip(js,cnt):
  b=set(np.flatnonzero(D[i].astype('i2')+D[j]>=3).tolist())
  assert len(b)==c+2 and i in b and j in b
  hist[c]+=1
 if (i%2000==0):print('edges',i,edges,'short',hist.tolist(),'sec',time.monotonic()-t,flush=True)
print('filtered',edges,hist.tolist(),flush=True)
assert edges==4092986
assert hist[:29].sum()==0 and hist[29:].tolist()==[1,8,11,32,55,139,307,706,1239,2335,3940,6707,10894,17361,26401,39040,55549,75829,100551,128313]
print("PASS: at least 31 blockers per owner-sum donor, counting its two endpoints")
