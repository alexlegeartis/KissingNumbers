"""Enumerate body-safe deleted chords and test new axial midpoint tails."""
import argparse
from itertools import product
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--keep',type=int,default=12800)
    a=p.parse_args()
    zz=np.load(a.phases);X=zz['base'];L=zz['shell'];C=zz['body'];T=zz['tail']
    comp=zz['comp56']
    with checked_archive('d27_certificate.npz') as z:
        drop=z['deleted_leech_indices'];A=z['added_integer']
        ix=np.full(len(L),-1,dtype='i4');ix[drop]=np.arange(len(drop))
        E=ix[np.unique(np.sort(z['midpoint_endpoints'],axis=1),axis=0)]
        assert E.min()>=0 and len(E)==len(drop)
    H=L[drop]
    adj=np.array([j for i,j in sorted(list(map(tuple,E))+[(v,u) for u,v in E])],dtype='i4').reshape(-1,2)
    assert np.all(np.bincount(E.ravel(),minlength=len(H))==2)
    D=H.astype('f')
    edges=[]
    total_unused=0
    for i in range(0,len(H),256):
        r,s=np.where(D[i:i+256]@D[i:].T==64);r+=i;s+=i
        keep=(r<s)&~(adj[r]==s[:,None]).any(1)
        r,s=r[keep],s[keep]
        first=np.einsum('ijk,ik->ij',H[adj[r]],H[s]).max(1)
        second=np.einsum('ijk,ik->ij',H[adj[s]],H[r]).max(1)
        total_unused+=len(r)
        keep=(first==0)&(second==0)
        admissible=(64-first.astype('i8'))*(64-second)>=4096
        assert np.array_equal(admissible,keep)
        edges.append(np.stack((drop[r[keep]],drop[s[keep]]),axis=1))
    edges=np.concatenate(edges)
    assert total_unused==2953318 and len(edges)==186726
    print(json.dumps(dict(unused_chords=total_unused,midpoints_passing_body_gate=len(edges))),flush=True)
    B=(L[edges[:,0]]+L[edges[:,1]])//2
    assert np.all((B.astype('i8')**2).sum(1)==96)
    unique,idx=np.unique(B,axis=0,return_index=True)
    B=unique;edges=edges[idx]
    t0=np.abs(T)>0
    Cf=np.ascontiguousarray(C.astype('f').T)
    counts=np.empty((len(B),3),dtype='i2')
    hcnt=np.empty_like(counts)
    blocks=[]
    for k in range(3):
        t=np.zeros(3);t[k]=8
        H=X[(X[:,24:]==t).all(1),:24].astype('f')
        assert len(H)==48
        hcnt[:,k]=(B.astype('f')@H.T>18).sum(1)
    for i in range(0,len(B),448):
        dots=B[i:i+448].astype('f')@Cf
        assert dots.max()<=64
        forced=dots>=48  # Exact: 48+16sqrt(2)>64 but 40+16sqrt(2)<64.
        for k in range(3):
            counts[i:i+len(dots),k]=forced[:,t0[:,k]].sum(1)
    for k in range(3):
        hist=np.unique(counts[:,k],return_counts=True)
        print(json.dumps(dict(axis=k,bodies=len(B),free_mid=int(np.count_nonzero(counts[:,k]==0)),
                              least_price=int(counts[:,k].min()),price12=int((counts[:,k]<=12).sum()),
                              head_range=[int(hcnt[:,k].min()),int(hcnt[:,k].max())],
                              histogram=list(zip(hist[0].tolist(),hist[1].tolist())))),flush=True)
    np.savez_compressed(a.output,body=B,edges=edges,mid_price=counts,head_price=hcnt)

if __name__=='__main__':main()
