"""Build the exact 27D projection graph and its pinned and clean stocks."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load,classify
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive


def key(a):return np.ascontiguousarray(a,dtype='i2').view(f'V{a.shape[1]*2}').ravel()


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('output',type=Path);a=p.parse_args()
    S,X,_,_=load(27,None);J,K,W,A,L,E,active,_=classify(S,X);I=K[:8]
    W=W.reshape(-1,16);wkey=key(W);order=np.argsort(wkey);refs=wkey[order]
    Q=(S[:,J].astype('i4')**2).sum(1);near=Q==64;heavy=Q==96
    with checked_archive('d27_certificate.npz') as z:
        added=z['added_integer'][z['midpoint_rows']];e=z['midpoint_endpoints'];inside=(added[:,J]**2).sum(1)==64
        omitted=np.zeros(len(S),bool);omitted[e[inside].ravel()]=True
        assert inside.sum()==25088 and omitted.sum()==12544
    RN=np.r_[np.pad(S[near&~omitted],((0,0),(0,3))),added[inside]].astype('i2')
    poles=X[(X[:,:24]==0).all(1)];floor=np.r_[np.pad(S[heavy|(Q==128)],((0,0),(0,3))),poles]
    assert len(RN)==81664 and len(floor)==127212
    loc=order[np.searchsorted(refs,key(RN[:,J]))];assert np.array_equal(W[loc],RN[:,J])
    q=key(X[:,J]);wpos=np.minimum(len(W)-1,np.searchsorted(refs,q));xp=np.where((L>=0)&(refs[wpos]==q),order[wpos],-1)
    assert np.all(xp[xp>=0]//32==L[xp>=0])
    source_native=(xp>=0)
    O=S[heavy];h,inv=np.unique(O[:,I],return_inverse=True,axis=0);assert len(h)==240
    q=np.ascontiguousarray(O[:,J].astype('f').T);table=np.full((len(W),len(h)),-128,dtype='i1')
    for i in range(0,len(W),80):
        d=(W[i:i+80].astype('f')@q).astype('i1')
        for j,r in enumerate(d):np.maximum.at(table[i+j],inv,r)
    assert table.max()==48
    G=(W.astype('f')@W.astype('f').T).astype('i1');assert G.max()==64
    bases=[]
    for a0 in A:
        u=np.eye(11,dtype='i2')*8;u[:8,:8]=[v for v in a0 if v[np.flatnonzero(v)[0]]>0];assert np.array_equal(u@u.T,64*np.eye(11))
        bases.append(u)
    print(json.dumps(dict(sites=len(W),classes=135,stock=len(X),clean=len(RN)+len(floor),
                          native_rows=int(source_native.sum()),strong_degree=int((G==32).sum(1).max()),
                          active_classes=len(active),dense=int(heavy.sum()))),flush=True)
    np.savez_compressed(a.output,base=X,shell=S,clean_native=RN,clean_floor=floor,clean_site=loc,
                        old_site=xp,projection=W,frames=np.asarray(bases),graph=G,heavy_max=table,heavy_resid=h,
                        heavy_rows=O,J=J,K=K,poles=poles,active=active)


if __name__=='__main__':main()
