"""Settle a near fit by exact orbit-priced trades of donors and literal guards."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
import numpy as np
from scipy.optimize import Bounds,LinearConstraint,milp
from scipy.sparse import coo_matrix

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-contracted-seams-20261205'))
from price import blocks
from hinge import make_d3


def key(a):return np.ascontiguousarray(a,dtype='i4').view(f'V{a.shape[1]*4}').ravel()


def orbits(F,g):
    z=key(F);ii=np.argsort(z);keys=z[ii];c=np.arange(len(F));assert len(np.unique(z))==len(F)
    for r in g[1:]:
        x=key(F*r);k=np.searchsorted(keys,x);assert np.array_equal(keys[k],x);c=np.minimum(c,ii[k])
    i,iv,n=np.unique(c,return_inverse=True,return_counts=True);return i,iv.ravel(),n


def floor(db,z):
    raw=db['floor'].astype('i4');I=db['I'];x=np.ones(len(raw),bool)
    if bool(z.get('drop_e8',False)):x&=(raw[:,I]**2).sum(1)!=128
    if bool(z.get('drop_poles',False)):x&=(raw[:,:24]!=0).any(1)
    if 'angles' in z:
        t=z['axes'].reshape(-1,2)
        if int(z['angles'][1])!=0:raw,m,_=make_d3(db,z['angles'],t[:,0],t[:,1])
    if bool(z.get('keep_bw',False)):return np.r_[raw[x],db['bw']]
    return raw[x]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('fit',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--verify',type=Path);p.add_argument('--seconds',type=int,default=80);p.add_argument('--full',action='store_true');a=p.parse_args()
    with np.load(a.fit) as data:z={k:data[k] for k in data.files}
    db=dict(np.load(a.stock));G=z.get('orbit',z.get('phase'));F=floor(db,z)
    Y=np.rint(z['xyz']*100000000).astype('i4') if 'xyz' in z else z['rays'].astype('i4')
    R=Y[:len(Y)//len(G)];n=len(R);assert np.array_equal(Y.reshape(len(G),n,27),R[None,:,:]*G[:,None,:])
    i,iv,ni=orbits(F,G);U,V=blocks(R,F);du,dv=np.unique(np.c_[U,iv[V]],axis=0).T if len(U) else (np.empty(0,'i4'),np.empty(0,'i4'))
    forbid=set();edges=set()
    for k,i0 in enumerate(G):
        l,r=blocks(R*i0[None,:],R)
        for p,q in zip(l.tolist(),r.tolist()):
            if p==q:
                if k:forbid.add(p)
            else:edges.add(tuple(sorted((p,q))))
    live,di=np.unique(dv,return_inverse=True);di=di.ravel();cap=np.ones(n+len(live));cap[list(forbid)]=0
    W=np.r_[np.full(n,-len(G)),ni[live]].astype('f8')
    if not len(du) and not len(edges) and not len(forbid):take=np.arange(n);pay=np.empty(0,dtype='i4');state='exact-untrimmed'
    else:
        L=np.array(sorted(edges),dtype='i4').reshape(-1,2);ne=len(L);nf=len(du);h=np.arange(ne);j=np.arange(ne,ne+nf)
        m=coo_matrix((np.r_[np.ones(2*ne+nf),-np.ones(nf)],(np.r_[h,h,j,j],np.r_[L[:,0],L[:,1],du,n+di])),shape=(ne+nf,len(W))).tocsc()
        p=milp(W,integrality=np.ones(len(W)),bounds=Bounds(np.zeros(len(W)),cap),constraints=LinearConstraint(m,np.full(ne+nf,-np.inf),np.r_[np.ones(ne),np.zeros(nf)]),options={'time_limit':a.seconds})
        assert p.x is not None,p.message
        take=np.flatnonzero(p.x[:n]>.5);paid=live[np.flatnonzero(p.x[n:]>.5)];pay=np.flatnonzero(np.isin(iv,paid));state=p.message
    Q=(R[take][None,:,:]*G[:,None,:]).reshape(-1,27);kept=np.ones(len(F),dtype=bool);kept[pay]=False;Z=np.r_[F[kept],Q];old=int(kept.sum())
    ans=dict(original=len(F),nominal=len(Y),donors=len(Q),deleted=len(pay),overall=len(Z),gain=len(Q)-len(pay),
             representatives=n,core_orbits=len(i),billed_classes=len(live),peer_clashes=len(edges),forbidden_self=len(forbid),state=state)
    if a.verify:
        f=a.output.with_suffix('.bin')
        with f.open('wb') as b:np.array([len(Z),0 if a.full else old],dtype='<i4').tofile(b);Z.astype('<i4').tofile(b)
        p=subprocess.run([a.verify,f],check=True,text=True,capture_output=True);ans['proof']=json.loads(p.stdout);f.unlink()
    ns=np.asarray(z.get('sizes',[n]));assert ns.sum()==n
    counts=np.bincount(np.repeat(np.arange(len(ns)),ns)[take],minlength=len(ns));sites=np.asarray(z.get('anchors',np.full(len(ns),-1)))
    np.savez_compressed(a.output,rays=Q,phase=G,deleted=pay,rep=take,scaffold=old,angles=z.get('angles',np.array([1,0])),axes=z.get('axes',np.empty(0,'i4')),
                        anchors=sites[counts>0],sizes=counts[counts>0],singleton=True,
                        keep_bw=z.get('keep_bw',False),drop_poles=z.get('drop_poles',False),drop_e8=z.get('drop_e8',False),meta=json.dumps(ans))
    print(json.dumps(ans),flush=True)


if __name__=='__main__':main()
