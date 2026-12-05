"""Fit real tail angles on a shared finite boundary, with actual body interferences."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import math
import multiprocessing as mp
import numpy as np
from scipy.optimize import minimize
from menus import lines, menu
from windows import data


def prepare(folder):
    stock,_,_,warm,_,owner,_=data(folder,'split')
    cut=np.load(folder/'split-windows.npz')
    source=stock['body']
    aux=stock['aux']
    tail=np.concatenate([lines()[menu('split')[warm]].reshape(-1,3),stock['fixed_tail']])
    L=lines().astype('f8')
    L/=np.linalg.norm(L,axis=1)[:,None]
    t=tail/np.linalg.norm(tail,axis=1)[:,None]
    label=(np.abs(t@L.T)).argmax(axis=1)
    assert np.abs(t@L.T).max(1).min()>1-1e-10
    q=np.concatenate([source[:len(warm)].reshape(-1,24),stock['fixed_body']]).astype('f')
    aux_label=[]
    for a in aux:
        y=a[24:].astype('f8')
        aux_label.append(int(np.argmax(np.abs(y@L.T))))
    return source,owner,aux,np.array(aux_label),L,t,label,q,warm,cut


def unit(x):
    return x/np.linalg.norm(x,axis=1)[:,None]


def trial(job):
    source,owner,aux,aux_label,L,t,label,floor,warm,cut=D
    donor,axis,front,seed=job
    rng=np.random.default_rng(seed)
    N=len(warm)
    native=source[donor].astype('f')@floor.T
    weights=(np.maximum(native[:,:4*N].reshape(4,N,4)-32,0)**2).sum((0,2)).astype('f8')
    weights+=rng.random(N)
    choice=np.flatnonzero(cut['node']==donor)
    ix=choice[np.argmin((cut['block'][choice]>=0).sum(1))]
    old=sorted(set(int(j) for j in cut['block'][ix] if j>=0))
    released=sorted(set(old)|set(np.argsort(-weights)[:front].tolist()))
    sites=np.r_[released,donor]
    H=source[sites].reshape(-1,24).astype('f')
    # Clear all selected owners from the equator. Refuse overlaps with fixed cycles.
    matched=np.flatnonzero(np.isin(owner[:N],owner[donor]).any(1))
    if len(matched):
        return None
    ids=np.arange(4*N+256)
    outside=~np.isin(ids//4,released)
    P=(H@floor[outside].T).astype('i2')
    bounds=np.ones((len(H),len(L)),dtype='f8')
    for k in range(len(L)):
        active=label[outside]==k
        if active.any():
            G=P[:,active].max(1)
            bounds[:,k]=np.minimum(bounds[:,k],(64-G)/32)
    G=(H@aux[:,:24].astype('f').T).astype('i2')
    size=np.linalg.norm(aux[:,24:],axis=1)*np.sqrt(32)
    np.minimum.at(bounds.T,aux_label,((64-G)/size).T)
    if bounds.min()<0:
        return None
    G=(H@H.T).astype('i2')
    i,j=np.where(np.triu(G>32,1))
    c=(64-G[i,j])/32
    if c.min()<0:
        return None
    start=np.r_[t[(4*np.array(released,dtype='i4')[:,None]+np.arange(4)).ravel()],
                L[menu('split')[axis]]]
    start=unit(start+rng.normal(0,.015 if seed%2 else .04,start.shape))

    def measure(flat):
        points=unit(flat.reshape(-1,3))
        peer=np.sum(points[i]*points[j],axis=1)
        fixed=points@L.T
        return float(max(np.max(np.abs(peer)-c),np.max(np.abs(fixed)-bounds)))

    def objective(flat):
        X=flat.reshape(-1,3)
        n=np.linalg.norm(X,axis=1)
        y=X/n[:,None]
        peer=np.sum(y[i]*y[j],axis=1)
        fixed=y@L.T
        h=np.maximum(0,np.abs(peer)-c)
        k=np.maximum(0,np.abs(fixed)-bounds)
        # Tighten large conflicts without pushing feasible contacts away.
        hderiv=np.sign(peer)*h*(1+250*h*h)
        kderiv=np.sign(fixed)*k*(1+250*k*k)
        grad=kderiv@L
        for a,b,target in [(i,j,i),(j,i,j)]:
            for d in range(3):
                grad[:,d]+=np.bincount(target,weights=hderiv*y[b,d],minlength=len(y))
        grad=(grad-(grad*y).sum(1)[:,None]*y)/n[:,None]
        return (.5*(np.sum(h*h)+np.sum(k*k))
                +62.5*(np.sum(h**4)+np.sum(k**4))),grad.ravel()
    result=minimize(objective,start.ravel(),jac=True,method='L-BFGS-B',
                    options=dict(maxiter=420,ftol=1e-15,gtol=1e-9,maxcor=14))
    err=measure(result.x)
    if err<0.08:
        np.savez(DEST/f'angle-{donor}-{axis}-{front}-{seed}.npz',sites=sites,
                 tail=unit(result.x.reshape(-1,3)),max_violation=err)
    return donor,int(axis),len(released),err,int(result.nit)


def main():
    global D,DEST
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('folder',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--workers',type=int,default=16)
    a=p.parse_args()
    DEST=a.output
    DEST.mkdir(exist_ok=True,parents=True)
    D=prepare(a.folder)
    c=D[-1]
    bank={}
    for n,s,r in zip(c['node'],c['state'],c['block']):
        cost=(r>=0).sum()
        if n>=len(D[-2]) and cost<=6:
            bank.setdefault(int(n),(int(s),int(cost)))
    jobs=[(n,s,front,1940+n+ci) for n,(s,cost) in bank.items()
          for ci,front in enumerate((16,48,96))]
    print('angular jobs',len(jobs),flush=True)
    best=math.inf
    fitted=0
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as e:
        for report in e.map(trial,jobs):
            if report is None:
                continue
            fitted+=1
            if report[3]<best:
                best=report[3]
                print('best',report,'unit dot',.5+best/4,flush=True)
    print('proposed',len(jobs),'fitted',fitted,'best',best,flush=True)


if __name__=='__main__':
    main()
