"""Rebuild the two-point, squared-projection-96 fibres left intact by Takhanov."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-coupled-rebuild-20261204'))
from native import load,OCTAD

R2=np.sqrt(128.)
W2=np.sqrt(96.)
J=np.setdiff1d(np.arange(24),OCTAD)
K=np.r_[OCTAD,24,25,26]
PI,PJ=np.triu_indices(3,1)

def unit(x):
    return x/np.linalg.norm(x,axis=1,keepdims=True)

def initialize():
    global X,FIB,WP,R,B,C,AI,SH,LOOK
    SH,X,_,_=load(27,None)
    ids=np.flatnonzero(((X[:,J].astype('i4')**2).sum(1)==96)&(X[:,24:]==0).all(1))
    w,inv,sizes=np.unique(X[ids][:,J],axis=0,return_inverse=True,return_counts=True)
    assert w.shape==(61440,16) and np.all(sizes==2)
    FIB=ids[np.argsort(inv,kind='stable')].reshape(-1,2)
    WP=w
    assert np.all(X[FIB[:,0]][:,K]==-X[FIB[:,1]][:,K])
    B=np.ascontiguousarray(X[:,J].astype('f').T)
    C,AI=np.unique(X[:,K],axis=0,return_inverse=True)
    LOOK=np.arange(len(X))

def normals(group,opened):
    omit=FIB[group]
    w=WP[group].astype('f')
    raw=(w@B).astype('i2')
    keep=np.ones(len(X),bool);keep[omit]=False
    if len(opened):
        keep[opened]=False
    table=np.full(len(C),-300,dtype='i2')
    np.maximum.at(table,AI[keep],raw[keep])
    mask=table>=-128
    Q=np.c_[table[mask]/W2,C[mask]]/R2
    return Q[(Q*Q).sum(1)>.25+1e-12],omit

def get_exact_index(group,Y):
    V=np.zeros((len(Y),27))
    V[:,J]=Y[:,:1]*WP[group]/W2
    V[:,K]=Y[:,1:]
    return V

def solve(job):
    group,seed,attempts,iterations,out=job
    rng=np.random.default_rng(seed)
    F,omit=normals(group,[])
    u=X[omit[0],K].astype('f8')/np.sqrt(32.)
    best=1.;win=None
    def loss(flat,N,rank,coeff,target):
        Z=flat.reshape(3,12)
        scale=np.linalg.norm(Z,axis=1,keepdims=True)
        Y=Z/scale
        q=np.maximum((Y@Y.T)[PI,PJ]-.5+target,0.)
        H=np.zeros((3,3));H[PI,PJ]=q*(1.+coeff*q**(rank-2))
        H+=H.T
        f=np.maximum(Y@N.T-.5+target,0.)
        e=np.sum(q*q*(1.+2*coeff/rank*q**(rank-2)))+np.sum(f*f*(1.+2*coeff/rank*f**(rank-2)))
        M=2*(H@Y+(f*(1.+coeff*f**(rank-2)))@N)
        return e,((M-(Y*M).sum(1,keepdims=True)*Y)/scale).ravel()
    for attempt in range(attempts):
        v=np.zeros(11);v[8:]=rng.normal(size=3)
        v/=np.linalg.norm(v)
        if attempt%4<=1:
            w=u.copy()
        else:
            w=rng.normal(size=11);w-=w@v*v;w/=np.linalg.norm(w)
        theta=rng.uniform(-np.pi,np.pi)+2*np.pi*np.arange(3)/3
        trine=np.cos(theta)[:,None]*v+np.sin(theta)[:,None]*w
        if attempt%5==1 and win is not None:
            S=unit(win+rng.normal(0,.035,win.shape))
        else:
            a=rng.uniform(.77,.85)
            S=np.c_[np.full(3,a),trine*np.sqrt(1-a*a)]
        bound=[(.33,None)]+[(None,None)]*11
        for turn in range(2):
            N=F[(S@F.T).max(0)>.40-.04*turn]
            fit=minimize(loss,S.ravel(),args=(N,4,300.0 if attempt%3==0 else 2100.,1e-5),jac=True,
                         bounds=bound*3,method='L-BFGS-B',options=dict(maxiter=iterations,gtol=4e-9,ftol=1e-16,maxcor=14))
            S=unit(fit.x.reshape(3,12))
            pe=(S@F.T).max()
            pp=(S@S.T)[PI,PJ].max()
            peak=max(pe,pp)
            if peak<best:
                best=peak;win=S.copy();be=pe;bp=pp
        if best<.5-2e-8: break
    if best<.54:
        V=get_exact_index(group,win)
        assert np.allclose((V*V).sum(1),1)
        np.savez_compressed(out/f'steep_{group}_{seed}.npz',new=V,drop=omit,peak=best)
    return dict(group=group,seed=seed,peak=float(best),exterior=float(be),peer=float(bp),
                norms=len(F),latitude=win[:,0].tolist(),parents=omit.tolist())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('output',type=Path);p.add_argument('--count',type=int,default=300)
    p.add_argument('--seed',type=int,default=4487);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--attempts',type=int,default=16);p.add_argument('--iterations',type=int,default=280)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    initialize()
    rng=np.random.default_rng(a.seed)
    ids=rng.choice(len(WP),a.count,replace=False)
    jobs=[(int(i),int(rng.integers(1<<32)),a.attempts,a.iterations,a.output) for i in ids]
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(solve,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
