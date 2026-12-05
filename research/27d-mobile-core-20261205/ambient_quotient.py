"""Full 27D quotient coordinates with a continuously moving heavy core."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
import json
from pathlib import Path
import multiprocessing as mp
import sys
import numpy as np
from numba import njit
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'27d-boundary-propagation-20261205'))
from reverse import unit
from hinge import parts


@njit(cache=True)
def objective(v,ref,F,B,H,T,gg,ei,ej,pi,pj,PG,nfix,scale,reg,target,peer_weight):
    n=len(ref);X=v[:-1].reshape(n,27).copy();ang=v[-1];c=np.cos(ang);s=np.sin(ang);mag=np.empty(n);g=np.zeros_like(X);ga=0.;f=0.
    for i in range(n):
        mag[i]=np.sqrt(np.dot(X[i],X[i]));X[i]/=mag[i]
        for k in range(27):
            d=X[i,k]-ref[i,k];f+=reg*d*d;g[i,k]=2*reg*d
    for e in range(len(ei)):
        i,j=ei[e],ej[e];x=X[i]
        if j<nfix:
            y=F[j];d=np.dot(x,y)-target
            if d>0:
                h=(scale*d)**4;f+=d*d*(1+h);w=2*d*(1+3*h)
                for k in range(27):g[i,k]+=w*y[k]
        else:
            j-=nfix;y=B[j];h0=H[j];h1=T[j];p=np.dot(x,h0);q=np.dot(x,h1);d=np.dot(x,y)+c*p+s*q-target
            if d>0:
                h=(scale*d)**4;f+=d*d*(1+h);w=2*d*(1+3*h);ga+=w*(-s*p+c*q)
                for k in range(27):g[i,k]+=w*(y[k]+c*h0[k]+s*h1[k])
    for e in range(len(pi)):
        i,j,ig=pi[e],pj[e],PG[e];z=0.
        for k in range(27):z+=X[i,k]*X[j,k]*gg[ig,k]
        d=z-target
        if d>0:
            h=(scale*d)**4;f+=peer_weight*d*d*(1+h);w=peer_weight*2*d*(1+3*h)
            for k in range(27):
                g[i,k]+=w*gg[ig,k]*X[j,k];g[j,k]+=w*gg[ig,k]*X[i,k]
    for i in range(n):
        d=np.dot(X[i],g[i]);g[i]=(g[i]-d*X[i])/mag[i]
    out=np.empty(n*27+1);out[:-1]=g.ravel();out[-1]=ga
    return f,out


def init(a):
    global A,DATA,FRAC,F,M0,HI,TA,PH,X0,SIZES,SITES,NM,I,J_,O,TL
    A=a;DATA=dict(np.load(a.stock));base,I,J_,H,ret=parts(DATA)
    W=np.load(a.warm);PH=np.ascontiguousarray(W['orbit'].astype('f8'));SITES=W['anchors'];SIZES=W['sizes'];X0=W['xyz'][:int(SIZES.sum())]
    if a.follow:
        z=W['angles'];a.angle=2*np.arctan(float(z[1])/int(z[0]))
    if a.axes:axes=a.axes
    else:axes=W['axes']
    NM=np.asarray(axes).reshape(-1,2);O=NM[:,0];TL=NM[:,1];assert np.array_equal(PH[:,I[O]],PH[:,24+TL])
    q=np.flatnonzero(((H==0)|(abs(H)==4)).all(1)&(H[:,np.setdiff1d(np.arange(8),O)]==0).all(1));assert len(q)==2*len(O)*(len(O)-1)
    rm=ret[q].ravel();yes=np.ones(len(base),bool);yes[rm]=False
    if a.drop_poles:yes&=(base[:,:24]!=0).any(1)
    if a.drop_e8:yes&=((base[:,I]**2).sum(1)!=128)
    F=np.ascontiguousarray(base[yes].astype('f8')/np.sqrt(128));FRAC=np.ascontiguousarray(F.astype('f').T)
    M=base[rm].astype('f8')/np.sqrt(128);M0=np.zeros_like(M);HI=np.zeros_like(M);TA=np.zeros_like(M)
    M0[:,J_]=M[:,J_];HI[:,I]=M[:,I];TA[:,24+TL]=M[:,I[O]]
    z=np.empty(0,'i4');objective(np.r_[X0[:1].ravel(),.1],X0[:1],F,M0,HI,TA,PH,z,z,z,z,z,len(F),1.,0.,.5,a.peer_weight)


def fit(k):
    a=A;rng=np.random.default_rng(a.seed+k*6307);n=len(X0)
    X=unit(X0+rng.normal(0,a.noise,X0.shape));ang=np.clip(a.angle+.025*((k%3)-1),a.min_angle,a.max_angle)
    init=np.r_[X.ravel(),ang];l=np.triu_indices(n);good=np.ones((len(PH),len(l[0])),bool);good[0]=l[0]!=l[1]
    saved_peer=np.zeros_like(good);saved=[set() for _ in range(n)];hist=[];best=2.
    cage=a.cage
    bounds=list(zip((X0-cage).ravel(),(X0+cage).ravel()))+[(a.min_angle,a.max_angle)]
    for r in range(a.rounds+1):
        X=unit(init[:-1].reshape(n,27));ang=init[-1];snap=Fraction(float(np.tan(ang/2))).limit_denominator(2400);θ=2*np.arctan(float(snap));M=M0+np.cos(θ)*HI+np.sin(θ)*TA
        pv=((X[None,:,:]*PH[:,None,:])@X.T)[:,l[0],l[1]];saved_peer|=good&(pv>.471);peer=float(pv[good].max());warp=float((X@M.T).max());fix=.0
        for i in range(0,n,32):
            Y=X[i:i+32];Q=(Y.astype('f')@FRAC);R=(Y@M.T);fix=max(fix,float(Q.max()));
            for j in range(len(Y)):
                q=Q[j];hit=np.flatnonzero(q>a.cutoff)
                if len(hit)>a.cuts:hit=hit[np.argpartition(q[hit],-a.cuts)[-a.cuts:]]
                saved[i+j].update(hit.tolist());saved[i+j].update(np.flatnonzero(q>.49999).tolist());saved[i+j].update((len(F)+np.flatnonzero(R[j]>a.cutoff)).tolist())
        high=max(peer,fix,warp);hist.append([r,high,peer,fix,warp,float(θ),sum(map(len,saved)),int(saved_peer.sum())])
        if high<best:
            best=high;tmp=a.output/f'ambient{k:02d}.tmp.npz';np.savez_compressed(tmp,xyz=(X[None,:,:]*PH[:,None,:]).reshape(-1,27),orbit=PH.astype('i2'),
                anchors=SITES,sizes=SIZES,axes=NM.ravel(),angles=[snap.denominator,snap.numerator],singleton=True,
                maxdot=best,keep_bw=False,drop_e8=a.drop_e8,drop_poles=a.drop_poles)
            tmp.replace(a.output/f'ambient{k:02d}.npz')
        if best<.5-2e-7 or r==a.rounds:break
        ix,iy=np.where(saved_peer);u=l[0][iy];v=l[1][iy];a0=np.repeat(np.arange(n,dtype='i4'),list(map(len,saved)));a1=np.array([k for e in saved for k in sorted(e)],dtype='i4')
        temperature=min(a.scale,max(85.,2.2/max(high-.5,.00005))) if a.anneal else a.scale
        out=minimize(objective,init,args=(X0,F,M0,HI,TA,PH,a0,a1,u,v,ix,len(F),temperature,a.reg,.5-a.margin,a.peer_weight),jac=True,
                  method='L-BFGS-B',bounds=bounds,options={'maxiter':a.iters,'gtol':3e-9,'ftol':1e-16,'maxcor':17});init=out.x
    return dict(job=k,peak=best,rows=n*len(PH),fixed=len(F),warp=len(HI),history=hist)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('warm',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--axes',nargs='+',type=int);p.add_argument('--angle',type=float,default=.13);p.add_argument('--min-angle',type=float,default=.055);p.add_argument('--max-angle',type=float,default=.50)
    p.add_argument('--noise',type=float,default=.0006);p.add_argument('--cage',type=float,default=.12);p.add_argument('--reg',type=float,default=5e-8)
    p.add_argument('--trials',type=int,default=8);p.add_argument('--workers',type=int,default=8);p.add_argument('--rounds',type=int,default=9);p.add_argument('--iters',type=int,default=400)
    p.add_argument('--scale',type=float,default=1300.);p.add_argument('--seed',type=int,default=615312);p.add_argument('--cuts',type=int,default=380)
    p.add_argument('--drop-e8',action='store_true');p.add_argument('--drop-poles',action='store_true');p.add_argument('--follow',action='store_true')
    p.add_argument('--anneal',action='store_true')
    p.add_argument('--margin',type=float,default=.00004);p.add_argument('--cutoff',type=float,default=.483)
    p.add_argument('--peer-weight',type=float,default=1.)
    a=p.parse_args();a.output.mkdir(exist_ok=True,parents=True);init(a)
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for q in E.map(fit,range(a.trials)):print(json.dumps(q),flush=True)


if __name__=='__main__':main()
