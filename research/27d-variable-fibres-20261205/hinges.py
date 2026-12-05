"""Tail-only hinge motion in four-cycles of orthogonality contacts."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize
from axial_recolour import build

@njit(cache=True)
def vrot(w,x,y,z,a,b,c):
    h=x*a+y*b+z*c
    d=w*w-x*x-y*y-z*z
    return (d*a+2*x*h+2*w*(y*c-z*b),
            d*b+2*y*h+2*w*(z*a-x*c),
            d*c+2*z*h+2*w*(x*b-y*a))

@njit(cache=True)
def state(flat,groups,t0,t1,fi):
    n=len(t0);ng=(groups.max()+1)
    Q=flat[:ng*4].reshape(ng,4)
    V=np.empty_like(Q)
    inv=np.empty(ng)
    for i in range(ng):
        inv[i]=1./np.sqrt((Q[i]**2).sum())
        V[i]=Q[i]*inv[i]
    T=np.empty_like(t0)
    B=np.empty_like(t0)
    D=np.zeros_like(t0)
    for i in range(n):
        if fi[i]>=0:
            s=np.sin(flat[ng*4+fi[i]])
            c=np.cos(flat[ng*4+fi[i]])
        else:
            s=0.;c=1.
        for k in range(3):
            B[i,k]=c*t0[i,k]+s*t1[i,k]
            D[i,k]=-s*t0[i,k]+c*t1[i,k]
        w,x,y,z=V[groups[i]]
        a,b,c=B[i]
        p,q,r=vrot(w,x,y,z,a,b,c)
        T[i,0]=p;T[i,1]=q;T[i,2]=r
    return T,B,D,V,inv

@njit(cache=True)
def fn(flat,groups,t0,t1,fi,edges_i,edges_j,lim,cap,pen):
    T,B,D,Q,inv=state(flat,groups,t0,t1,fi)
    F=np.zeros(T.shape)
    out=0.
    for a in range(len(edges_i)):
        i,j=edges_i[a],edges_j[a]
        d=T[i,0]*T[j,0]+T[i,1]*T[j,1]+T[i,2]*T[j,2]
        v=abs(d)-lim[a]+1e-7
        if v>0.:
            pow=(pen*v)**4
            out+=v*v*(1+pow)
            g=(2*v*(1+3*pow))*(1. if d>0 else -1.)
            for k in range(3):
                F[i,k]+=g*T[j,k];F[j,k]+=g*T[i,k]
    for i in range(len(T)):
        for j in range(3):
            d=T[i,j]
            v=abs(d)-cap[i,j]+1e-7
            if v>0.:
                pow=(pen*v)**4
                out+=v*v*(1+pow)
                F[i,j]+=2*v*(1+3*pow)*(1. if d>0 else -1.)
    n=len(Q)
    G=np.zeros(len(flat))
    gg=G[:4*n].reshape(n,4)
    for i in range(len(T)):
        a,b,c=B[i];u,v,z=F[i]
        j=groups[i]
        w,x,y,t=Q[j]
        bdot=u*a+v*b+z*c
        udot=u*x+v*y+z*t
        ut=x*a+y*b+t*c
        gg[j,0]+=2*(w*bdot+u*(y*c-t*b)+v*(t*a-x*c)+z*(x*b-y*a))
        gg[j,1]+=2*(-x*bdot+ut*u+udot*a+w*(b*z-c*v))
        gg[j,2]+=2*(-y*bdot+ut*v+udot*b+w*(c*u-a*z))
        gg[j,3]+=2*(-t*bdot+ut*z+udot*c+w*(a*v-b*u))
        if fi[i]>=0:
            aa,bb,cc=D[i]
            p,q,r=vrot(w,x,y,t,aa,bb,cc)
            G[n*4+fi[i]]=p*u+q*v+r*z
    for i in range(n):
        d=(gg[i]*Q[i]).sum()
        gg[i]=(gg[i]-d*Q[i])*inv[i]
    return out,G

def initialize(a):
    global C,CP,SIDE,NG,E1,E2,LIM,U,OTHER,FRAMES,OUT,AX,B,OLD,N0
    z=np.load(a.phases);OUT=a.output;AX=a.axis
    C,CP,SIDE,base,_=build(z);NG=len(base)
    SOURCE=z['tail'].astype('f8')
    U=SOURCE/np.sqrt(32)
    K,V,z0=[z[t] for t in ('i','j','d')]
    free=z0<64
    E1,E2,LIM=K[free],V[free],(64-z0[free])/32
    assert np.all(z0[~free]==64)
    X=z['base']
    OTHER=[]
    for j in range(3):
        t=np.zeros(3);t[j]=8
        m=X[(X[:,24:]==t).all(1),:24]
        OTHER.append(np.max(C.astype('f')@m.astype('f').T,axis=1))
    OTHER=np.array(OTHER,dtype='f8').T
    f=np.load(a.frames)
    B=np.load(a.axial)['body']
    FRAMES=list(zip(f['donor_idx'],f['frame']))
    N0=np.bincount(CP,minlength=NG)
    OLD=Path(a.start)

def task(item):
    j,oldframe,seed,iters=item
    rng=np.random.default_rng(seed)
    bid,h=FRAMES[oldframe];b=B[bid]
    M=OTHER.copy()
    M[:,AX]=np.max(np.abs(C.astype('f')@h.astype('f').T),axis=1)
    caps=np.minimum((64-M)/(8*np.sqrt(32)),1.)
    caps[:,AX]=np.minimum(caps[:,AX],(64-C.astype('f')@b.astype('f'))/32)
    side=np.zeros(NG,dtype='i2')
    weight=np.maximum(abs(U)-caps,0.).sum(1)
    r=np.zeros((NG,2));np.add.at(r,(CP,SIDE),weight)
    side=np.argmin(r,axis=1).astype('i2')
    if j%3==1:
        side^=1
    elif j%3==2:
        side=np.asarray(rng.integers(0,2,NG),dtype='i2')
    hq=np.zeros((NG,3))
    fixed=SIDE==side[CP]
    hq[CP[fixed]]=U[fixed]
    tang=np.cross(hq[CP],U)
    index=np.full(len(C),-1,dtype='i4')
    spl=~fixed&(N0[CP]==4)
    index[spl]=np.arange(np.count_nonzero(spl),dtype='i4')
    assert np.allclose((tang[spl]*tang[spl]).sum(1),1)
    init=np.zeros((NG,4));init[:,0]=1.
    found=OLD/f'continuous{j//3}.npz'
    if found.is_file() and j%2==0:
        q=np.load(found)
        if np.array_equal(q['body'],b) and np.array_equal(q['head'],h):
            init=q['rotation']
    phi=rng.normal(0,.01,int(spl.sum()))
    xa=np.r_[init.ravel(),phi]
    best=1.
    for step,pen in enumerate([8.,18.,35.,61.]):
        op=minimize(fn,xa,args=(CP,U,tang,index,E1,E2,LIM,caps,pen),jac=True,
                    method='L-BFGS-B',options=dict(maxiter=iters,maxcor=14,gtol=7e-9,ftol=3e-16))
        T,_,_,V,_=state(op.x,CP,U,tang,index)
        xa=np.r_[V.ravel(),op.x[4*NG:]]
        peer=np.abs(np.einsum('ij,ij->i',T[E1],T[E2]))-LIM
        exterior=np.abs(T)-caps
        err=.25*max(peer.max(),exterior.max())
        print(json.dumps(dict(job=j,step=step,body=int(bid),current=float(err),peer=float(peer.max()),guards=float(exterior.max()),
                              loss=float(op.fun),free=int(np.count_nonzero(spl)))),flush=True)
        if err<best:
            best=float(err)
            np.savez_compressed(OUT/f'hinge{j}.npz',tail=T,frame=h,body=b,axis=AX,maximum=.5+best)
    return dict(job=j,best=best)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path);p.add_argument('frames',type=Path)
    p.add_argument('start',type=Path);p.add_argument('output',type=Path);p.add_argument('--axis',type=int,required=True)
    p.add_argument('--workers',type=int,default=10);p.add_argument('--samples',type=int,default=18)
    p.add_argument('--iters',type=int,default=190)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    initialize(a)
    refs={}
    for f in a.start.glob('continuous*.npz'):
        z=np.load(f)
        refs[int(f.stem[10:])]=(float(z['dot_excess']),z['body'],z['head'])
    best=[]
    for idx,(i,k) in enumerate(FRAMES):
        choices=[v for j,(v,b,h) in refs.items() if np.array_equal(h,k) and np.array_equal(b,B[i])]
        if choices:best.append((min(choices),idx))
    best.sort()
    jobs=[]
    for i,(_,r) in enumerate(best[:max(1,a.samples//3)]):
        for j in range(3):
            jobs.append((i*3+j,r,17189+i*7+j,a.iters))
    print(json.dumps(dict(compressed_groups=NG,interfaces=len(E1),starts=len(jobs))),flush=True)
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(task,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
