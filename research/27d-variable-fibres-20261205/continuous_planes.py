"""Smooth three-dimensional rotations of orthogonal midpoint components."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
from axial_recolour import build

@njit(cache=True)
def rotated(F,U):
    n=len(F)
    q=np.zeros_like(F)
    rt=np.zeros((n,2,3))
    inv=np.empty(n)
    for i in range(n):
        inv[i]=1./np.sqrt((F[i]**2).sum())
        q[i]=F[i]*inv[i]
        w,x,y,z=q[i]
        for j in range(2):
            a,b,c=U[i,j]
            h=x*a+y*b+z*c
            tt=w*w-x*x-y*y-z*z
            rt[i,j,0]=tt*a+2*x*h+2*w*(y*c-z*b)
            rt[i,j,1]=tt*b+2*y*h+2*w*(z*a-x*c)
            rt[i,j,2]=tt*c+2*z*h+2*w*(x*b-y*a)
    return rt,q,inv

@njit(cache=True)
def objective(flat,U,ea,eb,threshold,cap,kappa,reg):
    Z=flat.reshape(len(U),4)
    T,Q,inv=rotated(Z,U)
    A=T.reshape(len(U)*2,3)
    GA=np.zeros_like(A)
    g=np.zeros_like(Q)
    value=0.
    for ix in range(len(ea)):
        i,j=ea[ix],eb[ix]
        d=A[i,0]*A[j,0]+A[i,1]*A[j,1]+A[i,2]*A[j,2]
        c=abs(d)-threshold[ix]+2e-7
        if c<=0.:continue
        f=(kappa*c)**4
        value+=c*c*(1+f)
        w=2*c*(1+3*f)*(1. if d>0 else -1.)
        for k in range(3):
            GA[i,k]+=w*A[j,k];GA[j,k]+=w*A[i,k]
    for i in range(len(A)):
        for k in range(3):
            d=A[i,k]
            c=abs(d)-cap[i,k]+2e-7
            if c<=0.:continue
            f=(kappa*c)**4
            value+=c*c*(1+f)
            GA[i,k]+=2*c*(1+3*f)*(1. if d>0. else -1.)
    GT=GA.reshape(T.shape)
    for i in range(len(U)):
        w,x,y,z=Q[i]
        for j in range(2):
            a,b,c=U[i,j]
            A,B,C=GT[i,j]
            tg=A*a+B*b+C*c; ug=A*x+B*y+C*z; ut=a*x+b*y+c*z
            gx=y*c-z*b;gy=z*a-x*c;gz=x*b-y*a
            g[i,0]+=2*w*tg+2*(A*gx+B*gy+C*gz)
            g[i,1]+=2*(-x*tg+ut*A+ug*a+w*(b*C-c*B))
            g[i,2]+=2*(-y*tg+ut*B+ug*b+w*(c*A-a*C))
            g[i,3]+=2*(-z*tg+ut*C+ug*c+w*(a*B-b*A))
        value+=reg*(1-Q[i,0]*Q[i,0])
        g[i,0]-=2*reg*Q[i,0]
        d=(g[i]*Q[i]).sum()
        g[i]=(g[i]-d*Q[i])*inv[i]
    return value,g.ravel()

def setup(a):
    global C,CP,SIDE,ARMS,U,EA,EB,LIM,TA,PORT,FRAMES,BD,AX,OUT,Z
    AX=a.axis
    OUT=a.output
    Z=np.load(a.phases);T=Z['tail']
    C,CP,SIDE,old,_=build(Z)
    ARMS=2*CP+SIDE
    U=np.zeros((len(old)*2,3))
    first=T[np.arange(len(T)),np.argmax(T!=0,axis=1)]
    U[ARMS]=np.where(first[:,None]<0,-T,T)/np.sqrt(32)
    U=U.reshape(-1,2,3)
    assert np.allclose((U[:,0]*U[:,1]).sum(1),0)
    rr,ss,dd=[Z[k] for k in ('i','j','d')]
    take=(CP[rr]!=CP[ss])
    rr,ss,dd=rr[take],ss[take],dd[take]
    low=np.minimum(ARMS[rr],ARMS[ss]);high=np.maximum(ARMS[rr],ARMS[ss])
    code=low.astype('i8')*(len(old)*2)+high
    uv,inv=np.unique(code,return_inverse=True)
    best=np.zeros(len(uv),dtype='i2');np.maximum.at(best,inv,dd)
    EA,EB=uv//(2*len(old)),uv%(2*len(old))
    LIM=(64-best)/32
    O=Z['base'][Z['guards']]
    TA=[]
    for k in range(3):
        t=np.zeros(3);t[k]=8
        pick=np.all(O[:,24:]==t,axis=1)
        assert pick.sum()==48
        n=(C.astype('f')@O[pick,:24].astype('f').T).max(1)
        m=np.full(2*len(old),-128,dtype='f8')
        np.maximum.at(m,ARMS,n)
        TA.append(m)
    PORT=np.array(TA).T
    BD=np.load(a.axial)['body']
    f=np.load(a.frames)
    assert int(f['axis'])==AX
    FRAMES=list(zip(f['donor_idx'],f['frame']))

def choices():
    t0=np.zeros((6,2,3))
    for k in range(3):
        ii=np.setdiff1d(np.arange(3),[k])
        for h in range(2):
            t0[2*k+h,0,ii]=[1,-1 if h else 1]
            t0[2*k+h,1,ii]=[1, 1 if h else -1]
    return t0/np.sqrt(2.)

def make_init(cap,rng,kind):
    N=len(U)
    S=np.zeros((N,4));S[:,0]=1.
    C=cap.reshape(N,2,3)
    if kind%3==0:
        return S
    cand=choices()
    c=np.maximum(np.abs(cand[None,:,:,:])-C[:,None,:,:],0)
    stock=np.maximum(np.abs(U)-C,0).sum(axis=(1,2))
    price=c.sum(axis=(2,3))+.11*(1-np.abs(U[:,None,:,:]*cand).sum(axis=(2,3)))
    ids=np.argmin(price+rng.uniform(0,.01,price.shape),axis=1)
    since=np.flatnonzero(stock>np.min(price,axis=1)+.15)
    for j in since:
        x=U[j];y=cand[ids[j]]
        x0=np.r_[x,np.cross(x[0],x[1])[None,:]]
        y0=np.r_[y,np.cross(y[0],y[1])[None,:]]
        M=y0.T@x0
        quaternion=Rotation.from_matrix(M).as_quat()
        S[j]=np.roll(quaternion,1)
    if kind%3==2:
        S+=rng.normal(0,.021,S.shape)
    return S

def one(job):
    rank,ix,iters,seed=job
    rng=np.random.default_rng(seed)
    b,F=FRAMES[ix]
    bd=BD[b]
    h=np.abs(C.astype('f')@F.astype('f').T).max(1)
    pp=(C.astype('f')@bd.astype('f')).astype('i2')
    m=np.full(len(U)*2,-128,dtype='f8')
    v=np.full(len(U)*2,-128,dtype='f8')
    np.maximum.at(m,ARMS,h)
    np.maximum.at(v,ARMS,pp)
    col=PORT.copy();col[:,AX]=m
    cap=np.minimum((64-col)/(8*np.sqrt(32.)),1.)
    cap[:,AX]=np.minimum(cap[:,AX],(64-v)/32)
    assert cap.min()>=0
    S=make_init(cap,rng,rank)
    before=np.maximum(np.abs(U.reshape(-1,3))-cap,0.)
    # Freeze abundant distant groups initially, then grow along the
    # whole compression graph as active interfaces are encountered.
    best=1.
    for j,k in enumerate([8.,16.,31.,52.,64.]):
        with np.errstate(over='raise',invalid='raise'):
            op=minimize(objective,S.ravel(),args=(U,EA,EB,LIM,cap,k,1e-8),jac=True,
                        method='L-BFGS-B',options=dict(maxiter=iters,maxcor=14,gtol=7e-9,ftol=3e-16))
        S=op.x.reshape(len(U),4);S/=np.linalg.norm(S,axis=1,keepdims=True)
        ta=rotated(S,U)[0].reshape(-1,3)
        pc=np.max(np.abs(ta)-cap)
        pp=np.max(np.abs(np.einsum('ij,ij->i',ta[EA],ta[EB]))-LIM)
        m=max(.25*pp,.25*pc)
        print(json.dumps(dict(job=rank,frame=ix,donor=int(b),step=j,dot_excess=float(m),
                              peer=float(pp),caps=float(pc),loss=float(op.fun),
                              starting=int(np.count_nonzero(before.max(1)>1e-12)))),flush=True)
        if m<best:
            best=m
            np.savez_compressed(OUT/f'continuous{rank}.npz',arms=ta,rotation=S,phase_tail=ta[ARMS],
                                head=F,axis=AX,body=bd,dot_excess=m)
        if m<-2e-9:break
    return dict(job=rank,best=float(best))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path);p.add_argument('frames',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--axis',type=int,required=True)
    p.add_argument('--workers',type=int,default=10);p.add_argument('--samples',type=int,default=16)
    p.add_argument('--iters',type=int,default=240)
    a=p.parse_args()
    a.output.mkdir(exist_ok=True,parents=True)
    setup(a)
    F=C.astype('f')
    ranking=[]
    mask=np.abs(Z['tail'][:,AX])!=0
    for i,(b,h) in enumerate(FRAMES):
        m=np.abs(F@h.astype('f').T).max(1)
        u=F@BD[b].astype('f')
        violation=np.maximum(m+32*mask-64,0.)
        obs=np.maximum(u+np.sqrt(512)*mask-64,0.)
        rank=np.sum(violation**2)+30*np.sum(obs**2)
        ranking.append((float(rank),i))
    ranking.sort()
    needs=[]
    seen=set()
    for _,i in ranking:
        donor=int(FRAMES[i][0])
        if donor in seen:continue
        seen.add(donor)
        needs.append(i)
    print(json.dumps(dict(groups=len(U),arms=2*len(U),unique_selected=len(needs),interfaces=len(EA))),flush=True)
    jobs=[(i,r,a.iters,7911+i) for i,r in enumerate(needs[:a.samples])]
    import multiprocessing as mp
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as pool:
        for record in pool.map(one,jobs):
            print(json.dumps(record),flush=True)

if __name__=='__main__':main()
