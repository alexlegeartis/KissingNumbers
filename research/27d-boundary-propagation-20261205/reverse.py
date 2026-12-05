"""Generate and fit the transposed 8D-projection, 19D-residual carrier."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import json
import multiprocessing as mp
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'26-27-shell-transplants-20261205'))
from ambient import unit


def prepare(a):
    z=np.load(a.stock);X=z['base'];S=z['shell'];J=z['J'];I=z['K'][:8];K=np.r_[J,np.arange(24,27)]
    h=(S[:,I].astype('i4')**2).sum(1);native=S[h==64];dense=S[h==32];poles=X[(X[:,:24]==0).all(1)]
    P,ix,inv,rev=np.unique(native[:,I],axis=0,return_index=True,return_inverse=True,return_counts=True);inv=inv.ravel()
    assert len(P)==2160 and (rev==32).all();assert len(dense)==122880
    labels=np.argsort(inv);W=native[labels][:,J].reshape(len(P),32,16);frames=[]
    for U in W:
        z=U[np.arange(len(U)),(U!=0).argmax(1)]>0;r=U[z];assert len(r)==16 and np.array_equal(r@r.T,64*np.eye(16));frames.append(r)
    F=np.r_[np.pad(dense,((0,0),(0,3))),np.pad(S[h==128],((0,0),(0,3))),poles]
    BW=np.pad(S[h==0],((0,0),(0,3)))
    T=np.ascontiguousarray(P.astype('f').T);gram=P.astype('f')@T;np.fill_diagonal(gram,-999)
    g,n=np.unique(gram,return_counts=True)
    hist=dict(zip(map(int,g),map(int,n)))
    print(json.dumps(dict(rows=len(P),old_per_row=32,heavy=len(dense),scaffold=len(F),barnes_wall=len(BW),projection_product_hist=hist)),flush=True)
    np.savez_compressed(a.output,centre=P,frames=frames,floor=F,bw=BW,I=I,K=K,poles=poles)


def init(a):
    global A,DATA,PROJ,FRAME,F,I,K,S,PROJ_H,PROJ_J,NL
    A=a;DATA=np.load(a.source);PROJ=DATA['centre'];FRAME=DATA['frames'];I=DATA['I'];K=DATA['K']
    fix=DATA['floor'];F=np.r_[fix,DATA['bw']] if a.keep_bw else fix
    S=F.astype('f8')/np.sqrt(128.);PROJ_H=np.ascontiguousarray(S[:,I]);PROJ_J=np.ascontiguousarray(S[:,K]);NL=len(F)
    SG=np.sign(PROJ_J[np.arange(NL),(PROJ_J!=0).argmax(1)]);SG[SG==0]=1
    R,INV=np.unique(PROJ_J*SG[:,None],axis=0,return_inverse=True)
    return R,INV.ravel()


def seed_frame(template,n,seed):
    rng=np.random.default_rng(seed)
    if n==20:
        sizes=[6,0]
    elif n==21:sizes=[6,6]
    elif n==22:sizes=[6,6,6]
    else:sizes=[6,6,6]
    rows=[];rngI=rng.permutation(19);lo=0
    for x in sizes:
        if not x:continue
        Q=rng.standard_normal((x,x));Q[:,0]=1;U,_=np.linalg.qr(Q);U=U[:,1:]
        if x==6:
            u=np.zeros((x,19));u[:,rngI[lo:lo+5]]=U*np.sqrt(6/5);rows.extend(u);lo+=5
    for j in rngI[lo:]:
        r=np.zeros(19);r[j]=1.;rows.append(r)
    z=np.array(rows)[:n];assert len(z)<=n
    if len(z)<n:z=np.r_[z,unit(rng.standard_normal((n-len(z),19))) ]
    z[:,:16] = z[:,:16]@template
    return z


def fit(job):
    k,sites,seed=job;a=A;rng=np.random.default_rng(seed);nc=len(sites);r=a.count//2;n=nc*r
    p=np.repeat(np.arange(nc),r);i,j=np.triu_indices(n,1);u,v=p[i],p[j]
    W=PROJ[sites].astype('f8')/8;c=(W@W.T)[u,v]
    Y=unit(np.concatenate([seed_frame(FRAME[x]/8,r,seed+7*x) for x in sites])+rng.normal(0,.045,(n,19)))
    v0=np.r_[Y.ravel(),np.full(n,np.sqrt(a.start/2))]
    bnds=[(None,None)]*(n*19)+[(np.sqrt(a.low/2),np.sqrt(a.high/2))]*n
    base=np.full((len(R),nc),-2.)
    np.maximum.at(base,INV,PROJ_H@W.T)
    active=[set() for _ in range(nc)]

    def coords(y):
        z=y[:n*19].reshape(n,19);norm=np.linalg.norm(z,axis=1);z=z/norm[:,None]
        t=y[n*19:];return z,norm,t,np.sqrt(1-t*t)

    def scan(x):
        z,m,t,b=coords(x);i0=(z@z.T)[i,j]
        pv=c*t[i]*t[j]+abs(i0)*b[i]*b[j]
        maxv=-1.
        for i1 in range(nc):
            sl=slice(i1*r,(i1+1)*r)
            w=base[:,i1][None,:]*t[sl,None]+abs(z[sl]@R.T)*b[sl,None]
            h=w.max(0);maxv=max(maxv,float(h.max()))
            hot=np.flatnonzero(h>.475)
            if len(hot)>a.guard_cap:
                hot=hot[np.argsort(h[hot])[-a.guard_cap:]]
            active[i1].update(hot.tolist())
        return pv,maxv

    best=2.;history=[]
    for turn in range(a.rounds+1):
        peer,ext=scan(v0);val=max(float(peer.max()),ext)
        history.append(dict(maxdot=val,peer=float(peer.max()),guard=ext,active=sum(map(len,active))))
        if val<best:
            best=val;z,m,t,b=coords(v0);Z=np.zeros((n,27));Z[:,I]=W[p]*t[:,None];Z[:,K]=z*b[:,None]
            Q=Z.copy();Q[:,K]*=-1
            np.savez_compressed(a.output/f'row{k}.npz',xyz=np.r_[Z,Q],rows=sites,keep_bw=a.keep_bw,maxdot=best)
        if best<.5-2e-8 or turn==a.rounds:break
        G=[np.array(sorted(f),dtype='i4') for f in active];D=[R[g] for g in G];P=[base[g,i] for i,g in enumerate(G)]
        M=peer>.43;a0,b0=i[M],j[M];cc=c[M]

        def loss(y):
            z,norm,t,b=coords(y);uv=(z@z.T)[a0,b0];s0=np.sign(uv);ud=abs(uv)
            d=cc*t[a0]*t[b0]+ud*b[a0]*b[b0]-.5+.000045;h=np.maximum(d,0);pow=(h*55)**4
            val=np.dot(h*h,1+pow);w=2*h*(1+3*pow)
            A=np.zeros((n,n));A[a0,b0]=w*b[a0]*b[b0]*s0;A+=A.T;g=A@z
            g1=np.bincount(a0,weights=w*(cc*t[b0]-ud*t[a0]*b[b0]/b[a0]),minlength=n)
            g1+=np.bincount(b0,weights=w*(cc*t[a0]-ud*t[b0]*b[a0]/b[b0]),minlength=n)
            for h in range(nc):
                s=slice(h*r,(h+1)*r);l=z[s]@D[h].T;sig=np.sign(l);l=abs(l)
                y=np.maximum(0,t[s,None]*P[h][None,:]+b[s,None]*l-.5+.000045);p=(y*55)**4
                val+=(y*y*(1+p)).sum();u=2*y*(1+3*p)
                g[s]+=(u*b[s,None]*sig)@D[h]
                g1[s]+=(u*(P[h][None,:]-(t[s]/b[s])[:,None]*l)).sum(1)
            g=(g-(g*z).sum(1,keepdims=True)*z)/norm[:,None]
            return val,np.r_[g.ravel(),g1]
        out=minimize(loss,v0,jac=True,method='L-BFGS-B',bounds=bnds,options=dict(maxiter=a.iters,gtol=4e-9,ftol=1e-16,maxcor=14));v0=out.x
    return dict(job=k,rows=sites.tolist(),pack=a.count*nc,bw=bool(a.keep_bw),best=float(best),history=history)


def main():
    global R,INV
    p=argparse.ArgumentParser(description=__doc__);a=p.add_subparsers(dest='mode',required=True)
    q=a.add_parser('prepare');q.add_argument('stock',type=Path);q.add_argument('output',type=Path)
    q=a.add_parser('fit');q.add_argument('source',type=Path);q.add_argument('output',type=Path)
    q.add_argument('--rows',type=int,default=4);q.add_argument('--count',type=int,default=44);q.add_argument('--keep-bw',action='store_true')
    q.add_argument('--strong',action='store_true');q.add_argument('--same-frame',action='store_true');q.add_argument('--neighbor-frame',action='store_true')
    q.add_argument('--trials',type=int,default=12);q.add_argument('--workers',type=int,default=10)
    q.add_argument('--guard-cap',type=int,default=5000);q.add_argument('--rounds',type=int,default=9);q.add_argument('--iters',type=int,default=520)
    q.add_argument('--seed',type=int,default=86137);q.add_argument('--start',type=float,default=.73)
    q.add_argument('--low',type=float,default=.24);q.add_argument('--high',type=float,default=.98)
    a=p.parse_args()
    if a.mode=='prepare':prepare(a);return
    a.output.mkdir(exist_ok=True,parents=True);R,INV=init(a);assert a.count%2==0
    ff=np.array([v[np.lexsort(v.T[::-1])] for v in FRAME])
    _,ids=np.unique(ff,axis=0,return_inverse=True);ids=ids.ravel()
    rng=np.random.default_rng(a.seed);work=[]
    for k in range(a.trials):
        s=[int(rng.integers(len(PROJ)))];v=PROJ@PROJ[s[0]]
        if a.same_frame:
            s=np.flatnonzero(ids==ids[s[0]]);assert a.rows<=len(s)
            work.append((k,rng.choice(s,a.rows,replace=False),a.seed+k*911));continue
        if a.neighbor_frame:
            n=rng.choice(np.flatnonzero(v==48));l=a.rows//2
            X=rng.choice(np.flatnonzero(ids==ids[s[0]]),l,replace=False)
            Y=rng.choice(np.flatnonzero(ids==ids[n]),a.rows-l,replace=False)
            work.append((k,np.r_[X,Y],a.seed+k*911));continue
        if a.strong:
            opts=np.flatnonzero(v==48)
        else:opts=np.flatnonzero(abs(v)<=16)
        q=rng.choice(opts,a.rows-1,replace=False)
        work.append((k,np.r_[s,q],a.seed+k*911))
    with ProcessPoolExecutor(max_workers=a.workers,mp_context=mp.get_context('fork')) as E:
        for w in E.map(fit,work):print(json.dumps(w),flush=True)


if __name__=='__main__':main()
