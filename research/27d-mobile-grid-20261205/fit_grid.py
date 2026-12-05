"""Fit shared light projections of neighboring grids using exact support maxima."""
import argparse
from pathlib import Path
import numpy as np
from numba import njit
from scipy.optimize import minimize


def unit(x):
    return x/np.linalg.norm(x,axis=1)[:,None]


def setup(stock, deck, ids, patch, seed, boundary=False):
    Z=np.load(stock)
    S=Z['shell']
    chart=(ids[0]//15)
    assert all(i//15==chart for i in ids), 'the support quotient uses one heavy block'
    J=np.r_[Z['trio'][chart],np.arange(24,27)]
    I=np.setdiff1d(np.arange(24),J)
    poles=np.array([[x,y,z] for x in (-8,0,8) for y in (-8,0,8)
                    for z in (-8,0,8) if sum(t!=0 for t in (x,y,z))==2],dtype='i2')
    rootmask=np.ones(len(S),dtype=bool)
    original=[];res=[];centre=[];nrow=[];packet=[];sitemap=[];owner=[]
    rng=np.random.default_rng(seed)
    fixed_rows=[]
    choices=None
    if boundary:
        assert len(ids)==2
        first=np.load(deck/f'packet{ids[0]}.npz')
        second=np.load(deck/f'packet{ids[1]}.npz')
        W=first['block'][np.arange(22)[None,:]<first['count'][:,None]]
        K=np.repeat(np.arange(256),first['count'])
        # Choose cheap neighboring sites, including some sites that already
        # fit. Release the literal first-grid sites hit by the imports.
        new=np.argsort(second['interface']+rng.random(256))[:patch]
        Y=second['block'][new][np.arange(22)[None,:]<second['count'][new,None]]
        clash=(W.astype('f')@Y.astype('f').T).max(1)>64
        old=np.unique(K[clash])
        choices=(old,new)
        fixed_rows.append(W[~np.isin(K,old)])
        rootmask[first['old_index'].ravel()]=False
    for k,i in enumerate(ids):
        q=np.load(deck/f'packet{i}.npz')
        if choices is not None:
            select=choices[k]
        elif patch==256:
            select=np.arange(patch)
        elif k==0 or 'interface' not in q.files:
            select=rng.choice(256,patch,replace=False)
        elif seed%2:
            select=np.argsort(q['interface']+rng.random(256))[:patch]
        else:
            select=rng.choice(256,patch,replace=False)
        B=q['block'][select]
        P=np.arange(22)[None,:]<q['count'][select,None]
        rootmask[q['old_index'][select].ravel()]=False
        owner.extend(q['old_index'][select])
        original.extend(B[P])
        res.extend(B[P][:,J])
        sources=B[:,0][:,I]
        assert np.all((sources*sources).sum(1)==64)
        centre.extend(sources)
        counts=q['count'][select]
        nrow.extend(counts)
        packet.extend([i]*len(select))
        sitemap.extend(select.tolist())
    R=np.array(original)
    F=np.concatenate([np.pad(S[rootmask],((0,0),(0,3))),np.pad(poles,((0,0),(24,0))),*fixed_rows])
    assert np.all((R.astype('i8')**2).sum(1)==128)
    V=np.array(res);C=np.array(centre)
    assert np.all((V.astype('i8')**2).sum(1)==64)
    assert np.array_equal(np.repeat(C,nrow,axis=0),R[:,I])
    return dict(raw=R,fixed=F,res=V,centre=C,counts=np.array(nrow),I=I,J=J,
                packet=np.array(packet),site=np.array(sitemap),owner=np.array(owner),
                baseline=197602 if boundary else 196572)


def maxima(data):
    Y,idx=np.unique(data['fixed'][:,data['J']],axis=0,return_inverse=True)
    loc=np.r_[0,np.cumsum(data['counts'])[:-1]]
    R=data['res'].astype('f')
    T=(R@Y.astype('f').T).astype('i2')
    A=np.maximum.reduceat(T,loc,axis=0).astype('f8')/np.sqrt(64*128)
    dot=(R@R.T).astype('i2')
    dot=np.maximum.reduceat(np.maximum.reduceat(dot,loc,axis=0),loc,axis=1)
    Q=dot.astype('f8')/64
    F=data['fixed'][:,data['I']].astype('f8')/np.sqrt(128)
    return F,idx,A,Q


@njit(cache=True)
def objective(x,ref,G,B,H,fi,fj,pi,pj,weight,margin,penalty,aggregate):
    V=x.reshape(-1,17)
    m=len(V)
    Y=np.empty_like(V)
    r=np.empty(m)
    grad=np.zeros_like(V)
    total=0.
    for i in range(m):
        t=0.
        for k in range(17):
            t+=V[i,k]*V[i,k]
        r[i]=1/np.sqrt(t)
        for k in range(17):
            Y[i,k]=V[i,k]*r[i]
            v=Y[i,k]-ref[i,k]
            grad[i,k]=2*penalty*v
            total+=penalty*v*v
        h=1-Y[i,16]*Y[i,16]-.5+margin
        if h>0:
            total+=4*h*h
            grad[i,16]-=16*h*Y[i,16]
    for e in range(len(fi)):
        i,j=fi[e],fj[e]
        dot=H[i,B[j]]*Y[i,16]-.5+margin
        for k in range(16):
            dot+=Y[i,k]*G[j,k]
        if dot>0:
            f=aggregate*dot*dot
            total+=dot*dot*(1.+f)
            c=2*dot*(1.+2.*f)
            for k in range(16):
                grad[i,k]+=c*G[j,k]
            grad[i,16]+=c*H[i,B[j]]
    for e in range(len(pi)):
        i,j=pi[e],pj[e]
        dot=weight[i,j]*Y[i,16]*Y[j,16]-.5+margin
        for k in range(16):
            dot+=Y[i,k]*Y[j,k]
        if dot>0:
            f=aggregate*dot*dot
            total+=dot*dot*(1.+f)
            c=2*dot*(1.+2.*f)
            for k in range(16):
                grad[i,k]+=c*Y[j,k]
                grad[j,k]+=c*Y[i,k]
            grad[i,16]+=c*weight[i,j]*Y[j,16]
            grad[j,16]+=c*weight[i,j]*Y[i,16]
    for i in range(m):
        v=0.
        for k in range(17):
            v+=grad[i,k]*Y[i,k]
        for k in range(17):
            grad[i,k]=(grad[i,k]-v*Y[i,k])*r[i]
    return total,grad.ravel()


@njit(cache=True)
def top_indices(dot,A,B,d,cutoff,cap):
    out=[]
    peak=-2.
    for i in range(len(dot)):
        values=np.empty(cap)
        selected=np.full(cap,-1,dtype=np.int32)
        values.fill(cutoff)
        lo=0
        for j in range(len(B)):
            t=dot[i,j]+A[i,B[j]]*d[i]
            peak=max(peak,t)
            if t<=values[lo]:
                continue
            values[lo]=t
            selected[lo]=j
            lo=np.argmin(values)
        out.append(selected)
    return out,peak


def scan(X,G,Gt,B,H,Q,state,cap):
    f=-2.
    for a in range(0,len(X),24):
        b=min(len(X),a+24)
        prod=np.ascontiguousarray(X[a:b,:16],dtype='f')@Gt
        hot,w=top_indices(prod,H[a:b],B,X[a:b,16],.468,cap)
        f=max(f,w)
        for k,p in enumerate(hot):
            state[a+k].update(int(x) for x in p if x>=0)
    hi=X[:,:16]@X[:,:16].T+Q*X[:,16,None]*X[None,:,16]
    i,j=np.where(np.triu(hi>.437,1))
    peak=float(max(f,hi[np.triu_indices(len(X),1)].max(initial=0),
                   np.max(1-X[:,16]**2)))
    return peak,i.astype('i4'),j.astype('i4')


def expand(data,X):
    g=np.repeat(X,data['counts'],axis=0)
    P=np.zeros((len(g),27))
    P[:,data['I']]=g[:,:16]
    P[:,data['J']]=g[:,16,None]*data['res']/8
    return P


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('packets',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--ids',type=int,nargs='+',default=(0,7))
    parser.add_argument('--patch',type=int,default=256)
    parser.add_argument('--iterations',type=int,default=240)
    parser.add_argument('--rounds',type=int,default=7)
    parser.add_argument('--top',type=int,default=36)
    parser.add_argument('--seed',type=int,default=903)
    parser.add_argument('--penalty',type=float,default=.01)
    parser.add_argument('--margin',type=float,default=1e-5)
    parser.add_argument('--trust',type=float,default=.055)
    parser.add_argument('--window',type=float,default=.22)
    parser.add_argument('--resume',type=Path)
    parser.add_argument('--boundary',action='store_true')
    args=parser.parse_args()
    data=setup(args.stock,args.packets,args.ids,args.patch,args.seed,args.boundary)
    G,B,H,Q=maxima(data)
    Gt=np.ascontiguousarray(G.T,dtype='f')
    start=np.c_[data['centre']/8,np.ones(len(Q))]
    ref=unit(start)
    rng=np.random.default_rng(args.seed)
    start=ref.copy()
    if args.resume:
        with np.load(args.resume) as z:
            assert np.array_equal(z['packet'],data['packet']) and np.array_equal(z['site'],data['site'])
            start=z['projections']
    elif args.seed%4:
        start[:,:16]*=.93
        start[:,:16]+=rng.normal(0,.01,start[:,:16].shape)
        start=unit(start)
    state=[set() for _ in Q]
    best=1.
    limit=np.r_[np.full(16,args.window),.24]
    stable=ref.copy()
    trust=args.trust
    all_i,all_j=np.triu_indices(len(Q),1)
    all_i=all_i.astype('i4');all_j=all_j.astype('i4')
    for k in range(args.rounds+1):
        U=unit(start)
        peak,i,j=scan(U,G,Gt,B,H,Q,state,args.top)
        costs=sum(map(len,state))
        print(k,'peak',round(peak,9),'guard cuts',costs,'site pairs',len(i),
              'rho range',tuple(np.round([U[:,16].min(),U[:,16].max()],7)),flush=True)
        if peak<best:
            best=peak
            stable=U.copy()
            np.savez_compressed(args.output,**data,xyz=expand(data,U),projections=U,peak=best)
        elif k and peak>best+.014:
            trust*=.63
            U=stable
        if peak<.5-2e-6 or k==args.rounds:
            break
        a=np.repeat(np.arange(len(Q),dtype='i4'),[len(p) for p in state])
        b=np.concatenate([np.array(sorted(q),dtype='i4') for q in state])
        low=np.maximum(ref-limit,U-trust)
        high=np.minimum(ref+limit,U+trust)
        low[:,16]=np.maximum(low[:,16],.55)
        high=np.maximum(low,high)
        u=np.minimum(high,np.maximum(low,U))
        bounds=list(zip(low.ravel(),high.ravel()))
        opt=minimize(objective,u.ravel(),args=(ref,G,B,H,a,b,all_i,all_j,Q,args.margin,args.penalty,300.),
                     jac=True,method='L-BFGS-B',bounds=bounds,
                     options=dict(maxiter=args.iterations,ftol=1e-13,gtol=1e-8))
        start=opt.x.reshape(-1,17)


if __name__=='__main__':
    main()
