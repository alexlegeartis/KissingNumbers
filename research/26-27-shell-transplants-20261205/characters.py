"""Dense Golay rebuild with continuously variable use of arbitrary tail characters.

Keep the sparse and even octad Leech shells. Keep the odd spike orbits
at unmarked coordinates. Rebuild the remaining 4096-row orbits altogether.
The optimizer is numerical; a configuration needs an independent proof.
"""
import argparse
from itertools import combinations, product
import json
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

ROOT=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(ROOT/'common'))
from golay import golay24


def unit(X):
    return X/np.linalg.norm(X,axis=-1,keepdims=True)


def compressed(C, bits, mark, nt, char):
    miss=np.setdiff1d(np.arange(24),mark)
    n=len(miss)
    nrt=np.sqrt(n)
    out=C[:,miss].sum(1).astype('i4')
    sg=1-2*C[:,mark].astype('i2')
    tails=1-2*np.bitwise_count(bits[:,None]&char[None,:]).astype('i2')%4
    assert np.all((tails==1)|(tails==-1))
    v=np.c_[sg,tails]
    def maxima(q, u, first):
        z, inv=np.unique(q[first],axis=0,return_inverse=True)
        val=np.full(len(z),-1000.)
        np.maximum.at(val,inv,u[first])
        return np.c_[val,z].astype('f8')
    G=maxima(v,1-2*out/n,slice(None))
    selfG=maxima(v,1-2*out/n,slice(1,None))
    external=maxima(sg,(n-2*out+np.where(out>0,4,-4))/nrt,slice(None))
    nG=np.c_[external,np.zeros((len(external),nt))]
    rows=[]
    for word in C[C.sum(1)==8]:
        use=np.flatnonzero(word[mark])
        count=8-len(use)
        for ss in product((-1,1), repeat=len(use)):
            remain=count-2*(ss.count(-1)%2)
            if count==0 and remain<0:
                continue
            r=np.zeros(1+len(mark)+nt)
            r[0]=remain/nrt/np.sqrt(2)
            r[1+use]=np.array(ss)/np.sqrt(2)
            rows.append(r)
    for i,j in combinations(range(24),2):
        for p,q in product((-1,1),repeat=2):
            r=np.zeros(1+len(mark)+nt)
            for k, s in [(i,p),(j,q)]:
                where=np.flatnonzero(mark==k)
                if len(where):
                    r[1+where[0]]=np.sqrt(2)*s
                else:
                    r[0]+=np.sqrt(2)*s/nrt
            rows.append(r)
    faces=np.unique(rows,axis=0)
    return G,selfG,nG/np.sqrt(32),faces*.5


def cost(X,G,H,N,F, margin=0., exponent=20., weight=1.):
    """X rows lie on unit sphere; in column 0 use sqrt(unmarked_count)*a."""
    n,d=X.shape
    D=np.linalg.norm(X,axis=1,keepdims=True)
    U=X/D
    i,j=np.triu_indices(n,1)
    P=(U[i]*U[j])@G.T
    Q=(U*U)@H.T
    V=U@N.T
    Z=U@F.T
    def loss(A):
        M=np.maximum(A-.5+margin,0)
        return M, (M*M*(1+(2./3.)*exponent*M)).sum(), 2*M*(1+exponent*M)
    # Only count the worst word in each orbit-pair. When a switch changes
    # the worst word, use the whole tied-gradient average.
    def worst(A,T):
        M,E,W=loss(np.max(A,axis=1,keepdims=True))
        worst_lab=A>=A.max(1,keepdims=True)-1e-11
        return E, ((worst_lab@T)/worst_lab.sum(1,keepdims=True))*W
    e1,gr=worst(P,G)
    e2,ds=worst(Q,H)
    e3,dn=worst(V,N)
    e4,df=worst(Z,F)
    grad=2*U*ds+weight*(dn+df)
    np.add.at(grad,i,gr*U[j]); np.add.at(grad,j,gr*U[i])
    return e1+e2+weight*(e3+e4),((grad-np.sum(grad*U,axis=1,keepdims=True)*U)/D).ravel(),max(P.max(),Q.max(),V.max(),Z.max())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('dimension',type=int,choices=[26,27])
    p.add_argument('output',type=Path)
    p.add_argument('--seed',type=int,default=5)
    p.add_argument('--marks',type=int,default=6)
    p.add_argument('--extra',type=int)
    p.add_argument('--trials',type=int,default=90)
    p.add_argument('--iterations',type=int,default=360)
    a=p.parse_args()
    C=golay24()
    labels=np.arange(len(C),dtype=np.uint16)
    phys=np.sum(C[1<<np.arange(12)].astype('i4')<<np.arange(12)[:,None],axis=0).astype('i4')
    assert np.array_equal(np.bitwise_count(labels[:,None]&phys[None,:])%2,C)
    d=a.dimension; nt=d-24; m=a.marks
    extra=a.extra if a.extra is not None else (2 if d==26 else 4)
    T=m+extra
    rng=np.random.default_rng(a.seed+741591)
    octad=np.flatnonzero(C[C.sum(1)==8][a.seed%759])
    if a.seed%3==0:
        mark=np.sort(rng.choice(24,m,replace=False))
    elif a.seed%3==1:
        mark=np.sort(rng.choice(octad,m,replace=False))
    else:
        subset=rng.choice(octad,m-2,replace=False)
        mark=np.sort(np.r_[subset,rng.choice(np.setdiff1d(np.arange(24),octad),2,replace=False)])
    ref=np.r_[np.sqrt(24-m),np.ones(m),np.zeros(nt)]/np.sqrt(32)
    base=np.repeat(ref[None,:],m,axis=0); base[np.arange(m),1+np.arange(m)]=-3/np.sqrt(32)
    best=1.
    for i in range(a.trials):
        if i%5==0:
            ch=phys[rng.choice(mark,nt,replace=False)]
        elif i%5==1:
            ch=np.bitwise_xor.reduce(phys[rng.choice(mark,(nt,2),replace=True)],axis=1)
        elif i%5==2:
            ch=rng.integers(0,4096,nt)
        elif i%5==3:
            ch=np.r_[phys[rng.choice(mark,nt-1,replace=False)],rng.integers(0,4096)]
        else:
            ch=np.zeros(nt,dtype='i4')
        args=compressed(C,labels,mark,nt,ch)
        assert cost(base,*args)[2]<=.500000001
        Y=np.repeat(ref[None,:],extra,axis=0)
        Y[:,1:]=rng.normal(0,.27,(extra,m+nt))
        if i%3==0:
            Y[:,1:m+1]*=.65
            Y[:,-nt:]*=1.7
        Y=unit(Y)
        X=np.r_[base+rng.normal(0, .057 if i%2 else .13,base.shape),Y]
        if i%7==6:
            X[:,1:]=rng.normal(0,.24,X[:,1:].shape); X[:,0]=np.sqrt(.56)
        bounds=[(1e-4,None) if k%(1+m+nt)==0 else (None,None) for k in range(X.size)]
        def fn(flat):
            e, g, _=cost(flat.reshape(T,-1),*args)
            return e,g
        op=minimize(fn, X.ravel(), jac=True, method='L-BFGS-B', bounds=bounds,
                    options={'maxiter':a.iterations,'ftol':3e-15,'gtol':3e-8,'maxcor':18})
        X=unit(op.x.reshape(T,-1));_,_,peak=cost(X,*args)
        if peak<best:
            best=peak
            rec=dict(seed=a.seed,attempt=i,peak=float(peak),groups=[len(x) for x in args],
                     marks=mark.tolist(),characters=ch.tolist(),loss=float(op.fun),
                     total=196560+4096*extra)
            print(json.dumps(rec),flush=True)
            np.savez_compressed(a.output,prototype=X,mark=mark,ch=ch,peak=peak)
        if peak<=.5+1e-8:
            break

if __name__=='__main__':
    main()
