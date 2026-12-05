"""Append exact sqrt(2)-coordinate axis splits across the three octads."""
import argparse
import importlib.util
from pathlib import Path
import numpy as np
from numba import njit, prange

HERE=Path(__file__).resolve().parent


@njit
def safe(A,B):
    # A+B sqrt(2) <= 0. Check signs before squaring.
    if B==0:
        return A<=0
    if B>0:
        return A<0 and 2*B*B<=A*A
    return A<=0 or 2*B*B>=A*A


@njit
def compatible(w,u,k,v,z,l):
    ab=0;uz=0;uv=0;wz=0
    for i in range(24):
        ab+=int(w[i])*int(v[i])
        uz+=int(u[i])*int(z[i])
        uv+=int(u[i])*int(v[i])
        wz+=int(w[i])*int(z[i])
    ab=2*(ab+(32 if k==l else 0)-64)
    for s in (-1,1):
        for t in (-1,1):
            if not safe(ab+s*t*uz,s*uv+t*wz):
                return False
    return True


@njit(parallel=True)
def compatibility_graph(W,F,tag):
    n=len(W)
    out=np.zeros((n,(n+63)//64),dtype=np.uint64)
    for i in prange(n):
        for j in range(n):
            if i>=j:
                continue
            if (tag[i]//3==tag[j]//3 or
                  not compatible(W[i],F[i],tag[i]%3,W[j],F[j],tag[j]%3)):
                out[i,j//64]|=np.uint64(1)<<(j%64)
    return out


@njit
def degrees(M):
    q=np.zeros(len(M),dtype=np.int32)
    for i,row in enumerate(M):
        for k,r in enumerate(row):
            a=r
            while a:
                low=a&(~a+np.uint64(1))
                j=0
                while low>1:
                    low>>=1
                    j+=1
                q[i]+=1
                q[64*k+j]+=1
                a &= a-np.uint64(1)
    return q


@njit
def greedy(M, order, reps, seed):
    np.random.seed(seed)
    n=len(M)
    best=np.empty(0,dtype=np.int32)
    indices=np.arange(n,dtype=np.int32)
    for trial in range(reps):
        active=np.empty(n,dtype=np.int32)
        r=0
        if trial%4==0:
            candidates=order
        elif trial%4==1:
            candidates=np.random.permutation(indices)
        else:
            keys=order.astype(np.float64)+np.random.random(n)*max(8,n/(4+trial%32))
            candidates=order[np.argsort(keys)]
        for i in candidates:
            ok=True
            for b in active[:r]:
                if i<b:
                    m,a=i,b
                else:
                    m,a=b,i
                if (M[m,a//64]>>np.uint64(a%64))&np.uint64(1):
                    ok=False
                    break
            if ok:
                active[r]=i
                r+=1
        if r>len(best):
            best=active[:r].copy()
    return best


def roots_index(W,U,shell):
    shape=len(W)
    x=np.ascontiguousarray(shell,dtype='i2').view('V48').ravel()
    X=np.ascontiguousarray(np.r_[W-U,W+U],dtype='i2').view('V48').ravel()
    a=np.argsort(x)
    idx=a[np.searchsorted(x[a],X)]
    assert np.array_equal(x[idx],X)
    return np.stack((idx[:shape],idx[shape:]),axis=1)


def screen(data, parent):
    X=data['shell']
    W0=data['centres'].reshape(-1,24)
    F=data['frames'].reshape(-1,24)
    W=np.repeat(W0,8,axis=0)
    owner=roots_index(W,F,X)
    O=np.isin(owner,parent['omit']).any(1)
    assert not parent['b'].any()
    A=parent['a']
    B=A[:,:24].astype('f').T.copy()
    T=8*np.abs(A[:,24:]).astype('i2').T
    ids=[]
    for start in range(0,len(F),128):
        part=~O[start:start+128]
        ii=start+np.flatnonzero(part)
        if not len(ii):
            continue
        XW=(W[ii].astype('f')@B).astype('i4')
        XF=np.abs((F[ii].astype('f')@B).astype('i4'))
        gap=64-XW
        cap=2*gap*gap
        okay=gap.min(1)>=0
        for k in range(3):
            use=okay&(((XF+T[k])**2<=cap).all(1))
            ids.extend(3*ii[use]+k)
    return W,F,owner,np.array(ids,dtype='i4')


def export(parent,W,F,E,idx,output):
    k=idx%3
    at=idx//3
    d=np.zeros((len(idx),3),dtype='i2')
    d[np.arange(len(d)),k]=4
    a=np.c_[W[at],np.zeros_like(d)]
    x=np.c_[F[at]//2,d]
    y=np.c_[F[at]//2,-d]
    S=np.r_[a,a,a,a]
    T=np.r_[x,-x,y,-y]
    drop=np.unique(np.r_[parent['omit'],E[at].ravel()])
    assert len(drop)==len(parent['omit'])+2*len(idx)
    AA=np.r_[parent['a'],S]
    BB=np.r_[parent['b'],T]
    count=196560-len(drop)+len(AA)
    assert count==int(parent['count'])+2*len(idx)
    np.savez_compressed(output,a=AA,b=BB,owners=parent['owners'],omit=drop,count=count,radicand=2)
    s=importlib.util.spec_from_file_location('trio_verify',HERE.parent/'26-27-network-fold-20261204'/'verify.py')
    v=importlib.util.module_from_spec(s)
    s.loader.exec_module(v)
    v.verify(output)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('parent',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--screen',type=Path)
    parser.add_argument('--restarts',type=int,default=128)
    parser.add_argument('--cap',type=int,default=16000)
    args=parser.parse_args()
    stock=np.load(args.stock)
    parent=np.load(args.parent)
    W,F,O,idx=screen(stock,parent)
    print('free compatibility with fixed midpoint bank',len(idx),
          'by chart',np.bincount(idx//(3840*8*3),minlength=3).tolist(),flush=True)
    if args.screen:
        np.savez_compressed(args.screen,free=idx)
    if not len(idx):
        return
    if len(idx)>args.cap:
        idx=np.random.default_rng(9523).choice(idx,size=args.cap,replace=False)
    M=compatibility_graph(W[idx//3],F[idx//3],idx)
    deg=degrees(M)
    order=np.argsort(deg).astype('i4')
    select=greedy(M,order,args.restarts,9671)
    print('retained exact modules',len(select),'additional net points',2*len(select),flush=True)
    export(parent,W,F,O,idx[select],args.output)


if __name__=='__main__':
    main()
