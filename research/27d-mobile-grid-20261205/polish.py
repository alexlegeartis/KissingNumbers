"""Repair a grid fit using a sparse tangent minimax program and fresh guard cuts."""
import argparse
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from fit_grid import unit
from refill import coordinates


def pairs(R,F,Ft,cut,cap):
    i0=[];j0=[]
    peak=-1.
    for i in range(0,len(R),16):
        Z=R[i:i+16]
        H=Z.astype('f')@Ft
        ids=np.argpartition(H,-cap,axis=1)[:,-cap:]
        for j,g in enumerate(ids):
            t=Z[j]@F[g].T
            peak=max(peak,float(t.max()))
            ok=t>cut
            i0.extend([i+j]*ok.sum())
            j0.extend(g[ok])
    G=R@R.T
    i,j=np.where(np.triu(G>cut,1))
    v=G[i,j]
    return max(peak,float(v.max(initial=-1.))),i,j,v,np.array(i0,dtype='i4'),np.array(j0,dtype='i4')


def tangent(X,Y):
    return Y-np.sum(X*Y,axis=1)[:,None]*X


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fit',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--rounds',type=int,default=10)
    parser.add_argument('--cap',type=int,default=12)
    parser.add_argument('--radius',type=float,default=.0016)
    parser.add_argument('--seconds',type=int,default=28)
    parser.add_argument('--free',action='store_true')
    parser.add_argument('--method',choices=('highs-ipm','highs-ds'),default='highs-ipm')
    parser.add_argument('--target',type=float)
    args=parser.parse_args()
    Z=dict(np.load(args.fit))
    F=Z['fixed'].astype('f8')/np.sqrt(128)
    Ft=np.ascontiguousarray(F.T,dtype='f')
    I,J=Z['I'],Z['J']
    U=Z['projections']
    V=Z.get('residual',Z['res']/8.)
    S=np.repeat(np.arange(len(U)),Z['counts'])
    R=Z['xyz']
    n,m=len(U),len(V)
    p=27*m if args.free else 17*n+11*m
    best=1.
    radius=args.radius
    learned=set()
    for turn in range(args.rounds):
        v,a,b,pp,e,f=pairs(R,F,Ft,.5-5*radius,args.cap)
        if v<best:
            best=v
            out=Z.copy()
            out.update(xyz=R,projections=U,residual=V,peak=best,full_ambient=args.free)
            np.savez_compressed(args.output,**out)
        print(turn,'peak',round(v,10),'peer',len(a),'guard',len(e),'radius',radius,flush=True)
        if v<.5-2e-6:
            break
        ids=np.unique(np.r_[e.astype('i8')*len(F)+f,np.fromiter(learned,dtype='i8')])
        e,f=ids//len(F),ids%len(F)
        e=e.astype('i4');f=f.astype('i4')
        nn=len(a)+len(e)
        rr=np.arange(nn,dtype='i4')
        rr0=rr[:len(a)];rr1=rr[len(a):]
        inequality=.5-np.r_[pp,np.einsum('ij,ij->i',R[e],F[f])]
        val=[np.ones(nn)]; row=[rr]; col=[np.full(nn,p)]
        for index,other,label in [(a,R[b],rr0),(b,R[a],rr0),(e,F[f],rr1)]:
            if args.free:
                g=tangent(R[index],other)
                offs=index[:,None]*27+np.arange(27)
                val.append(g.ravel());row.append(np.repeat(label,27));col.append(offs.ravel())
            else:
                s=S[index]
                g=tangent(U[s],np.c_[other[:,I],np.einsum('ij,ij->i',V[index],other[:,J])])
                h=tangent(V[index],other[:,J])*U[s,16,None]
                v0=s[:,None]*17+np.arange(17)
                v1=17*n+11*index[:,None]+np.arange(11)
                val.extend((g.ravel(),h.ravel()));row.extend((np.repeat(label,17),np.repeat(label,11)))
                col.extend((v0.ravel(),v1.ravel()))
        M=coo_matrix((np.concatenate(val),(np.concatenate(row),np.concatenate(col))),
                     shape=(nn,p+1)).tocsr()
        objective=np.r_[np.zeros(p),float(-1 if args.target is None else 0)]
        slack=(None,None) if args.target is None else (args.target,args.target)
        m0=linprog(objective,A_ub=M,b_ub=inequality,bounds=[(-radius,radius)]*p+[slack],
                   method=args.method,options={'time_limit':args.seconds})
        if not m0.success:
            print(m0.message,flush=True)
            break
        print('linear margin',float(m0.x[-1]),flush=True)
        improved=False
        for shrink in (1.,.51,.25,.10):
            delta=m0.x[:-1]*shrink
            if args.free:
                W=unit(R+delta.reshape(-1,27))
            else:
                X=unit(U+delta[:17*n].reshape(-1,17))
                Y=unit(V+delta[17*n:].reshape(-1,11))
                W=coordinates(Z,X,Y,S)
            trial,_,_,_,i,j=pairs(W,F,Ft,.49998,4)
            if trial<v-1e-10:
                R=W
                if not args.free:
                    U,V=X,Y
                improved=True
                break
            if shrink==1.:
                learned.update((i.astype('i8')*len(F)+j).tolist())
        if not improved:
            radius*=.67


if __name__=='__main__':
    main()
