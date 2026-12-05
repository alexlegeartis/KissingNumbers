"""Look for paired trivalent owners using algebraic axis tails as well as native lines."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit


@njit(cache=True)
def junctions(ind,other,allow,C,cl):
    out=np.full((len(ind)-1,len(cl),3),-1,dtype=np.int16)
    for r in range(len(ind)-1):
        lo,hi=ind[r],ind[r+1]
        for z in range(len(cl)):
            a,b,c=cl[z]
            if not np.any(allow[lo:hi]&(1<<a)):continue
            if not np.any(allow[lo:hi]&(1<<b)):continue
            if not np.any(allow[lo:hi]&(1<<c)):continue
            for h in range(lo,hi):
                if not allow[h]&(1<<a):continue
                x=other[h]
                for j in range(lo,hi):
                    y=other[j]
                    if not allow[j]&(1<<b) or C[x,y]>0:continue
                    for k in range(lo,hi):
                        w=other[k]
                        if not allow[k]&(1<<c) or C[x,w]>0 or C[y,w]>0:continue
                        out[r,z,0]=x;out[r,z,1]=y;out[r,z,2]=w
                        break
                    if out[r,z,0]>=0:break
                if out[r,z,0]>=0:break
    return out


@njit(cache=True)
def paid_junctions(ind,other,cap,C,cl):
    n=len(ind)-1
    found=np.full((n,144,3),-1,dtype=np.int16)
    kinds=np.full((n,144),-1,dtype=np.int8)
    for r in range(n):
        lo,hi=ind[r],ind[r+1]
        for z in range(len(cl)):
            a,b,c=cl[z]
            ai=lo+np.flatnonzero(cap[lo:hi,a]>=-1)
            bi=lo+np.flatnonzero(cap[lo:hi,b]>=-1)
            ci=lo+np.flatnonzero(cap[lo:hi,c]>=-1)
            for h in ai:
                ch=cap[h,a];x=other[h]
                for j in bi:
                    cj=cap[j,b];y=other[j]
                    if C[x,y]>0 or (ch>=0 and cj>=0 and ch!=cj):continue
                    cw=max(ch,cj)
                    for k in ci:
                        ck=cap[k,c];w=other[k]
                        if C[x,w]>0 or C[y,w]>0 or (cw>=0 and ck>=0 and cw!=ck):continue
                        cc=max(cw,ck);assert cc>=0
                        found[r,cc,0]=x;found[r,cc,1]=y;found[r,cc,2]=w
                        kinds[r,cc]=z
    return found,kinds


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('stock',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--one-head',action='store_true')
    a=p.parse_args();q=np.load(a.phases);s=np.load(a.stock)
    B=s['body'];E=s['edges'];L=q['shell'][s['units']];X=q['base'];Z=X[q['guards']]
    G=[]
    for k in range(3):
        t=np.zeros(3);t[k]=8
        p=Z[(Z[:,24:]==t).all(1),:24];m=Z[(Z[:,24:]==-t).all(1),:24]
        assert len(p)==len(m)==48 and np.array_equal(np.unique(p,axis=0),np.unique(m,axis=0))
        G.append(p)
    F=np.concatenate(G).astype('f').T
    # Signed axis tails are ±4 sqrt(2) e_k. Six other lines are the two
    # diagonals in each coordinate plane, indexed by its normal k.
    cap=np.full((9,3),64,dtype=np.int16)
    for i in range(3):
        cap[i,i]=18
        cap[3+2*i:5+2*i]=32;cap[3+2*i:5+2*i,i]=64
    rows=[];masks=[];coupons=[];hist=np.zeros(9,'i8')
    for j in range(0,len(B),2048):
        d=(B[j:j+2048].astype('f')@F).reshape(-1,3,48)
        h=d.max(2)
        g=(h[:,None,:]<=cap).all(2);hist+=g.sum(0)
        if a.one_head:
            max1=d.argmax(2)+48*np.arange(3)[None,:]
            runner=np.partition(d,46,axis=2)[:,:,46]
            bad=h[:,None,:]>cap
            yes=(bad.sum(2)==1)&(runner[:,None,:]<=cap).all(2)
            index=np.take_along_axis(np.broadcast_to(max1[:,None,:],bad.shape),bad.argmax(2)[:,:,None],axis=2)[:,:,0]
            reward=np.where(g,-1,np.where(yes,index,-2)).astype('i2')
            use=np.flatnonzero((reward>=-1).any(1));coupons.append(reward[use])
        else:use=np.flatnonzero(g.any(1))
        rows.append(j+use)
        masks.append(g[use]@(1<<np.arange(9)))
    rr=np.concatenate(rows);m=np.concatenate(masks).astype('i2')
    u,v=E[rr].T;aa,bb=np.r_[u,v],np.r_[v,u];m=np.r_[m,m]
    ix=np.lexsort((bb,aa));ind=np.r_[0,np.cumsum(np.bincount(aa,minlength=len(L)))];bb=bb[ix];m=m[ix]
    J=np.ascontiguousarray(L.astype('f').T);C=(J.T@J).clip(-64,64).astype('i1')
    shapes=np.array([(0,1,2),*( (i,3+2*i,4+2*i) for i in range(3))],dtype='i2')
    if a.one_head:
        m=np.concatenate(coupons);double=np.r_[m,m][ix]
        W,flags=paid_junctions(ind,bb,double,C,shapes);counts=(flags>=0).sum(0)
        print(json.dumps(dict(bodies=len(rr),head_prices=counts.tolist(),active=int(np.count_nonzero(counts)),
                              maximum=int(counts.max()),maxid=np.flatnonzero(counts==counts.max()).tolist())),flush=True)
        np.savez_compressed(a.output,partners=W,owners=s['units'],palettes=shapes,flags=flags,
                            edges=E[rr],coupons=m,head=np.concatenate(G))
        return
    W=junctions(ind,bb,m,C,shapes);okset=W[:,:,0]>=0
    print(json.dumps(dict(line_envelopes=hist.tolist(),any=len(rr),trivalent=int(okset.any(1).sum()),
                          shapes=okset.sum(0).tolist())),flush=True)
    np.savez_compressed(a.output,partners=W,owners=s['units'],palettes=shapes,edges=E[rr],masks=np.concatenate(masks))


if __name__=='__main__':main()
