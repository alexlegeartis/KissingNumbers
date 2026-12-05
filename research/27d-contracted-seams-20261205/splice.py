"""Compute literal paid splices of the exact native class menu into 210108."""
import argparse
import json
from pathlib import Path
import sys
import numpy as np
from menus import pos,key

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'dim27_discrete_20261121'))
from source import checked_archive


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('stock',type=Path);p.add_argument('menu',type=Path)
    p.add_argument('output',type=Path);p.add_argument('--cost',type=int,default=5)
    a=p.parse_args();z=np.load(a.stock);m=np.load(a.menu)
    J,K=z['J'],z['K'];X=z['base'];L=z['shell'];W=z['projection'].reshape(135,32,16);loc=z['old_site'];off=m['offset']
    with checked_archive('d27_certificate.npz') as H:
        mid=H['added_integer'][H['midpoint_rows']];e=H['midpoint_endpoints'];D=H['deleted_leech_indices']
    xx=np.argsort(key(X));xt=key(X)[xx];i0=np.searchsorted(xt,key(mid));assert np.array_equal(xt[i0],key(mid));i0=xx[i0]
    g=np.zeros(len(L),bool);g[D]=True
    partial=np.flatnonzero(loc<0);tail=np.flatnonzero((loc<0)&np.any(X[:,24:]!=0,axis=1));gmask=np.zeros(len(X),bool);gmask[tail]=True
    U=X.astype('f');A=m['a'];B=m['b'];menu=m['menu'];V=X[:,K].astype('f').T;T=X[:,J].astype('f').T
    choices=[];hist={};best=-100000
    for k in range(135):
        source=off[k]+m['seeds'][k]
        if m['seeds'][k]<0:continue
        for u in range(off[k],off[k+1]):
            if u==source or int(m['prices'][u])>a.cost:continue
            m0=menu[u];m0=m0[m0>=0]
            r=A[k,m0];s=B[k,m0]
            M0=r.astype('f')@V;M1=(s.astype('f')@V).astype('i2')
            cap=(W[k].astype('f')@T).max(0).astype('i2')
            clash=pos(M0.astype('i2')-64+cap,M1).any(0)
            # Numerical casts above are exact because terms are small integers.
            keep=((loc//32)!=k)&~clash
            gone=np.flatnonzero(~keep)
            paid=np.bincount(e[keep[i0]].ravel(),minlength=len(L))
            restore=np.flatnonzero(g&(paid==0));LA=L[restore]
            r0=(r.astype('f')@np.pad(LA,((0,0),(0,3)))[:,K].astype('f').T).astype('i2')
            r1=(s.astype('f')@np.pad(LA,((0,0),(0,3)))[:,K].astype('f').T).astype('i2')
            cap=(W[k].astype('f')@LA[:,J].astype('f').T).max(0).astype('i2')
            restored=np.flatnonzero(~pos(r0+cap-64,r1).any(0));restore=restore[restored]
            # Audit every proposed refund against the remaining auxiliary rows.
            escaped=(L[restore].astype('f')@X[keep&gmask,:24].astype('f').T<=64).all(1);restore=restore[escaped]
            d=len(r)*32+len(restore)-len(gone);hist[d]=hist.get(d,0)+1
            choices.append((u,k,d,len(gone),len(restore),int(gmask[gone].sum()),int(m['prices'][u])))
            if d>best:
                best=d;aa=np.zeros((len(r)*32,27),dtype='i2');bb=aa.copy();aa[:,J]=np.repeat(W[k],len(r),axis=0);aa[:,K]=np.tile(r,(32,1));bb[:,K]=np.tile(s,(32,1))
                store=aa,bb,gone,restore,u
    print(json.dumps(dict(trials=len(choices),best=int(best),best_rows=[x for x in choices if x[2]==best],hist=hist)),flush=True)
    aa,bb,gone,restore,u=store
    np.savez_compressed(a.output,a=aa,b=bb,remove=gone,restore=restore,plan=u,results=np.array(choices,dtype='i4'))


if __name__=='__main__':main()
