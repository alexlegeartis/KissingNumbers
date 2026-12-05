"""Price rounded grid fits, optionally restoring all released Leech roots."""
import argparse
import json
from pathlib import Path
import numpy as np


def keys(R):
    return np.ascontiguousarray(R,dtype='i4').view('V108').ravel()


def primitive(R):
    g=np.gcd.reduce(np.abs(R),axis=1)
    assert np.min(g)>0
    return R//g[:,None]


def guard_filter(rays,F,permit=0):
    """Integer replay for every row in the conservative conflict band."""
    ft=F.astype('f').T.copy()
    kept=[]
    toll=[]
    for i in range(0,len(rays),28):
        R=rays[i:i+28].astype('i8')
        norm=np.einsum('ij,ij->i',R,R)
        n=32*norm
        H=R.astype('f')@ft
        peak=H.max(1)
        for k,r in enumerate(R):
            if peak[k]+1024<=np.sqrt(n[k]):
                kept.append(i+k)
                toll.append([])
                continue
            j=np.flatnonzero(H[k]+1024>=np.sqrt(n[k]))
            dot=F[j].astype('i8')@r
            paid=j[(dot>0)&(dot*dot>n[k])]
            if len(paid)<=permit:
                kept.append(i+k)
                toll.append(paid.tolist())
    return np.array(kept,dtype='i4'),toll


def trim_body(P,F,curve):
    L=F[(F[:,24:]==0).all(1),:24].astype('f').T/np.sqrt(128)
    P=P.copy()
    q=(P[:,:24]*P[:,:24]).sum(1)
    t=np.linalg.norm(P[:,24:],axis=1)
    safe=t>1e-8
    fit=np.full(len(P),-1.)
    for i in range(0,len(P),32):
        fit[i:i+32]=(P[i:i+32,:24].astype('f')@L).max(1)
    radius=np.minimum(curve,(.5-1.6e-6)/np.maximum(fit,.01))
    V=P[safe].copy()
    V[:,:24]*=radius[safe,None]
    V[:,24:]*=np.sqrt(np.maximum(0,1-q[safe]*radius[safe]**2))[:,None]/t[safe,None]
    return V


def graph(R):
    D=R.astype('i8')
    n=(D*D).sum(1)
    Q=D/np.sqrt(n)[:,None]
    W=np.ascontiguousarray(Q.T,dtype='f')
    a=[];b=[]
    for p in range(0,len(D),128):
        stop=min(p+128,len(D))
        H=Q[p:stop].astype('f')@W
        x,y=np.where((H>.5-5e-6)&(np.arange(p,stop)[:,None]<np.arange(len(D))))
        if len(x):
            h=np.einsum('ij,ij->i',D[p+x],D[y])
            hit=[k for k,d in enumerate(h) if d>0 and
                 4*int(d)**2>int(n[p+x[k]])*int(n[y[k]])]
            a.extend((p+x[hit]).tolist())
            b.extend(y[hit].tolist())
    return a,b


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stock',type=Path)
    parser.add_argument('fit',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--add-fit',type=Path,nargs='*',default=[])
    parser.add_argument('--old-fit',type=Path)
    parser.add_argument('--fine',action='store_true')
    parser.add_argument('--permit',type=int,default=0)
    args=parser.parse_args()
    stock=np.load(args.stock)
    Z=np.load(args.fit)
    F=Z['fixed']
    parent=np.load(args.old_fit) if args.old_fit else Z
    base=np.r_[parent['raw'],np.pad(stock['shell'][np.unique(parent['owner'])],((0,0),(0,3)))]
    base=primitive(base.astype('i4'))
    novel=[]
    for name in [args.fit,*args.add_fit]:
        y=np.load(name)
        assert np.array_equal(F,y['fixed'])
        P=y['xyz']
        novel.append(np.rint(P*10**7).astype('i4'))
        angles=(1.,.99999,.99997,.9999,.99965) if args.fine else (1.,.9994,.997)
        for radius in angles:
            novel.append(np.rint(trim_body(P,F,radius)*10**7).astype('i4'))
    Q=np.unique(primitive(np.concatenate(novel)),axis=0)
    Q=Q[~np.isin(keys(Q),keys(base))]
    assert np.max(np.abs(Q))<=10**7
    init=len(Q)
    ids,costs=guard_filter(Q,F,args.permit)
    Q=Q[ids]
    base=np.unique(base,axis=0)
    ids,original_cost=guard_filter(base,F,args.permit)
    base=base[ids]
    R=np.r_[base,Q]
    print('fixed',len(F),'old choices',len(base),'mobile tested',init,
          'mobile clear',len(Q),flush=True)
    a,b=graph(R)
    print('pair constraints',len(a),flush=True)
    args.output.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(args.output/'pool.npz',rays=R,fixed=F,baseline=Z.get('baseline',196572),
                        original=len(base))
    (args.output/'graph.json').write_text(json.dumps(dict(old=len(base),nodes=len(R),edges=[a,b],
                                                        cost=original_cost+costs)))


if __name__=='__main__':
    main()
