"""Charge literal incumbent rows to contracted or ambient candidate rays."""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching


def key(a):return np.ascontiguousarray(a).view(f'V{a.dtype.itemsize*a.shape[1]}').ravel()


def exact(a,b):
    d=sum(int(x)*int(y) for x,y in zip(a,b))
    return d>0 and 4*d*d>sum(int(x)**2 for x in a)*sum(int(x)**2 for x in b)


def blocks(a,b,block=160):
    B=b/np.linalg.norm(b,axis=1,keepdims=True)
    T=np.ascontiguousarray(B.astype('f').T);P=a/np.linalg.norm(a,axis=1,keepdims=True);norm=np.linalg.norm(a,axis=1)
    u=[];v=[]
    for k in range(0,len(a),block):
        z=P[k:k+block].astype('f')@T;i,j=np.where(z>.499995);i+=k
        d=np.einsum('ij,ij->i',P[i],B[j]);sel=d>.500000000001
        for r in np.flatnonzero(abs(d-.5)<=1.00001e-12):sel[r]=exact(a[i[r]],b[j[r]])
        u.append(i[sel]);v.append(j[sel]);
    return np.concatenate(u),np.concatenate(v)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('stock',type=Path);p.add_argument('out',type=Path);p.add_argument('inputs',type=Path,nargs='+')
    p.add_argument('--ceiling',type=int,default=10);p.add_argument('--clean',action='store_true')
    p.add_argument('--all',action='store_true');a=p.parse_args();q=np.load(a.stock)
    if a.clean:
        X=np.r_[q['clean_floor'],q['clean_native']];site=np.r_[np.full(len(q['clean_floor']),-1,'i4'),q['clean_site']]
    else:X=q['base'];site=q['old_site']
    donors=[];label=[];local=[];runs=[];changes=[]
    for path in a.inputs:
        z=np.load(path);v=np.rint(z['xyz']*100000000).astype('i4') if 'xyz' in z.files else z['rays'].astype('i4')
        gg=np.gcd.reduce(abs(v),axis=1);v//=gg[:,None]
        donors.append(v);label.extend([len(runs)]*len(v))
        loc=z['sites'] if 'sites' in z.files else np.empty(0,'i4')
        runs.append((str(path),len(v),loc.tolist()));
        if 'keep' in z.files and str(z.get('scope','relaxed'))=='pinned' and not a.clean:
            changes.append(np.setdiff1d(np.arange(len(X)),z['keep']))
        else:changes.append(np.flatnonzero(np.isin(site,loc)))
    Y=np.concatenate(donors);label=np.asarray(label)
    u,v=blocks(Y,X);deg=np.bincount(u,minlength=len(Y));stats=[]
    for k,(name,size,sites) in enumerate(runs):
        sel=label[u]==k;re=changes[k];b=np.unique(v[sel]);price=b[~np.isin(b,re)];off=site[price];classes=off[off>=0]//32
        s=dict(path=name,rows=size,sites=len(sites),explicitly_removed=int(len(re)),actual_outside=int(len(price)),
               other_native_classes=int(len(np.unique(classes))),outside_extra_points=int(np.count_nonzero(off<0)),
               per_donor_min=int(deg[label==k].min()),at_most_ten=int((deg[label==k]<=10).sum()),nominal_net=size-len(re)-len(price))
        stats.append(s);print(json.dumps(s),flush=True)
    mask=deg<=a.ceiling if not a.all else np.ones(len(Y),dtype=bool)
    j=np.flatnonzero(mask);H,ids=np.unique(Y[j],axis=0,return_index=True);j=j[ids]
    old=np.zeros(len(Y),dtype='i4')-1;old[j]=np.arange(len(j));ok=old[u]>=0
    g=csr_matrix((np.ones(int(ok.sum()),dtype='i1'),(old[u[ok]],v[ok])),shape=(len(j),len(X)))
    mat=maximum_bipartite_matching(g,perm_type='column') if len(j) else np.empty(0,'i4')
    valid=np.flatnonzero(mat>=0)
    assert len(np.unique(mat[valid]))==len(valid)
    assert all(exact(H[i],X[mat[i]]) for i in valid)
    print(json.dumps(dict(input_rows=len(Y),kept=len(H),matched=len(valid),edges=g.nnz,unmatched=len(j)-len(valid))),flush=True)
    np.savez_compressed(a.out,bank=H,i=g.indices,ptr=g.indptr,match=mat,runs=json.dumps(stats))


if __name__=='__main__':main()
