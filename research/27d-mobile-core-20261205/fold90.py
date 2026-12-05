"""Fold a heavy D3 section completely into the tails, then fill its vacancies."""
import argparse
from itertools import product
import json
from pathlib import Path
import subprocess
import numpy as np
from hinge import parts,k


def tails(h,bound):
    s=np.flatnonzero(h);z=int(np.flatnonzero(h==0)[0]);v=h.copy();v[s[0]]*=-1;l=[]
    for a,b in product(range(1,bound+1),range(-bound,bound+1)):
        q=a*a+2*b*b;p=a*a-2*b*b;t=16*a*b
        for sg in (-1,1):
            c=sg*p*v.copy();c[z]=t;a0=np.r_[q,c];a0//=np.gcd.reduce(abs(a0));l.append(a0)
    W=np.unique(l,axis=0);assert ((W[:,1:]**2).sum(1)==32*W[:,0]**2).all();assert (W[:,1:]@h==0).all()
    return W


def all_angles(h,H,caps):
    # t = x*v + y*w, |t|^2 = 2*x^2 + y^2, and t is perpendicular to h.
    q=np.flatnonzero(h);z=int(np.flatnonzero(h==0)[0]);v=np.zeros(3,'i4');v[q[0]]=1;v[q[1]]=-h[q[0]]//h[q[1]]
    A=np.c_[H@v,H[:,z]].astype('i8');p,c=np.triu_indices(len(A),1);d=A[p,0]*A[c,1]-A[p,1]*A[c,0];ok=d!=0;p=p[ok];c=c[ok];d=d[ok]
    B=np.unique(caps,axis=0).astype('i8');hit=0;peak=-1.;tested=0
    for b in B:
        x=(b[p]*A[c,1]-b[c]*A[p,1])*np.sign(d);y=(A[p,0]*b[c]-A[c,0]*b[p])*np.sign(d);u=np.c_[x,y];D=abs(d)
        ok=(u@A.T<=D[:,None]*b).all(1);x,y,D=x[ok],y[ok],D[ok];tested+=len(D)
        n=2*x*x+y*y
        if (n>=32*D*D).any():hit+=1
        peak=max(peak,float((n/(D*D)).max(initial=-1.)))
    return [len(B),tested,hit,peak]


def build(a):
    z=np.load(a.full);D=dict(np.load(a.scaffold));F,I,J,H,g=parts(D);raw=z['shell'];octad=a.axes;subset=np.flatnonzero(((H==0)|(abs(H)==4)).all(1)&(H[:,np.setdiff1d(np.arange(8),octad)]==0).all(1));assert len(subset)==12
    h=H[subset][:,octad];rr=F[g[subset].ravel()][:,J].reshape(len(subset),512,16);old=F[g[subset].ravel()][:,:24];Y0=k(raw);order=np.argsort(Y0);y=key0=k(old);pos=np.searchsorted(Y0[order],y);assert np.array_equal(Y0[order[pos]],y)
    idx=order[pos];keep=np.ones(len(raw),bool);keep[idx]=False
    core=np.pad(raw[keep],((0,0),(0,3))).astype('i2');core=np.r_[core,D['poles']];C=np.zeros((len(idx),27),'i2');C[:,J]=rr.reshape(-1,16);C[:,24:]=np.repeat(h,512,axis=0)
    parents=[];rays=[];sc=[];Jt=np.ascontiguousarray(rr.reshape(-1,16).astype('f').T)
    for i,c in enumerate(rr):
        x,y=np.where(np.triu(c@c.T==32,1));rawB=(c[x]+c[y])//2;B=np.unique(rawB,axis=0);assert ((B*B).sum(1)==64).all()
        bs=np.empty((len(B),len(h)),'i2');
        for k0 in range(0,len(B),256):bs[k0:k0+256]=(B[k0:k0+256].astype('f')@Jt).reshape(-1,len(h),512).max(2).astype('i2')
        T=tails(h[i],a.denom).astype('i4');N=64*T[:,0,None]-(T[:,1:]@h.T);I0,J0=np.where((bs[:,None,:]*T[None,:,0,None]<=N[None,:,:]).all(2))
        nx=len(I0)
        V=np.zeros((nx,27),dtype='i4');V[:,I]=H[subset[i]]*T[J0,0,None];V[:,J]=B[I0]*T[J0,0,None];V[:,24:]=T[J0,1:];rays.append(V)
        poly=all_angles(h[i],h,64-bs) if a.all_angles else []
        sc.append([int(subset[i]),len(x),len(B),len(T),nx,poly]);parents.extend([int(subset[i])]*nx)
    R=np.concatenate(rays);g0=np.array(parents,'i4');print(json.dumps(dict(core=len(core)+len(C),moved=len(C),candidates=len(R),census=sc)),flush=True)
    return core,C,R,g0


def solve(R,a):
    if not len(R):return np.empty(0,'i4')
    p=R.astype('i8');N=(p*p).sum(1);u=np.ascontiguousarray((p/np.sqrt(N)[:,None]).astype('f'))
    rng=np.random.default_rng(a.seed);best=np.empty(0,'i4')
    # MAC is only a screening step; use integral products for the edge band.
    conflict=[]
    if len(R)<=30000:
        for k0 in range(0,len(R),192):
            U,V=np.where(u[k0:k0+192]@u.T>.499995);U+=k0;d=np.einsum('ij,ij->i',p[U],p[V]);keep=(d>0)&(4*d*d>N[U]*N[V])&(U!=V)
            b=np.bincount(U[keep]-k0,minlength=min(192,len(R)-k0));i=np.r_[0,np.cumsum(b)];T=V[keep];conflict.extend(T[i[j]:i[j+1]].copy() for j in range(len(b)))
        deg=np.array(list(map(len,conflict)));print(json.dumps(dict(edges=int(deg.sum()//2),maxdeg=int(deg.max(initial=0)))),flush=True)
        for k in range(a.trials):
            coeff=[.015,.035,.075,.15,.25][k%5];order=np.argsort(np.log1p(deg)+rng.normal(0,coeff,len(R)));out=[];live=np.ones(len(R),bool)
            for i in order:
                if live[i]:out.append(i);live[conflict[i]]=False
            if len(out)>len(best):best=np.array(out,'i4')
    else:
        for k in range(a.trials):
            out=[];live=np.ones(len(R),bool);order=rng.permutation(len(R));
            for i in order:
                if not live[i]:continue
                out.append(i);v=np.flatnonzero(live & (u@u[i]>.499995));d=p[v]@p[i];live[v[(d>0)&(4*d*d>N[v]*N[i])]]=False
            if len(out)>len(best):best=np.array(out,'i4')
    return best


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('full',type=Path);p.add_argument('scaffold',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--axes',nargs=3,type=int,default=[0,3,4]);p.add_argument('--denom',type=int,default=5)
    p.add_argument('--trials',type=int,default=450);p.add_argument('--seed',type=int,default=5291);p.add_argument('--verify',type=Path);p.add_argument('--all-angles',action='store_true')
    a=p.parse_args();F,M,R,owner=build(a);sel=solve(R,a);Z=np.r_[F,M,R[sel]];v=dict(count=len(Z),unchanged=len(F),moved=len(M),inserted=len(sel),owner_rows=np.unique(owner[sel],return_counts=True)[1].tolist())
    if a.verify:
        b=a.output.with_suffix('.bin')
        with b.open('wb') as f:np.array([len(Z),len(F)],dtype='<i4').tofile(f);Z.astype('<i4').tofile(f)
        proof=subprocess.run([a.verify,b],check=True,text=True,capture_output=True);v['proof']=json.loads(proof.stdout);b.unlink()
    print(json.dumps(v),flush=True);np.savez_compressed(a.output,donors=R[sel],axes=a.axes,owner=owner[sel],metadata=json.dumps(v))


if __name__=='__main__':main()
