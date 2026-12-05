"""Joint axial orthoplex and midpoint-plane replacement over all released chords."""
import argparse
import json
from pathlib import Path
import numpy as np

def key(rows):
    x=np.ascontiguousarray(rows,dtype='i2')
    return x.view(f'V{x.shape[1]*2}').ravel()

def signs(rows):
    rows=np.asarray(rows)
    r=rows.reshape(-1,rows.shape[-1])
    v=r[np.arange(len(r)),np.argmax(r!=0,axis=1)]
    return (np.where(v[:,None]<0,-r,r)).reshape(rows.shape)

def proof_panel(z,a):
    C,Z,cp=[z[t] for t in ('body','tail','comp56')]
    X=z['base']
    groups=int(cp.max())+1
    old_plane=np.argmax(Z==0,axis=1)
    group_plane=np.empty(groups,dtype='i1');group_plane[cp]=old_plane
    assert np.array_equal(group_plane[cp],old_plane)
    oldhead=[]
    for k in range(3):
        t=np.zeros(3);t[k]=8
        g=X[(X[:,24:]==t).all(1),:24]
        assert len(g)==48
        oldhead.append(np.unique(signs(g),axis=0))
    frozen=np.full(groups,-1,dtype='i1')
    cf=C.astype('f')
    for k in np.setdiff1d(np.arange(3),[a.axis]):
        hit=np.abs(cf@oldhead[k].astype('f').T).max(1)>32
        assert np.all((frozen[cp[hit]]==-1)|(frozen[cp[hit]]==k))
        frozen[cp[hit]]=k
    assert np.all((frozen==group_plane)|(frozen==-1))
    invalid=(frozen[cp]>=0)&(frozen[cp]!=a.axis)
    return C,Z,cp,frozen,invalid

def head_panel(C,invalid,H):
    primary=H['base'].astype('i2')
    switched=H['four_bodies'].astype('i2')
    assert np.all(switched%2==0);switched//=2
    pts,idx=np.unique(signs(switched).reshape(-1,24),axis=0,return_inverse=True)
    bad=np.zeros(len(pts),bool)
    other=np.ascontiguousarray(C[invalid].astype('f').T)
    cf=np.ascontiguousarray(C.astype('f').T)
    for i in range(0,len(pts),256):
        s=pts[i:i+256].astype('f')
        q=np.abs(s@other).max(1)>32
        j=np.flatnonzero(~q)
        if len(j):q[j]|=np.abs(s[j]@cf).max(1)>64
        bad[i:i+len(s)]=q
    meets=~bad[idx.reshape(-1,4)].any(1)
    panels=H['four'][meets]
    alt=switched[meets]
    assert np.all((alt.astype('i8')**2).sum(2)==64)
    print(json.dumps(dict(pool_heads=len(pts),heads_admitted=int(np.count_nonzero(~bad)),
                          switches_admitted=int(meets.sum()))),flush=True)
    return primary,panels,alt

def choose(cur,opts,cost,bad,cap):
    use=np.flatnonzero(cost)
    if not bad:return [[]]
    bit=[int(x) for x in opts]
    children=[[] for _ in range(24)]
    for i in use:
        for j in range(24):
            if bit[i]>>j&1: children[j].append(int(i))
    out=[]
    seen=set()
    visits=[0]
    def f(t,b,so):
        visits[0]+=1
        if visits[0]>12000:return True
        if (t,b) in seen:return False
        if b:seen.add((t,b))
        if not b:
            out.append(so.copy())
            return len(out)>=cap
        u=min((j for j in range(24) if b>>j&1),key=lambda j:len(children[j]))
        for i in children[u]:
            v=bit[i]
            if t&v:continue
            if f(t|v,b&~v,so+[i]):return True
        return False
    f(0,bad,[])
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path)
    p.add_argument('heads',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--axis',type=int,required=True,choices=range(3))
    p.add_argument('--frames-per-body',type=int,default=3)
    p.add_argument('--trial-cap',type=int,default=30000)
    a=p.parse_args()
    zz=np.load(a.phases);az=np.load(a.axial);B=az['body'];mid_price=az['mid_price'][:,a.axis]
    C,Z,cp,forced,invalid=proof_panel(zz,a)
    heads=np.load(a.heads/f'heads{a.axis}.npz')
    F,S,Y=head_panel(C,invalid,heads)
    cf=C.astype('f'); ii=np.arange(len(B))
    invalid_mid=np.ascontiguousarray(cf[invalid].T)
    still=np.empty(len(B),bool)
    for i in range(0,len(B),448):
        chunk=B[i:i+448].astype('f')
        still[i:i+len(chunk)]=np.max(chunk@invalid_mid,axis=1)<=40
    print(json.dumps(dict(axis=a.axis,groups_forced_elsewhere=int(np.count_nonzero((forced>=0)&(forced!=a.axis))),
                          body_pressure_survivors=int(still.sum()),already_no_phase_debt=int(np.count_nonzero(still&(mid_price==0))))),flush=True)
    A=B[still];ii=ii[still]
    dn=np.abs(A.astype('f')@F.astype('f').T)>18
    opt=np.sum(np.array(1<<S.astype('i8'),dtype='i8'),axis=1)
    syndromes=(dn.astype('i8')@(1<<np.arange(24,dtype='i8')))
    any_clear=np.bitwise_or.reduce(opt,initial=0)
    sel=(syndromes&~any_clear)==0
    print(json.dumps(dict(axis=a.axis,bad_sites_covered=int(sel.sum()),remaining=int(len(A)),switches=len(S))),flush=True)
    use=np.flatnonzero(sel)
    use=use[np.argsort(mid_price[ii[use]],kind='stable')][:a.trial_cap]
    YF=np.ascontiguousarray(Y.reshape(-1,24).astype('f').T)
    output=[]
    for z in range(0,len(use),144):
        indexed=use[z:z+144]
        if len(Y):
            checked=(np.abs(A[indexed].astype('f')@YF).reshape(len(indexed),len(Y),4)<=18).all(2)
        else:
            checked=np.zeros((len(indexed),0),bool)
        for k,r in enumerate(indexed):
            matches=choose(F,opt,checked[k],int(syndromes[r]),a.frames_per_body)
            for ms in matches:
                left=np.ones(len(F),dtype=bool)
                left[S[ms]]=False
                h=np.r_[F[left],Y[ms].reshape(-1,24)]
                assert h.shape==(24,24) and np.array_equal(h.astype('i8')@h.T,64*np.eye(24,dtype='i8'))
                b=A[r]
                assert np.max(np.abs(h@b))<=18
                output.append((int(ii[r]),h,ms))
    bb=np.array([k[0] for k in output],dtype='i4')
    hh=np.array([k[1] for k in output],dtype='i2').reshape(-1,24,24)
    np.savez_compressed(a.output,donor_idx=bb,frame=hh,axis=a.axis)
    print(json.dumps(dict(axis=a.axis,screened=len(use),frames=len(output),body_choices=len(np.unique(bb)),
                          min_old_changes=int(mid_price[bb].min(initial=32767)))),flush=True)
if __name__=='__main__':main()
