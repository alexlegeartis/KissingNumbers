"""Tail-only obstructions from orthogonal two-planes, with no palette assumption."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit
from scipy.sparse import csr_matrix

@njit(cache=True)
def all_four(tab,a,b,c,d):
    return tab[a,c] and tab[a,d] and tab[b,c] and tab[b,d]

@njit(cache=True)
def find(parent,parity,i):
    k=0
    while parent[i]!=i:
        k^=parity[i];i=parent[i]
    return i,k

@njit(cache=True)
def propagation(q,off,near,cap):
    # State 1 spans the candidate's perpendicular plane, state 2 its axis.
    n=len(q)
    state=np.zeros(n,dtype=np.int8)
    ids=np.empty(n,dtype=np.int32)
    count=0
    for i in range(n):
        if q[i]==64:
            state[i]=1;ids[count]=i;count+=1
    parent=np.arange(n,dtype=np.int32)
    parity=np.zeros(n,dtype=np.int8)
    while True:
        changed=False
        # A nonaxial line forces all its known planar orthogonal neighbours
        # parallel. A known planar line instead makes them perpendicular to it.
        for i in range(n):
            if not (state[i]==1 or q[i]>32):continue
            a=i if state[i]==1 else -1
            for j in near[off[i]:off[i+1]]:
                if state[j]!=1:continue
                if a<0:
                    a=j
                    continue
                u,t=find(parent,parity,a);v,s=find(parent,parity,j)
                want=int(state[i]==1)^t^s
                if u==v:
                    if want:return 1
                else:
                    parent[u]=v;parity[u]=want;changed=True
        for a in range(count):
            i=ids[a];u,t=find(parent,parity,i)
            for b in range(a):
                j=ids[b];v,s=find(parent,parity,j)
                if u==v and t==s and cap[i,j]<16:return 1
        for i in range(n):
            if state[i]!=0:continue
            a=-1
            for j in near[off[i]:off[i+1]]:
                if state[j]!=1:continue
                if a<0:
                    a=j
                    continue
                u,t=find(parent,parity,a);v,s=find(parent,parity,j)
                if cap[a,j]<16 or (u==v and t!=s):
                    if q[i]>32:return 1
                    state[i]=2;changed=True
                    break
        for i in range(n):
            if state[i]!=2:continue
            for j in range(i):
                if state[j]==2 and cap[i,j]<16:return 1
            for j in near[off[i]:off[i+1]]:
                if state[j]==0:
                    state[j]=1;ids[count]=j;count+=1;changed=True
        if not changed:break
    # Four lines in a plane cannot all have pairwise absolute dot <= 1/2.
    for a in range(count):
        i=ids[a]
        for b in range(a):
            j=ids[b]
            if cap[i,j]>4:continue
            for c in range(b):
                l=ids[c]
                if cap[i,l]>4 or cap[j,l]>4:continue
                if cap[i,j]==0 or cap[i,l]==0 or cap[j,l]==0:return 1
                for d in range(c):
                    m=ids[d]
                    if cap[i,m]<=4 and cap[j,m]<=4 and cap[l,m]<=4:return 1
    # A nonaxial line perpendicular to planar i can only project in the
    # in-plane direction perpendicular to i. This bounds sin^2(i,k) for k.
    upper_num=np.ones((count,count),dtype=np.int16)
    upper_den=np.ones((count,count),dtype=np.int16)
    lower=np.zeros((count,count),dtype=np.int16)
    for a in range(count):
        i=ids[a];u,t=find(parent,parity,i)
        for b in range(count):
            k=ids[b];v,s=find(parent,parity,k)
            lower[a,b]=16 if u==v and t!=s else 16-int(cap[i,k])
            if u==v and t==s:upper_num[a,b]=0
        for j in near[off[i]:off[i+1]]:
            if q[j]<=32 and state[j]!=1:continue
            least=16 if state[j]==1 else 16-((64-q[j])//8)**2
            for b in range(count):
                k=ids[b];c=int(cap[j,k])
                if least*lower[a,b]>16*c:return 2
                if c*upper_den[a,b]<least*upper_num[a,b]:
                    upper_num[a,b]=c;upper_den[a,b]=least
    for a in range(count):
        for b in range(a):
            if upper_num[a,b]*upper_den[b,a]<upper_num[b,a]*upper_den[a,b]:
                upper_num[b,a]=upper_num[a,b];upper_den[b,a]=upper_den[a,b]
            else:
                upper_num[a,b]=upper_num[b,a];upper_den[a,b]=upper_den[b,a]
    # Projective planar angle is a metric. Compare the lower angle on one
    # edge of a triangle with the sum of the two upper angles on the path.
    for a in range(count):
        for b in range(a):
            lo=int(lower[a,b])
            if not lo:continue
            for k in range(count):
                u=int(upper_num[a,k]);v=int(upper_den[a,k])
                w=int(upper_num[k,b]);x=int(upper_den[k,b])
                if u*x+w*v>=v*x:continue
                diff=lo*v*x-16*(u*x+w*v-2*u*w)
                if diff>0 and diff*diff>1024*u*w*(v-u)*(x-w):return 3
    return 0

@njit(cache=True)
def test(dots,off,near,clash,squares,triangles,propagate):
    n=len(off)-1
    out=np.zeros(len(dots),dtype=np.int8)
    for k in range(len(dots)):
        q=dots[k]
        seen=[]
        for i in range(n):
            d=q[i]
            if d<40:continue
            u=((64-d)//8)**2
            for j in near[off[i]:off[i+1]]:
                if j<=i or q[j]<40:continue
                l=16-u-((64-q[j])//8)**2
                if l>0:seen.append((int(l),i,j))
        found=False
        for i in range(len(seen)):
            w,a,b=seen[i]
            for j in range(i):
                t,c,d=seen[j]
                if w+t<=16:continue
                total=int(squares[a,c])+int(squares[a,d])+int(squares[b,c])+int(squares[b,d])
                prod=w*t
                rec=16*max(0,total-16)
                rest=(16-w)*(16-t)
                # Feasibility would require sqrt(prod)<=sqrt(rec)+sqrt(rest).
                diff=prod-rec-rest
                if diff>0 and diff*diff>4*rec*rest:
                    found=True;break
            if found:break
        if found:out[k]=1;continue
        if propagate:
            code=propagation(q,off,near,squares)
            if code:out[k]=2+code;continue
        if not triangles:continue
        for i in range(len(seen)):
            l,a,b=seen[i]
            for j in range(i):
                t,c,d=seen[j]
                if not all_four(clash,a,b,c,d):continue
                for m in range(j):
                    h,e,f=seen[m]
                    if l+t+h>16 and all_four(clash,a,b,e,f) and all_four(clash,c,d,e,f):
                        found=True;break
                if found:break
            if found:break
        if found:out[k]=2
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--triangles',action='store_true')
    p.add_argument('--propagate',action='store_true')
    a=p.parse_args()
    z=np.load(a.phases);b=np.load(a.axial)['body']
    m=z['body'];i,j,d=[z[k] for k in ('i','j','d')]
    u,v=i[d==64],j[d==64]
    G=csr_matrix((np.ones(2*len(u),dtype='i1'),(np.r_[u,v],np.r_[v,u])),shape=(len(m),len(m)))
    assert np.all((d>32)&(d<=64)&(d%8==0))
    A=np.zeros((len(m),len(m)),dtype=bool)
    k=d>=48
    A[i[k],j[k]]=True;A[j[k],i[k]]=True
    cap=np.full((len(m),len(m)),16,dtype='i1')
    u=((64-d)//8)**2
    cap[i,j]=u
    cap[j,i]=u
    F=np.ascontiguousarray(m.astype('f').T)
    c=[]
    for j in range(0,len(b),448):
        x=(b[j:j+448].astype('f')@F).astype('i2')
        assert x.max()<=64 and np.all(x%8==0)
        found=test(x,G.indptr,G.indices,A,cap,a.triangles,a.propagate)
        c.append(found)
    r=np.concatenate(c)
    np.savez_compressed(a.output,obstruction=r)
    print(json.dumps(dict(total=len(r),pair=int(np.count_nonzero(r==1)),
                          triangle=int(np.count_nonzero(r==2)),propagation=int(np.count_nonzero(r==3)),
                          tilt=int(np.count_nonzero(r==4)),
                          angle_paths=int(np.count_nonzero(r==5)),
                          unresolved=int(np.count_nonzero(r==0)))),flush=True)
if __name__=='__main__':main()
