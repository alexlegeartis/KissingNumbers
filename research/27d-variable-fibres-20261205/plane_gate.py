"""Exact necessary plane gate for any axial midpoint, independently of heads."""
import argparse
import json
from pathlib import Path
import numpy as np
from numba import njit
from axial_recolour import build

@njit(cache=True)
def screen(dot,group,parity,adj,ng):
    ok=np.ones(len(dot),np.bool_);want=np.zeros(len(dot),np.bool_)
    degrees=np.zeros(len(dot),dtype=np.int16)
    for i in range(len(dot)):
        marker=np.zeros(ng,dtype=np.int8)
        seen=np.empty(ng,dtype=np.int16)
        n=0
        for j in range(len(group)):
            v=dot[i,j]
            if v<48:continue
            g=group[j];a=marker[g]
            if v==64:
                marker[g]|=(2<<parity[j])
                if marker[g]&6==6:want[i]=True
            if (a&1)==0:
                marker[g]|=1
                seen[n]=g;n+=1
        for k in range(n):
            g=seen[k]
            for j in range(k):
                if adj[g,seen[j]]:
                    ok[i]=False
                    break
            if not ok[i]:break
        degrees[i]=n
    return ok,want,degrees

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('phases',type=Path);p.add_argument('axial',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    z=np.load(a.phases);bank=np.load(a.axial)
    B=bank['body']
    C,group,side,base,G=build(z)
    hard=(G==3).toarray()
    allowed=[];forced=[];deg=[]
    Cf=np.ascontiguousarray(C.astype('f').T)
    for i in range(0,len(B),448):
        d=(B[i:i+448].astype('f')@Cf).astype('i2')
        assert d.max()<=64
        o,f,r=screen(d,group,side,hard,len(base))
        allowed.append(o);forced.append(f);deg.append(r)
    allowed,forced,deg=map(np.concatenate,(allowed,forced,deg))
    y=np.flatnonzero(allowed)
    np.savez_compressed(a.output,allowed=allowed,necessarily_axial=forced,degrees=deg)
    print(json.dumps(dict(bodies=len(B),axial_gate_survivors=len(y),requires_axial=int(forced.sum()),
                          both=int(np.count_nonzero(allowed&forced)),neither=int(np.count_nonzero(~(allowed|forced))),
                          surviving_degree=np.bincount(deg[y]).tolist())),flush=True)
if __name__=='__main__':main()
