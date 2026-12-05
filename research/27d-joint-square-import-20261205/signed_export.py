"""Reconstruct and exactly check a pointwise midpoint exchange."""
import argparse
import json
from pathlib import Path
import numpy as np
from export import verifier


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('witness',type=Path)
    parser.add_argument('pool',type=Path)
    parser.add_argument('result',type=Path)
    parser.add_argument('output',type=Path)
    a=parser.parse_args()
    base=np.load(a.witness)
    pool=np.load(a.pool)
    z=json.loads(a.result.read_text())
    add=np.asarray(z['chosen'],dtype='i4')
    omit=np.asarray(z['removed'],dtype='i4')
    keep=~np.isin(np.arange(len(base['a'])),omit)
    old_owners=base['owners']
    midpoint=keep[:len(old_owners)]
    owner=np.r_[old_owners[midpoint],pool['owner'][add]]
    r=pool['radical'][add].astype(bool)
    tail=pool['tails'][add]
    body=pool['body'][add]
    p=np.c_[body,np.where(r[:,None],0,tail)]
    q=np.c_[np.zeros_like(body),np.where(r[:,None],tail,0)]
    P=np.r_[base['a'][:len(midpoint)][midpoint],p,base['a'][len(midpoint):][keep[len(midpoint):]]]
    Q=np.r_[base['b'][:len(midpoint)][midpoint],q,base['b'][len(midpoint):][keep[len(midpoint):]]]
    root=np.unique(owner)
    count=196560-len(root)+len(P)
    assert count==int(base['count'])+z['gain']
    np.savez_compressed(a.output,a=P,b=Q,owners=owner,omit=root,count=count,radicand=2)
    print('midpoint bodies removed from bank',len(set(map(tuple,base['a'][:len(midpoint),:24].tolist()))
                                                  -set(map(tuple,P[:len(owner),:24].tolist()))),flush=True)
    verifier()(a.output)


if __name__=='__main__':
    main()
