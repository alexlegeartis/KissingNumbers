"""Encode literal square-state conflicts for a separate cardinality solver."""
import argparse
import json
from pathlib import Path
import numpy as np
from windows import gate_pairs


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--cap',type=int,default=18)
    args=parser.parse_args()
    with np.load(args.input) as z:
        select=(z['block']>=0).sum(axis=1)<=args.cap
        node,state,body,owner,cap,block,aux,old=[z[x] for x in
            ('node','state','body','owner','caps','block','aux','old')]
        node,state,block,aux=[x[select] for x in (node,state,block,aux)]
    a,b=gate_pairs(body,owner,node,state,cap)
    bank=dict(node=node.tolist(),state=state.tolist(),old=old.tolist(),
              blockers=[list(map(int,r[r>=0])) for r in block],
              auxiliaries=[np.flatnonzero(r).tolist() for r in aux],
              incompatible=[a,b])
    args.output.write_text(json.dumps(bank))


if __name__=='__main__':
    main()
