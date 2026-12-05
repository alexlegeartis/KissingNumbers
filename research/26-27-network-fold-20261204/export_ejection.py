"""Translate a heuristic ejection result into independently checkable coordinates."""

import argparse
from pathlib import Path
import numpy as np
from verify import verify

p = argparse.ArgumentParser(description=__doc__)
p.add_argument('metadata', type=Path)
p.add_argument('output_masks', type=Path)
p.add_argument('witness', type=Path)
args = p.parse_args()
with np.load(args.metadata, allow_pickle=False) as z:
    body, edges, pal, k, fixed, prepaid = (
        z[name] for name in ('body', 'edges', 'palette', 'radicand', 'other', 'presold'))
state = np.loadtxt(args.output_masks, dtype='i8')
assert state.shape == (len(body),) and np.all((0 <= state) & (state < 1<<len(pal)))
i, j = np.where((state[:,None]>>np.arange(len(pal))) & 1)
a = np.r_[np.c_[body[i],pal[j,0]],fixed]
b = np.zeros_like(a)
b[:len(i),24:] = pal[j,1]
owner = edges[i]
omit = np.unique(np.r_[owner.ravel(),prepaid])
np.savez_compressed(args.witness,a=a,b=b,radicand=k,omit=omit,owners=owner,count=196560-len(omit)+len(a))
verify(args.witness)
