#!/usr/bin/env python3
"""Check the exact changed-coordinate delta in the pinned CT Gram."""
import hashlib
import json

import numpy as np

from stock import F, G, HERE

assert __debug__
p = HERE/'exchange.npz'
with np.load(p, allow_pickle=False) as w:
    assert set(w.files) == {'removed', 'added'}
    rem, new = w['removed'], w['added']

def rows(a):
    assert a.ndim == 2 and a.shape[1] == 36 and a.dtype.kind == 'i'
    assert np.abs(a.astype(np.int64)).max() <= 32767
    return np.ascontiguousarray(a, dtype='<i2').view('V72').ravel()

fk, rk, nk = map(rows, (F, rem, new))
assert len(np.unique(fk)) == len(F)
assert len(np.unique(rk)) == len(rem) and len(np.unique(nk)) == len(new)
assert np.all(np.isin(rk, fk)) and not np.isin(nk, fk).any()
kept = F[~np.isin(fk, rk)]
# All products are exact binary64 integers: each used coordinate and the
# integer Gram are checked below, so even the sum of absolute products
# is bounded strictly below 2^53.
X = new.astype(np.int64) @ G
s = int(np.abs(X).max()) * 36 * max(int(np.abs(kept).max()), int(np.abs(new).max()))
assert s < 2**53
assert np.all(np.sum(X*new, axis=1) == 12)
Y = X.astype(np.float64)
best = -100
for start in range(0, len(kept), 2048):
    dots = Y @ kept[start:start+2048].T.astype(np.float64)
    best = max(best, int(dots.max()))
inner = Y @ new.T.astype(np.float64)
np.fill_diagonal(inner, -100)
assert best <= 6 and inner.max() <= 6
out = dict(dimension=36, lower_bound=len(kept)+len(new), increase=len(new)-len(rem),
           added=len(new), removed=len(rem), max_changed_to_kept_dot=best,
           max_changed_pair_dot=int(inner.max()), sha256=hashlib.sha256(p.read_bytes()).hexdigest())
assert out['lower_bound'] == 506646
print(json.dumps(out, indent=2))
