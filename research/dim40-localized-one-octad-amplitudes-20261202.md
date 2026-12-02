# 40D: a profitable arbitrary-amplitude one-octad bank must be delocalized

This extends the [one signed Smart octad gate](negative-results-20261130.md#40d-one-signed-smart-octad-cannot-fund-a-full-walsh-replacement), without assuming Walsh or equal coordinate amplitudes. Keep the old 1,139,120-point stock before the unrelated +39 central exchange. Replace one signed Smart octad row of squared norm 8 by points with that exact signed body and arbitrary real tails of squared norm 8 on the complementary 32 positions. Permit removal of any conflicts. To exceed Carder's 1,139,175, every new tail coordinate must have magnitude at most (4\sqrt2-4\).

For a fixed owner support (B) and an outside coordinate (j), the pinned [Smart table](https://aeb.win.tue.nl/codes/cwc/d8/a40.8.8.4267H) has at least seven supports (W) with (j\in W) and (|W\cap B|=4). This is an exact exhaustive census, independently of the signs chosen on (B). Choose the old row on (W) with matching signs on its four common coordinates. On the four outside coordinates there is a parity coset of eight choices. Conditional on either chosen sign at (j), each other outside sign averages to zero. Thus for a tail (t) there is an old row with dot at least (4+|t_j|); if this exceeds (4\sqrt2), the compatibility threshold (\sqrt{8\cdot16}/2), one signed row on each of at least seven distinct supports must go.

All new tails have mutual nonpositive inner products (the common body contributes 8), so their number (m\le64) by the orthoplex bound. With (m\le63), one localized candidate leaves net gain at most (63-1-7=55). At equality (m=64) every tail is partnered with its antipode: the graph of negative Gram entries splits into mutually orthogonal components, each having nullity at most one by Perron–Frobenius. At least 32 singular components are required for rank at most 32; each has size at least two, so all 32 are pairs and singularity makes them antipodal. For the pair (t,-t), the blockers on any such (W) have opposite signed contribution and are distinct. Then net gain is at most (64-1-14=49). Either case cannot beat Carder.

More generally, (\|t_{W\setminus B}\|_2>4\sqrt2-4) is itself sufficient to charge (W) for a single tail, since fixing the parity preserves pairwise independence and sign reversal preserves the even-length parity coset. This is a test for delocalized proposals, not an exclusion of all delocalized banks. It also does not address more than one owner or a coordinated change to the central layer.

Exact support replay (save the pinned file as `smart`):

```python
from pathlib import Path
from collections import Counter
import hashlib
raw=Path('smart').read_bytes()
assert hashlib.sha256(raw).hexdigest()=="0566ebf4da8b4997c9a782ea537ba3f35125d9c53201fa0cd94551a803ac47e2"
ws=[int(x,16) for x in raw.splitlines()[1:]]
assert len(set(ws))==4267 and all(x.bit_count()==8 for x in ws)
h=Counter(); few=[]
for i,b in enumerate(ws):
 c=[0]*40
 for w in ws:
  if (w&b).bit_count()!=4: continue
  a=w&~b
  assert a.bit_count()==4
  while a:
   j=a&-a;c[j.bit_length()-1]+=1;a^=j
 for j in range(40):
  if b>>j&1:assert not c[j];continue
  h[c[j]]+=1
  if c[j]<8:few.append((i,j,c[j]))
print(sorted(h.items()),len(few),few[:20],flush=True)
assert sum(h.values())==4267*32
assert min(h)==7 and h[7]==118
```
