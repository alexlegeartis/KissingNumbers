# 40D: simultaneous one-hot daughter splits with parity changes cannot improve Carder

4 December 2026. **No new lower bound.** Start from [Carder's exact 1,139,175-code](https://doi.org/10.5281/zenodo.24619144), with its 4,267 octad supports fixed, and the original 589,824 admissible dense QR48 bodies. Allow arbitrary parent choices from all nine prefix fibres and any subset of the usual sharp one-hot daughters. Choose the signs on each octad freely, allowing both parities, holes, and arbitrary further deletions; each support still has entries of magnitude 1 and zero elsewhere. Keep or delete Carder's 3,008 roots and 128 stars, without adding other types. If each hot coordinate is used by daughters from **at most 23 different parents**, the total is at most 1,139,175. Scope includes a split of up to 23 arbitrary parents simultaneously and also arbitrarily many parents if the occupancy per hot coordinate is at most 23. This is not a bound for unrestricted replacements or a new numerical comparison.

## The parity-incidence constraint

A QR parent is specified by its length-48 codeword, with at most one 1 in the first eight positions; projection to the remaining 40 coordinates is injective. For a body p∈{−1,+1}^40, let the one-hot daughter at i turn p_i into −a p_i with a=√41−2, keeping all other coordinates. Its squared norm is D=2(a+1)². For each octad W containing i, the sign row p|W with sign at i flipped has raw product a+7 with that daughter, which exceeds √(8D)/2=2(a+1) because a<5. Consequently it is forbidden; its parity is the reverse of the QR parent's restriction to W.

An octad sign bank is an independent set in the eight-dimensional binary cube: at Hamming distance 1 its normalized dot is 3/4, while distance at least 2 is legal. The maximum independent size is 128 and its only extremizers are the two parity classes. Indeed, 128 independent vertices are incident to all 1,024 edges, so their complement is independent, and the connected cube has a unique bipartition up to interchange. Whenever at least two daughter parents on the same hot i disagree in their parity on W, both parity classes have one forbidden row. Even allowing mixtures of parities leaves at most 127 rows in that W.

## Exact rank and price for all parents

Think of the octad restrictions as linear functionals on the full dimension-24 QR mother code (not just one fibre). For every choice of i, the octads W containing i include at least 36 disjoint bases of the 23-dimensional functional space annihilating the all-one codeword. The all-one word belongs to the code and is annihilated because octads have even weight. The pinned exact replay below performs greedy binary elimination on each incident stock repeatedly, removing only the selected basis each time. It finds 36 or 37 bases at each of the 40 coordinates.

For m_i≥1 parents used at coordinate i, their pairwise differences span at least ceil(log2 m_i) dimensions after quotienting by the all-one codeword. Indeed all are distinct modulo that word, because no two permitted prefixes are complementary (their distance is at most two). At least ceil(log2 m_i) elements in each basis are nonzero on this difference space; each then certifies opposing forbidden parities on one support. Each support is incident to at most eight hot coordinates. Thus the loss of octad rows is at least (36/8) sum_i ceil(log2 m_i), with zero term for m_i=0. For every integer 1≤m≤23, m−1 ≤ (36/8)ceil(log2 m). Hence the total number of daughters minus octad losses is at most 40, even before checking dense or mutual daughter compatibility.

At least one dense parent must be deleted if any daughter is used (their raw product 39−a exceeds √(40D)/2). Counting uncropped dense stock and all Carder roots/stars generously, this gives 589824−1+4267·128+40+3008+128=1,139,175. Without any daughter the bound is 1,139,136. For more than 23 parents per hot coordinate this pricing alone no longer closes the problem; other daughter shapes and changing supports are outside the certificate.

## Replay

Run this script with the outer ZIP at `research/carder/zenodo-24619144/kissing-records-2026-11-28.zip`. Its immutable hash and Carder's internal witness are in that mirror.

```python
import io, hashlib, pathlib, sys, zipfile
import numpy as np
z=pathlib.Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(z).hexdigest()=="59b26be79dddd9bee52d1d42129676fcc28d090aec587d18cc4711caba003fd5"
with zipfile.ZipFile(io.BytesIO(z)) as Z:
    z=Z.read("kissing-40-1139175-submission.zip")
with zipfile.ZipFile(io.BytesIO(z)) as Z:
    s=list(map(int,np.load(io.BytesIO(Z.read("witness.npz")))["supports"]))
assert len(set(s))==4267 and all(x.bit_count()==8 and x.bit_length()<=40 for x in s)
p=47
r=sum(1<<j for j in {i*i%p for i in range(1,p)})
mask=(1<<p)-1
g={}
def insert(b,x):
    while x:
        k=x.bit_length()-1
        if k not in b:
            b[k]=x
            return True
        x^=b[k]
    return False
for j in range(p):
    x=((r<<j)|(r>>(p-j)))&mask
    insert(g,x|((x.bit_count()%2)<<47))
G=[g[k] for k in sorted(g)]
assert len(G)==24 and not insert(dict(g),(1<<48)-1)
a=[sum(((w&(x>>8)).bit_count()%2)<<j for j,x in enumerate(G)) for w in s]
for i in range(40):
    L=[y for w,y in zip(s,a) if (w>>i)&1]
    for j in range(36):
        b={}
        L=[y for y in L if not insert(b,y)]
        assert len(b)==23
assert all(2*(m-1)<=9*(m-1).bit_length() for m in range(1,24))
assert 589824-1+4267*128+40+3008+128==1139175
print("40 x 36 disjoint parity bases verified")
```
