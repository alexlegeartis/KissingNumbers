# 35D: symmetric two-daughter lifts of the incumbent 34D stock cannot compete

Start with the [391,004-point 34D witness](../verifications/improved/dim34-octad-switches/). For each chosen old unit direction $x$, build both $(r_x x,\pm\sqrt{1-r_x^2})$ in 35D, with arbitrary radius per chosen direction and arbitrary retained equator subset. No other new points are in scope. An owner may be kept whenever geometrically compatible. This entire class has at most **401,622**, below Carder's **415,364**.

For each positive radius the opposite-tail condition gives $r_x^2\le3/4$. Two positive-radius owners must satisfy $x\cdot y\le1/3$: on $[0,\sqrt3/2]^2$ the function $(rs)/3+\sqrt{1-r^2}\sqrt{1-s^2}$ is separately concave, and all four corners are at least $1/2$. If $x\cdot y>1/3$ and $r,s>0$, their common-positive-tail daughters violate the bound strictly.

The dense layer has support on 32 coordinates, each entry a sign, and all 17 difference generators have even Hamming weight. Thus eligible distinct dense owners have products in $\{-8,\ldots,2\}/8$, in dimension 32. The signed octads have every entry of magnitude 2 on eight coordinates, so their allowed products are in the same set, now in dimension 34. The two independent rational Delsarte certificates below bound the dense and octad owner counts by 3,610 and 4,738, respectively. Give all 2,268 remaining rows free credit, even if their daughters are mutually incompatible.

An owner can coexist with its two daughters only if $r_x\le1/2$. There can be at most two such nonzero radii: their positive tails have product at least $3/4$ and body contributions at least $-1/4$, with equality requiring antipodal bodies and both radii exactly $1/2$. A pure pair of poles (if allowed, $r_x=0$) occurs only once and cannot coexist with any other $r_x\le1/2$; hence it also costs at most the two extra slots. The total is at most $391004+3610+4738+2268+2=401622$. Owners with unequal north/south radii, nonradial pairs, or a different 34D carrier are not covered.

Rational replay (normalized Gegenbauer convention $G_k(1)=1$; coefficients nonnegative, all relevant off-diagonal values negative):

```python
from fractions import Fraction as Q
D=[1324400769,614502530,1214288004,508579976,1821397136,4197499040,2864709824,3529539840,2120274432,3093304320,3623933952,3428868096,518062080,2998009856,1953759232,3638034432,4278190080]
assert all(x.bit_count()%2==0 for x in D)
def gegen(d,x):
 g=[Q(1),x]
 for k in range(1,5):
  g.append(((d+2*k-2)*x*g[-1]-k*g[-2])/(d+k-2))
 return g
def validate(d,s):
 coeff=list(map(Q,s.split()))
 for j in range(-8,3):
  assert sum(a*b for a,b in zip(coeff,gegen(d,Q(j,8))))<0
 assert min(coeff)>0
 return int(sum(coeff)/coeff[0])
a=validate(32,'0.999 19.761905 125.476190 561.263158 1039.238095 1859.689223')
b=validate(34,'0.999 21.976974 151.105263 701.25 1377.894737 2480.210526')
v=391004+a+b+2268+2
print(a,b,v)
assert v==401622<415364
```
