# A 43D cuboctahedral assignment with 42 interior families

The [configuration](families.txt) has **2,918,346 points**. It reaches the exact maximum of **42 interior families of squared body length 14** for the specified central family, twelve roots and family inequalities. The proof allows arbitrary real heads. Including boundary heads, at most 48 families of length 14 fit. The construction uses 45. The [repository lower bound](../../verifications/improved/dim43-coupled-displacements/) remains 2,947,230.

Run `python3 -B verify.py` in this directory with Python 3.10+ and NumPy. [The verifier](verify.py) checks the construction with integer products, then proves the interior count with rational arithmetic. It uses the geometry and population table from the [P48n family construction](../../verifications/improved/dim41-46-p48-heads/). The inherited inputs are the lattice minimum, gluing and [population formulas](../../verifications/improved/dim41-46-p48-heads/POPULATIONS.txt). It does not enumerate the 40-dimensional shells afresh.

| Squared body length $r$ in scaled units | Families | Points |
|---:|---:|---:|
| 18 | 1 | 1,084,590 |
| 16 | 12 | 1,388,940 |
| 14, interior | 42 | 385,560 |
| 14, boundary | 3 | 27,540 |
| 12 | 58 | 28,710 |
| 10 | 181 | 3,006 |
| Total | 297 | 2,918,346 |

## Construction and scope

Each row gives $r$, the ternary class number $c$ and three integers. Divide the integers by one million to get the head $h$. In scaled units the body has squared length $r$, the head has squared length $s=\|h\|^2$ and the whole vector has squared length $r+s$. Normalize each vector separately. Write $z(c,d)=\mu(c-d)/4$ with ternary subtraction in the stored coordinates. Use the sufficient inequalities
$$
r+s\le18,\qquad
r+r'-18+z(c,d)+2h\cdot k\le\sqrt{(r+s)(r'+\|k\|^2)}.
$$
For two families on the same body shell and class the first four terms on the left of the second inequality become $2r$. For distinct bodies within a family they become $2r-18$. These are restrictions of the model. In particular a pair rejected by a sufficient inequality could still work with better information about individual bodies.

The first thirteen rows specify the entire fixed part of the upper-bound problem. They consist of class 5599 with zero head and twelve **assigned** classes $g_i$ with heads $H_i$, the signed permutations of $(1,1,0)$. For the construction we varied the assignment of the twelve classes, solved for the three coordinates of each additional head and chose a simultaneous E8 relabeling using the population table. Only the final rational data enter the proof. A simultaneous ternary linear isometry preserving $\mu$ transports the **family-count** bound, even if the populations change.

## Interior labels

Take $r=14$ and $s<4$. The central inequality implies $z(c,5599)\le2$. Equality is necessary since $\mu(c)=16$ whereas $\mu(5599)=24$. This leaves 81 classes. A class can occur only once, even including boundary heads. Two copies would require $28+2h\cdot k\le18$, while $\|h\|,\|k\|\le2$.

Put $t=\sqrt{(14+s)18}/2-8$. The central family and the length bound imply
$$
0\le t<1,\qquad s=(2+32t+2t^2)/9.
$$
Against the twelve roots the constraints are $H_i\cdot h\le2+t-e_i$ with $e_i=z(c,g_i)/2$. The verifier obtains only $1,2,3$ for these entries.

For each fixed $t$ the twelve inequalities give a bounded polytope. If it contains a head of the required norm, some vertex has at least that norm by convexity. For every independent triple of rows the intersection of the three active planes is $h=(a+bt)/2$ for integer triples $a,b$. The determinant has absolute value one or two. Intersect the other inequalities and $0\le t\le1$ to get the vertex interval. The test function
$$
9\|a+bt\|^2-4(2+32t+2t^2)
$$
is strictly convex because each active row satisfies $H_i\cdot b=2$ and hence $\|b\|^2\ge2$. Check the endpoints. An interval beginning at one is discarded. When the upper endpoint is one, equality there alone is insufficient. Exactly **57** labels pass this necessary test.

## Disjoint incompatible pairs

For each $v\in\{-1,1\}^3$ group the surviving labels with $e_i=1$ when $H_i\cdot v=2$, $e_i=2$ when the product is zero and $e_i\ge2$ when it is $-2$. In each such group, after multiplying coordinates by the signs of $v$, **all coordinates lie strictly between 0.23 and 0.78**.

To prove this, sort the transformed coordinates $x\ge y\ge w$. The root inequalities imply
$$
x-w\le t,\qquad x+y\le1+t,\qquad y+w\ge-t.
$$
Thus $w\ge-t$. If $w\le0$, all absolute values are at most $t$, contrary to $s>3t^2$ on $[0,1]$. For positive coordinates,
$$
s\le x^2+2y^2\le3(1+t)^2/4.
$$
Indeed, increasing $x,y$ by equal amounts up to $x+y=1+t$ preserves $0\le x-y\le t$ and increases the objective. On that segment check its two endpoints. The last bound gives $19t^2-74t+19\ge0$, so $t<0.28$ and $x\le0.5+t<0.78$. If $w\le0.23$, we would have $s\le3(0.23+t)^2$. Subtract that expression from the formula for $s$. The difference is concave and strictly positive at both ends of $[0,0.28]$.

For two such heads the ratio of corresponding positive coordinates is between $23/78$ and $78/23$, strictly inside $(2-\sqrt3,2+\sqrt3)$. Therefore $4h\cdot k>\|h\|^2+\|k\|^2$. If $z(c,d)\ge4$, the family inequality and the arithmetic-geometric mean inequality demand the reverse weak inequality.

The verifier finds five groups of six containing three disjoint conflicting pairs each. All 30 endpoints are distinct. Hence at most $57-15=42$ interior families fit, attained by the file.

## Boundary heads

For $s=4$, every root gives $H_i\cdot h\le2$ since $c$ differs from every $g_i$. Order the absolute coordinates $x\ge y\ge w$. Then $x+y\le2$ and $x^2+y^2+w^2=4$ give $2xy\le w^2$, forcing $y=0$. There are just six signed axes. Distinct labels cannot share one such head by the family inequality. Hence the 45 families in the file can gain at most another $3\cdot9,180=27,540$ points **on this layer** with this assignment. Whether all 48 fit together remains open.
