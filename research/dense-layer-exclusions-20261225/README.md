# A uniform exclusion bound for six dense layers

Consider the six configurations published by [S. Ma](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses).
Normalize their rows to unit length. For every unit direction in the following
families, **some old row has dot product strictly above 201/400** with that
direction. A new point would require all dot products to be at most 1/2.
No lower bound changes.

In the first group of coordinates (the body), choose any \(m\) positions
and put entries of a common absolute value there, with **arbitrary signs**.
The remaining body entries vanish. Every coordinate after the body is
an independent real number. Normalize the resulting nonzero vector.

| Dimension | Body width | Range of \(m\) | Free real coordinates | Comparison count |
|---:|---:|---:|---:|---:|
| 32 | 32 | 19–32 | 0 | 353,024 |
| 35 | 32 | 20–32 | 3 | 456,344 |
| 36 | 32 | 20–32 | 4 | 537,496 |
| 37 | 32 | 20–32 | 5 | 594,440 |
| 39 | 36 | 27–36 | 3 | 840,980 |
| 40 | 40 | 25–40 | 0 | 1,212,400 |

The conclusion also excludes every unit vector within Euclidean distance
\(1/400\) of one of these directions, by Cauchy–Schwarz. The proof uses
only the sign layers and the selected roots and stars below. Changing
arbitrarily many signed octads cannot remove this obstruction. Exchanges
that change the rows used here, sparser directions and more general amplitude
profiles remain possible.

## Reproduction

The two checks run offline with a C++20 compiler and Python 3.10 or later.
Run these commands from this directory. The first check recomputes covering
bounds from the included binary check columns. The second uses those
bounds to check the geometric inequalities by integer and rational arithmetic.

```sh
g++ -std=c++20 -O3 -Wall -Wextra radii.cpp -o /tmp/kissing-radii
/tmp/kissing-radii < checks.txt > /tmp/kissing-radii.txt
diff -u result-radii.txt /tmp/kissing-radii.txt
python3 bounds.py > /tmp/kissing-bounds.txt
diff -u result-bounds.txt /tmp/kissing-bounds.txt
```

To audit the identification of the layers, run the additional extraction
check with NumPy and the six original archives from the linked revision.
Use standard Python with assertions enabled. Set `W` to the directory
containing `d32.npz`, `d35.npz`, `d36.npz`, `d37.npz`, `d39.npz` and
`d40.npz`.

```sh
python3 extract.py "$W" > /tmp/kissing-checks.txt
diff -u checks.txt /tmp/kissing-checks.txt
```

This checks the required rows of the source configurations. It does not
reverify their full pairwise separation. In particular, no lower bound in
the results table relies on this computation.

## Puncturing the binary codes

For each affine sign layer the extractor checks its size, distinctness
and affine rank by elimination over the binary field. Each line in
`checks.txt` lists the length and the check columns as integers. Equal
column lists are stored once. The length-36 line additionally gives the
six affine offsets relative to the first one. Each shorter line ends
with a flag marking the 32-coordinate code on the last four blocks in
40D. This code gets an additional test with three erasures per block.

For a syndrome \(s\), let \(D(s)\) be the smallest number of columns
whose binary sum is \(s\). The checker computes this function by
successively allowing each column. After erasing the columns in \(E\),
the distance becomes

\[
 D_E(s)=\min_{z\in\mathrm{span}(E)}D(s+z).
\]

The search enumerates erasure sets whose entire translated span stays at
distance at least the specified threshold \(r\). It suffices to start at
syndromes with \(D(s)=r\). If a projected distance is at least \(r\),
a shortest path to the projected code visits a point at distance exactly
\(r\). Choose its representative attaining the minimum above. A branch
can be discarded as soon as any translated syndrome falls below \(r\).
Further erasures can only decrease a distance.

| Original length | Number of erasures | Upper bound on projected radius |
|---:|:---|:---|
| 24 | 0 / 1–4 / 5–8 / 9 or more | 4 / 3 / 2 / 1 |
| 32 | 0 / 1–3 / 4–8 / 9 or more | 6 / 5 / 4 / 3 |
| 36 | 0 / 1–3 / 4–7 / 8 or more | 8 / 7 / 6 / 5 |

At length 36 the threshold-six search reaches 1,468 pairs of starting
syndrome and seven erased columns. For each it checks that every eighth
erasure lowers the distance and that one of the six offsets has projected
distance at most three. This last assertion also holds whenever the
first layer has projected distance six after seven erasures, since
translating by erased columns preserves all six projected distances.

## From radii to inequalities

Give all old rows length \(\sqrt N\), with \(N=32\) except in 39D,
where \(N=40\). Consider any test vector satisfying the old dot product
caps \(N/2\), without requiring a particular length. The checker bounds
its squared length strictly below \(N/(201/200)^2\). Scaling a hypothetical
unit direction with all normalized dot products at most \(201/400\)
to length \(\sqrt N/(201/200)\) gives a contradiction.

Write \(b\) for the common body magnitude. On \(s\) active body
coordinates a sign layer of projected radius at most \(R\) gives a
body contribution at least \((s-2R)b\). This holds for every affine
translate. In 32D we use the whole sign layer. In 40D each of five
layers omits one block of eight. Omitting a least occupied block retains
at least \(m-\lfloor m/5\rfloor\) active entries. The checker minimizes
\(s-2R\) across all possible retained sizes.
When \(m=25\), retaining only 20 requires exactly five active
coordinates in each of the five blocks. For this case the additional
balanced search in the marked code checks that the projected radius
on the last four blocks is at most two.

### Dimensions 35, 36 and 37

The 32-coordinate layer gives \((m-2R)b\le16\). Let \(u_i\) be
the absolute values in the tail, indexed from zero. The other layers
omit one body block of eight and put entries of magnitude two on
a tail pair. For each of the four possible sign choices the remaining
24 coordinates form an affine binary code. Thus

\[
 (s-2R)b+2u_i+2u_j\le16.
\]

The checker minimizes the coefficient of \(b\) over feasible retained
sizes. In 37D with \(m=20,21,24\) it also uses the joint distribution of
active positions in the four blocks. For every tuple of block counts
summing to \(m\) it computes all four coefficients, one per omitted
block. A tuple can be skipped if a retained tuple has coefficients at
most as large in all four positions.

A pair carrying all four roots gives \(u_i+u_j\le4\). In 37D three
tail pairs instead use stars, with center and leaf respectively
\((1,0),(0,4),(1,2)\). For each choice of their signs, averaging the
corresponding stars cancels all remaining coordinates and gives
\(2u_i+u_j\le8\). Body-to-tail roots also give \(u_i\le4\)
and, in 37D for \(i>0\), \(b+u_i\le4\). The extractor checks that
there are enough such roots to reach every allowed body support.

The inequalities cut a bounded polytope from the initial box
\([0,2]\times[0,4]^{d-32}\). The sign-layer bound already implies
\(b\le2\). The maximum of the convex squared norm occurs at a vertex.
The checker clips by one inequality at a time, retaining all inside
vertices and intersecting each crossed edge with the cutting plane.
Endpoints of an edge in dimension \(k\) share at least \(k-1\)
active constraints. The checker also tests that no third vertex shares every constraint
active at both endpoints. This identifies the edges even at degenerate
vertices. Coordinates are stored
with a common integer denominator.

### Dimension 39

Divide each dense row by six. Its body consists of 36 signs, and its
tail belongs to three orthogonal antipodal pairs of length two.
Write \(t\) for the test tail norm. One direction contributes at
least \(2t/\sqrt3\), hence

\[
 (m-2R)b+23t/20\le20.
\]

For \(m=29\) and \(t\le1/2\), the seven-erasure check gives a
second bound \(23b-2t\le20\) when the first layer has distance
six. If its distance is smaller, the first layer itself gives at least
\(19b-2t\). In either case \(19b\le21\).

After scaling the roots to length \(\sqrt{40}\), every pair of tail
magnitudes sums to at most \(L=\sqrt{20}\). The largest magnitude
\(v\) also satisfies \(v+b\le L\). When \(v\le L/2\), we have
\(t^2\le15\). Otherwise \(t^2\le v^2+2(L-v)^2\), whose maximum
on the allowed interval occurs at an endpoint. This gives
\(t^2\le20\) always, and \(t<3.9\) when \(b\ge0.72\).
The remaining one-variable squared-norm bounds are convex quadratics,
so only endpoints need testing.
