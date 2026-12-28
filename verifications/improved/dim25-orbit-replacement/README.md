# 197,601 kissing points in dimension 25

The included integer directions prove **K(25) ≥ 197,601**, one point above
[S. Ma's 197,600-point configuration](https://github.com/seanmamasde/llmcosolver/blob/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing/witnesses/d25.npz).
The starting geometry also draws on
[Takhanov's 25D construction](https://github.com/k-nic/KissingNumbers/tree/fde032ddd235aa146bfc1ad37e8f46ba8250c08c/version3/certificates/dim25)
and the [earlier Leech shell work](https://github.com/alexlegeartis/KissingNumbers/tree/faa01c0/verifications/improved/dim25-31-leech-recombinations/).
The proof uses the supplied points alone. It leaves the optimal value open.

## Check the bound

Run in this directory with Python 3.10+ and NumPy. The two data files, the
Leech shell generator and the verification code are included. No downloads
or numerical search are required.

~~~sh
python verify.py --workers 8 --export points25-export.txt
~~~

The export uses a new file, with 25 decimal integers per line and no header.
Normalize each row separately to get unit vectors. A second verifier reads
that plain text directly. It needs C++17, OpenMP and GMP with its C++ headers.

~~~sh
g++ -std=c++17 -O3 -march=native -fopenmp check_pairs.cpp -lgmpxx -lgmp -o check25
OMP_NUM_THREADS=12 ./check25 points25-export.txt
~~~

Both [Python](verification.txt) and [C++](independent.txt) count
**19,522,978,800 unordered pairs**, including **435,574,658 at 60 degrees**
and **zero below 60 degrees**. [claims.json](claims.json) records the SHA-256
of the full text export with LF line endings and the input file digests.
Some coordinates have 189 bits. Converting the rows to ordinary floating
point before checking the angles loses essential information.

## Construction

Use the 196,560 minimal vectors of the Leech lattice with squared norm 32.
Embed them by appending a zero coordinate. The shell ordering comes from
[leech.py](leech.py) and [golay.py](golay.py) under the included [license](LICENSE).
The search used a coordinate permutation of order 11 fixing two of the
first 24 coordinates and the new axis.

| Zero-based rows in the export | Count | Construction |
|---|---:|---|
| 0–131 | 132 | Two directions at each of 66 split sites |
| 132–135 | 4 | Four more directions fixed by the permutation |
| 136–2,016 | 1,881 | Displacements of 171 shell orbits of size 11 |
| 2,017–4,929 | 2,913 | Three points on each of 971 circles |
| 4,930–197,600 | 192,671 | Unchanged shell sites indexed by [shell.npy](shell.npy) |

The first 4,930 rows are in [directions.txt.gz](directions.txt.gz).
Each circle uses two shell endpoints $M+D$ and $M-D$, where
$\|M\|^2=20$, $\|D\|^2=12$ and $M\cdot D=0$. Its points take the form
$(M+D\cos a,\sqrt{12}\sin a)$. The final triples include 22 original
endpoints at height zero. They are counted only in the circle block.

The construction replaces 1,942 endpoints by 2,913 points, splits
66 other sites in two, and introduces four more directions. The displaced
orbits preserve their cardinalities. Thus the count is

$$196560 + 971 + 66 + 4 = 197601.$$

### Choosing the split sites

Let $s_1,s_2,s_3$ be the three doubled circle directions in the order of
the groups of 552, 286 and 133 circles. Keep shell points $u$ with
$(u\cdot s_1,u\cdot s_2,u\cdot s_3)=(8,0,0)$ and $u\cdot M\le 8$
for every center of the last two groups. This leaves 990 sites in 90 orbits.
Join two sites exactly when their inner product is 16. The graph is
100-regular. There are exactly **200** choices of six orbits whose induced
graph has maximum degree at most two. This enumeration concerns the stated
pool and symmetry.

The reference sites form 22 disjoint paths on three vertices. The new
selection retains 11 of those 66 sites and replaces 55. Its components are
11 paths on three vertices and 11 triangles. The additional direction came
from jointly adjusting the new pairs, the four fixed directions, the
circle parameters and the neighboring shell sites. For 35 nearby orbits
the search chose separate heights along meridians. In 20 of them the
heights vary around the orbit, breaking the original cyclic symmetry.

The optional structural checks use the integer arrays in [layout.npz](layout.npz).

~~~sh
python structure.py
python orbits.py
python orbits.py --source /path/to/original/d25.npz
~~~

The last command checks the hash of Ma's original file, decodes its signed
base-$2^{62}$ coordinates and recovers the 66 sites. At squared norm 32,
each site has exactly one source direction of each sign with absolute
height above 2 and product with the site above 24. This comparison uses
integer squares throughout.

### Preserving exact contacts

The continuous search alternated sparse linearized steps with normalization
on spheres or circles. Near the end, we returned small displacements to
zero and imposed some linear contact equations exactly. Here is the
identity used for a pair of rows in the same orbit. Write $u,v$ for their
initial sites and $w=u-v$ for a shell vector, with both $w,-w$ retained.
For new rows $x,y$ of squared norm 32, impose $x\cdot w=y\cdot(-w)=16$.
Then

$$x\cdot y = 16-\tfrac12\|x-y-w\|^2 \le 16.$$

[structure.py](structure.py) checks 24 such pairs of support equalities
on orbit representatives. A rational parametrization preserves them.
For a site $u$, let $r$ be its projection onto the subspace perpendicular
to its fixed supports. Set $R=r\cdot r$ and take a rational vector $t$ in
that subspace perpendicular to $r$. The rational row

$$u + \frac{2R t-2(t\cdot t)r}{R+t\cdot t}$$

preserves the norm and all the fixed products. For the circles one can use
$\cos a=\pm(12-b^2)/(12+b^2)$ and $\sqrt{12}\sin a=24b/(12+b^2)$
with rational $b$. Clearing denominators and removing common factors gives
the integer rays in the certificate. No convergence assumption enters the proof.

## Why the all-pairs check is exact

For integer rows $p,q$, only a positive product needs the comparison

$$4(p\cdot q)^2\le(p\cdot p)(q\cdot q).$$

To reduce the number of large-integer multiplications, represent a ray by
$x=S\sqrt{32}\,p/\|p\|$ and truncate its coordinates toward zero to get $X$.
Each absolute coordinate of $X$ is computed by integer square root of
$\lfloor32S^2p_i^2/(p\cdot p)\rfloor$. Thus $\|x-X\|<5$ and
$\|X\|\le\sqrt{32}S$. The same holds for $y,Y$. Consequently

$$|x\cdot y-X\cdot Y| < 10\sqrt{32}S < 57S.$$

A truncated product below $16S^2-57S$ is strictly safe. Every remaining
candidate goes to the integer comparison above, except that two exact shell
rows can be checked directly. The Python verifier uses $S=2^{23}$.
Products and partial sums of the truncated integers have absolute value
at most $32S^2=2^{51}$ by Cauchy–Schwarz. Binary64 matrix multiplication
therefore evaluates those integer sums exactly. The C++ verifier uses
$S=2^{12}$, signed 16-bit coordinates and signed 32-bit sums bounded by
$2^{29}$. Its wider screening interval sends more pairs to GMP. Both
verifiers visit every unordered pair and check the shell itself.
