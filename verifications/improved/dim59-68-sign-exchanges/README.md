# Binary support and sign exchanges in 59–68 dimensions

We keep the [binary projections](../dim59-68-binary-projections/) and replace the
16-site supports and their shared parity checks. In 65–68D we also change the
attached 14-site supports. Two new 12-site layers contribute to 67D and 68D.
The gains below are relative to the preceding certificate in each dimension.

| Dimension | Lower bound | Gain | 16-site sign words | Further room on the same 16-site supports, at most |
|---:|---:|---:|---:|---:|
| 59 | **58,603,942** | +1,084,384 | 25,749,312 | 140,480 |
| 60 | **91,455,752** | +2,233,556 | 34,704,608 | 336,928 |
| 61 | **133,619,738** | +6,739,200 | 48,122,216 | 186,008 |
| 62 | **192,253,092** | +11,831,144 | 64,311,568 | 169,712 |
| 63 | **256,280,626** | +17,297,296 | 84,288,992 | 227,872 |
| 64 | **449,150,112** | +23,090,552 | 109,244,832 | 353,888 |
| 65 | **456,326,306** | +24,957,576 | 109,244,832 | 353,888 |
| 66 | **468,221,094** | +26,405,732 | 109,244,832 | 353,888 |
| 67 | **487,660,716** | +28,848,424 | 109,244,832 | 353,888 |
| 68 | **523,992,248** | +35,051,568 | 109,244,832 | 353,888 |

## Replay

Run here with Python 3.10+, SymPy and a C++17 compiler. Keep the sibling
packages in the repository. No search or download is required.

```sh
python3 -B verify.py
```

[verify.py](verify.py) reuses the [parent verifier](../dim59-68-binary-projections/verify.py)
and its C++ intersection checker in a temporary directory. The six `body*.gz`
files use the [parent record format](../dim59-68-binary-projections/#data).
The 64D list is common to 64–68D. [expand.py](expand.py) regenerates the
attached lists from [translation representatives](orbits/). The replay
checks 419 quadratic cosets and 8,266,031,633 support comparisons in 43
tests, then verifies the 12-site layers, compares every term with
[claims.json](claims.json) and checks the two bounds below.

## Ordinary supports

Use the 64 coordinates of $\mathbb F_2^6$. The union of 80 cubic translates
of $\mathrm{RM}(2,6)$ spans a binary space $R$ of dimension 30. Each ordinary
support $S$ has size 16, belongs to $R^\perp$ and avoids the deleted positions.
Use unit magnitudes and encode minus by one. Impose odd total parity in
59–63D and even parity in 64–68D. For each distinct pair with intersection
of size nine or ten we assign opposite parities on eight common sites.
At least one mismatch then gives product at most $10-2=8$. Every other
intersection has size at most eight. The checker counts all pairs requiring
a constraint and verifies that the list covers them without repetition.

Row-reduce the consistent affine system on $S$. Let $r$ be its rank and $m$
the largest number of identical columns. Within each class of identical
columns label the positions consecutively from zero. Append the binary
digits of the labels as homogeneous checks. Restricting to a largest class
proves independence modulo the original rows. This gives
$2^{16-r-\lceil\log_2 m\rceil}$ words before tail selection. Parity excludes
odd differences and distinct columns exclude weight two, so the minimum
distance is at least four. In 64–68D, 53,248 of the 53,515 supports have
final rank five.

In 59D use ordered sites $(62,42,23)$ and in 60D use $(3,23,42,62)$.
When three sites are occupied all three signs must be positive. In 59D
exclude $(0,-,-),(0,-,+),(0,+,-),(+,-,0)$, where zero denotes absence.
Count the intersection with each allowed pattern by elimination. The
dense signs have even parity on $S$ by orthogonality. Below 64D an even
tail mismatch count forces an ordinary mismatch. From 64D on, reversing
one sign on an occupied multiplier site forces a mismatch. The replay
includes all profile inequalities, four-site vectors and pure directions
of the parent construction.

## Attached supports

For each cubic label 2422, 5073 and 6823 take 180 orbits of size 64 under
translation. Each orbit file begins with the 180 pairs of representative
and assignment, followed by pairs of orbit indices, a translation, two
local masks and a parity. The tail axes in 67D are respectively
$\{0,2\},\{0,1\},\{1,2\}$. In 68D an orbit can instead use the complementary
pair. Use even total parity and the same intersection rule within each
assigned pair. Across different classes at most seven ordinary sites meet
and the tail product is at most one. Complementary pairs have zero tail
product. All intersections with the 16-site layer have size at most eight.
For 65D keep the equal-sign tails of class 5073 on a line. For 66D keep
equal signs in all three classes and place these lines at 0°, 60° and 120°.

The 480 supports in [weight12.txt](orbits/weight12.txt) meet one another
in at most four places. The checker verifies all 114,960 such pairs and
50,662,560 comparisons with the 16- and 14-site layers, bounded by eight
and six respectively. Write $H_n$ for the kernel of the binary matrix with
columns $(1,j)$ for $0\le j<n$, using four digits for $j$. For $n=12,16$
the dimensions are 7 and 11 and the minimum distance is four.

* In 67D use tails $\pm2e_i$ with the three cosets of $H_{12}$ given by
  masks 0, 3 and 5 according to axis. The cosets have mutual distance at
  least two. On one support, identical, opposite and orthogonal tails
  give product bounds $12-8+4$, $12-4$ and $12-4$. This adds 368,640 points.
* In 68D append all four tail sites and use $H_{16}$, adding 983,040 points.

The mixed bounds are $4+4$ between distinct 12-site supports and $6+2$
against attached words. The replay checks dense and pure-tail comparisons
at the corresponding norms.

## What changing the signs can still achieve

[sign_bounds.py](sign_bounds.py) allows even nonlinear codes. First retain
the supports and the stated tail rules, leaving every other layer fixed.
For each prescribed pattern on $k$ sites the remaining code has size at
most $A_2(16-k,4)$. Sum over allowed patterns and cap at 2,048 per support.
Subtract the retained count to get the last column of the table. These
are upper bounds on possible gains. They need not be attainable.

Now also retain the shared equations with their right hand sides and the
total parity. For each consistent tail pattern recompute $r,m$ including
the fixed sites. Prescribing all bits outside a largest identical-column
class leaves one parity equation on that class. There are exactly
$2^{16-r-m+1}$ feasible outside assignments, each allowing at most
$A_2(m,4)$ words. Summing these bounds **equals the retained count** in
every dimension. Thus no change of the final code alone can add a point
under these additional restrictions.

For lengths 1 through 8 the bounds used are 1, 1, 1, 2, 2, 4, 8 and 16.
Use the distance condition up to 4, the sum of pairwise distances
$4\binom M2\le m\lfloor M^2/4\rfloor$ for 5 through 7, and the Hamming
bound after puncturing for 8 and 16. For lengths 13 and 14 use 256 and
512 by puncturing and [Best and Brouwer](https://ir.cwi.nl/pub/6915/6915D.pdf).
These are the only lengths needed. Larger changes to supports, layers
or projections remain open.
