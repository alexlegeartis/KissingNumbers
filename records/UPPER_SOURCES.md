# How to read the upper-bound history

[Timelines in 1–96D](UPPER.md) &emsp; [Contributors](UPPER.md#spheres-excluded) &emsp; [Intervals](upper-summary.csv) &emsp; [Decreases](upper-chronology.csv) &emsp; [Dated sources](upper-literature.csv) &emsp; [Certificate checks](../upper_bounds/FAST.md)

For each dimension $d$, $\tau(d)$ is the maximum size of a set of unit vectors with pairwise inner products at most $1/2$. Every entry concerns unrestricted configurations. A proof for lattices, antipodal codes, or a prescribed family alone cannot change this upper bound.

## Counting

Begin at the elementary integer bound in the dimension’s heading. For each source, compare its integer $V$ with the smallest earlier integer $U$. Only $V<U$ creates a row. The next comparison starts at $V$. A proof excluding size $N$ gives $V=N-1$, since larger codes have subsets of size $N$. An inequality $\tau(d)\le x$ gives $V=\lfloor x\rfloor$. The tables omit ties, weaker results and changes confined to the fractional part.

* [6D](UPPER.md#6d) and [7D](UPPER.md#7d) stop at 75 and 130, respectively, from [Kremer’s Wave 5](https://github.com/calistra-labs/calistra-math-proofs/blob/81edfc84dfdf82e794148a087cc53072f03b4689/README.md). Subsequent refinements leave both integers unchanged.
* In [9D](UPPER.md#9d), [reaching 361 here](../upper_bounds/COMMON.md) leaves Kremer’s contribution intact. [Excluding 361](../upper_bounds/NEIGHBORS.md) earns one.
* Contributions start on 30 August 2026. A team shares one entry. The whole decrease $U-V$ belongs to the contributor at that step, even if a later record overtakes it. The percentage ranking uses the total decrease divided by the opening upper bound, separately in each dimension.
* Adding reductions across dimensions measures the change in the listed ceilings. It says little about mathematical difficulty. The figure splits the totals at 48D because the numbers and the starting evidence differ substantially.

## Reading dates and evidence

The [source index](UPPER.md#sources) and the links beside each step give the evidence for that row. **Formula** means we evaluated a theorem from that period. **Documented** dates a source confirming the bound. The first result may be older. **Comparison** is a retrospective starting value. These labels preserve the distinction between calculations, reports and proofs. For steps from the same year, the general formula precedes the specialized calculation. This convention does not imply publication priority.

This reconstruction has gaps in historical coverage. In particular there are fewer individual reports above 24D. The record in a row is the best among the sources found up to that step. We have not independently certified all the earlier numerical SDP tables. The [current proof archive](../upper_bounds/) includes exact checks in all 87 open dimensions from 9D through 96D.

### Elementary

Two rays on a line permit two neighbours. On the circle consecutive points need gaps of at least 60°, so there are at most six. Equality holds in each case. [Kepler’s 1611 discussion and the 1694 question](CHRONOLOGY.md#landmarks) give historical context. The 3D debate concerned a possible thirteenth neighbour. The [1953 paper](https://doi.org/10.1007/BF01343127) supplies the accepted exclusion.

### Caps

In dimensions 3–96, caps of angular radius $\pi/6$ around the directions of the neighbours have disjoint interiors. With $k=d-2$ and $I_k(x)=\int_0^x \sin^k(t)\,dt$, the initial bound is $\lfloor I_k(\pi)/I_k(\pi/6)\rfloor$. We leave this geometric comparison undated.

[Rankin (1955), equation (14)](https://doi.org/10.1017/S2040618500033219) uses weighted caps of radius $\pi/4$. For $r=1/\sqrt 2$ the bound before rounding is

$$
\frac{r I_k(\pi)}{2\left(r^{d-1}/(d-1)-r I_k(\pi/4)\right)}.
$$

[The evaluator](upper_math.py) starts with $I_0(x)=x$, $I_1(x)=1-\cos x$ and applies $k I_k=(k-1)I_{k-2}-\cos x\sin^{k-1}x$. Rational endpoints enclosing $\pi,\sqrt3,r$ must give identical floors.

### Simplex density

Coxeter proposed the comparison in 1963. We use [Böröczky’s proof in 1978](https://doi.org/10.1007/BF01902361). The [survey, equation (2)](https://www.math.bas.bg/serdica/2012/2012-507-522.pdf#page=4) expresses the result in terms of Schläfli functions. Here is the equivalent volume calculation used for dimensions 3 through 96.

Let $F(n,t)$ denote the fraction of $S^{n-1}$ cut out by the positive cone of $n$ unit vectors with common inner product $1/t$. The regular spherical simplex has $t=2$. Projecting its other vertices onto the tangent plane at a vertex and normalizing gives $t=3$. The simplex density bound compares the sum of the $n$ congruent cap sectors with the simplex volume. Cancelling the full cap fraction gives

$$
\tau(n)\le n\,F(n-1,3)/F(n,2).
$$

To compute $F$, change variables in a radial Gaussian integral to the cone generators. Their Gram matrix is $G=((t-1)I+J)/t$ with $J$ all ones. Write the nonnegative coefficients as $rU$, where $U$ is uniform on the standard simplex $\sum_i U_i=1$. The Jacobian contributes $\sqrt{\det G}\,r^{n-1}$. Integrating over $r$ gives

$$
F(n,t)=\frac{\sqrt{\det G}\,\Gamma(n/2)}{2\pi^{n/2}(n-1)!}
  \sum_{m\ge0} c_m B_{n,m},\qquad
B_{n,m}=E[(1-\sum_i U_i^2)^m],\qquad
\frac{c_m}{c_{m-1}}=\frac{(n+2m-2)(t-1)}{2mt},\quad c_0=1.
$$

For $q=\sum_i U_i^2$, the simplex monomial integral gives $E[q^j]=(n-1)!\,j!\,[x^j]g(x)^n/(n+2j-1)!$ with the formal series $g(x)=\sum_{i\ge0}(2i)!\,x^i/i!$. Using $4x^2g'=(1-2x)g-1$ and the binomial expansion of $(1-q)^m$ yields

$$
B_{n,m}=\frac{n-1}{n+2m-1}\left(B_{n-1,m}+\frac{2m}{n}B_{n,m-1}\right).
$$

Here $B_{n,0}=1$ and $B_{1,m}=0$ for $m>0$. The evaluator rounds each division outwards, bounds the tail after term 420 by a geometric series using $B_{n,m}\le1$ and decreasing coefficient ratios, then checks both floors agree. It reproduces all 21 tabulated values in 4–24D before extending the comparison through 96D.

### Linear and semidefinite programming

* [Levenshtein’s universal bound in Boyvalenkov et al. v1](https://arxiv.org/pdf/1507.03631v1#page=5) uses the interval in Theorem 2 containing $s=1/2$. We evaluate the normalized Gegenbauer polynomials by rational recurrence. The sign tests for adjacent Jacobi polynomials follow from multiplication of the weight by $1-x$ or $1-x^2$. The [SCOD table, §3.7](https://www.researchgate.net/publication/254810076_Applications_of_polynomials_to_spherical_codes_and_designs) provides numerical checks, including 282,687 in 25D. The calculation uses the theorem directly where a later paper’s comparison column differs.
* In 1979 [Odlyzko and Sloane](https://doi.org/10.1016/0097-3165(79)90074-8) and Levenshtein independently obtained the exact upper bounds in 8D and 24D. In 17D we retain the stronger 12,215 in the original table. [Pfender v2, Table 1](https://arxiv.org/pdf/math/0501493v2#page=12) distinguishes the weaker LP value of 12,218 and cites [Conway and Sloane, third edition](https://link.springer.com/book/10.1007/978-1-4757-6568-7) for the comparison values in 25D and 26D.
* [Bachoc and Vallentin v1](https://arxiv.org/abs/math/0608426v1) introduced the three-point SDP bounds. The [February 2009 (v1)](https://arxiv.org/abs/0902.1105v1) and [May 2009 (v2)](https://arxiv.org/abs/0902.1105v2) tables of Mittelmann and Vallentin give separate integer steps. [Leijenhorst’s thesis, §7.4](https://www.daviddelaat.nl/PhD_thesis_NMLeijenhorst.pdf#page=83) discusses the numerical status of the 11–23D floors and the separate verification of the 6D bound.
* [Leaps in Bounds](https://github.com/daniel-munro/leaps-in-bounds/blob/main/literature/bounds/kissing-number.csv) supplied the small-dimensional historical table and leads to the primary papers, including Leech and Sloane’s Table I, Boyvalenkov’s 1994 corrections and the early preprint versions. Each retained decrease links to its evidence in the timeline.

## Opening comparisons

* **1–48D** use the [August transcription](../verifications/closed/dim32-44-ers-audit/data/cohn_upper.json) of [Henry Cohn’s table](https://cohn.mit.edu/kissing-numbers/), checked on 26 August as described in [the registry](../common/published.py). The builder checks the transcription against all 49 rows of the [archived HTML](../verifications/closed/dim32-44-ers-audit/data/cohn_kissing.html). The six exact cases have one merged cell followed by a ratio of 1. In 25–48D we use the figures attributed to Leijenhorst and de Laat in reference 10 of the archive. We could not date all the original calculations. Their [2022 preprint (v1)](https://arxiv.org/abs/2202.12077v1) stops at 23D.
* **49–96D** use the integer floors of the unrestricted two-point LP, frozen at the [26 December release](https://github.com/alexlegeartis/KissingNumbers/blob/56279d4b7e69eabeda31fdbcec4bfa017452a9be/upper_bounds/bounds_9_96.csv). The [certificate checker](../upper_bounds/two_point.py) verifies the comparison over all degrees. We use this as a conservative starting point for the race. Recomputing the opening comparison earns nothing.
* **72D** has the same number in both comparisons. The [August HTML row](https://github.com/alexlegeartis/KissingNumbers/blob/75a4047263135c4b4a84b9dd58c4bbbbf03177bd/verifications/closed/dim32-44-ers-audit/data/cohn_kissing.html#L606-L612) establishes the earlier integer, although the cited paper does not tabulate it. [The later MIT archive](https://dspace.mit.edu/entities/product/ad2b4535-57ab-43dc-8b6e-6a18c4001c0d) ends at 48D.

### October 72D bound

The [72D history](UPPER.md#72d) dates the conditional cap bound of 2,545,610,861,876 to the project's calculation on 29 October. The [26 December release](https://github.com/alexlegeartis/KissingNumbers/blob/56279d4b7e69eabeda31fdbcec4bfa017452a9be/upper_bounds/EXTENDED.md?plain=1#L106) records that earlier value. The project withdrew its claim of literature priority. The comparison here uses the independently certified two-point floor of 2,545,617,287,927.

The original October witness is outside this archive. The [public checker](../upper_bounds/README.md#replay) verifies the stronger December bound of 2,545,570,257,244 with `python -B -S -m upper_bounds --before-projection 72`. The [current certificate](../upper_bounds/LAYERS.md#comparison-with-december-27) gives 2,545,567,277,226.

## Publication order in the race

The race uses dated integer bounds reported in papers, certificates and releases. An explicitly uncertified numerical candidate alone does not displace a race record. We use Moscow time. For project calculations, a commit timestamp can precede public release. A date without a time keeps its reported precision.

* [Cai, Jiang, Luo and Yu’s 25 November paper](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/blob/af950fa780cd8066d2e5194731695049d06f9b73/main.pdf) distinguishes numerical predictions from rigorous rounding. We use the [rational certificate releases](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound), including both stages in 16D and 17D.
* On 8 December, [Kremer’s wave 1](https://github.com/calistra-labs/calistra-math-proofs/commit/80eb0e19026efb154e103d5dd8c4595838fcb38c) reported 16,380 in 18D shortly before [the other certificate](https://github.com/jyyskywalker/Kissing_Number_Numeric_Upper_Bound/commit/f10018b2b949048b37412114e110ddc6b176e6c1). In 16D and 17D the order was reversed. The dates assign each reduction once.
* Gu’s [first version](https://doi.org/10.5281/zenodo.25199928) on 14 December reduced three bounds. [The next version](https://doi.org/10.5281/zenodo.25202749) added three more. The timestamps use DOI registration. The [15 December version](https://doi.org/10.5281/zenodo.25225801) and [Kremer’s comparison](https://github.com/calistra-labs/calistra-math-proofs/blob/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-upper-bounds/december-17/bounds.tsv) preserve those integers.
* Repository history uses the full history of commits changing [the original exclusion certificates](../upper_bounds/certificates.json) or [the release CSV](../upper_bounds/bounds_9_96.csv). Reference rows and repeated entries carry no credit. For example, the [27 December projected bounds](https://github.com/alexlegeartis/KissingNumbers/commit/920777bec7fc341cd4c8e95486ba46356c91a21b) are dated by the source commit, six minutes before the merge.
* The [29 December calculations](../upper_bounds/LAYERS.md#fixed-coefficients) first used two height layers and then sixteen, with the same coefficients. Both steps share a timestamp. The [final release](../upper_bounds/LAYERS.md#comparison-with-december-27) also considered refitted coefficients and kept the strongest certificate in each dimension.

## Maintenance

Use a full Git checkout and Python 3.10 or later. [The builder](build.py) reconstructs both histories offline. For another historical entry, add a unique ID, date at its known precision, evidence type, credit, method, space-separated dimension=value pairs, link and notes to [upper-literature.csv](upper-literature.csv). Keep refinements from a shared source in their documented order. New proof releases are read from Git. Extend the method names in [upper.py](upper.py) when adding a new certificate family.

Run the following from the repository root, observing the [CPU reservation](../AGENTS.md).

~~~sh
python3 -B records/build.py
python3 -B records/build.py --check
python3 -B -m unittest discover -s records
~~~

The tests check integer chains, published landmarks, scoring, opening comparisons, archived snapshots, current intervals and the figure. The [independent proof replay](../upper_bounds/FAST.md) covers the current certificate archive. Older rows rely on their cited sources.
