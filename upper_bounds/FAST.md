# Faster exact replay from 9D through 96D

From the repository root, use Python 3.10+ and a C++17 compiler with
`__int128` and thread support. The default run covers all 87 entries in
the [CSV](bounds_9_96.csv). Supply `24` explicitly to include the known
sharp LP example. In a shell with `seq` the last command covers all 88.

```sh
python -B -S -m upper_bounds --jobs 12 9
python -B -S -m upper_bounds --jobs 40
python -B -S -m upper_bounds --jobs 40 $(seq 9 96)
```

A full current replay also checks the [87 Pfender comparisons](PFENDER.md).
Add `--compact` to reconstruct the shorter global coefficients and replay
the same bounds. Use `--before-ranks` for the December 29 targets.
The [controlled tests](SYNTHESIS.md#replay) run separately.

Choose a job count that fits the machine. The default is one. The
[driver](__main__.py) compiles the integer checker once per run.
It schedules the larger trees first. With $J$ jobs for $m$ rows, each
worker gets at least $\lfloor J/\min(J,m)\rfloor$ slots. The 9–23D
checks get at least $\lfloor J/12\rfloor$, and 18D gets at least
$\lfloor J/4\rfloor$ because of its larger tree. Refined 25–48D rows get
at least $\lfloor J/16\rfloor$ slots. Slots are reserved
until that row finishes. A worker waits while its C++ checker uses
the assigned slots. Results appear in the requested order.

* **9D** combines [projected 8D inequalities](NEIGHBORS.md),
  [common-neighbor counts](COMMON.md) and [bisector inequalities](BISECTORS.md).
* **10–23D** use [adaptive bisectors](ADAPTIVE.md) and dimension-specific counts.
* **25–48D** use [refined coupled edges](REFINED.md).
* **24D** uses the polynomial
  $(t+1)(t-1/2)[(t+1/2)(t+1/4)t(t-1/4)]^2$.
  It is nonpositive on $[-1,1/2]$. An exact Gegenbauer expansion
  verifies nonnegative coefficients, $f_0>0$ and $f(1)=196560f_0$.
  Summing over ordered pairs gives the upper bound. This control is
  outside the improvement table.
* **49–96D** use [common neighbors at different heights](LAYERS.md) and
  [check the pure two-point LP comparison over all degrees](BANDS.md).

For the [December 27 release](PROJECTED.md), the 88-row replay with
`--jobs 40` took **304.4 seconds** on a shared
128-logical-CPU AMD EPYC 7543 host, including compilation. The 48 refined
49–96D rows alone took 7.4 seconds with 24 processes. The previous 88-row
release took 259.6 seconds in a separate run. Host load varied.
The standalone 10D, 23D and 25D full-degree controls visited 229,758,
63,873 and 76,841 boxes. These figures measure replay of the saved
certificates. Finding the coefficients takes additional time. The optional
[9D optimizer](COMMON.md#repeating-the-numerical-search) reproduces the
earlier bound of 361 from a numerical iterate.

## A local upper polynomial

The [checker](triple.cpp) splits boxes by midpoint subdivision in
the Bernstein basis. During replay coefficients are integers on a common
dyadic grid. Every midpoint is rounded upward. Repeatedly subdividing a
high-degree tensor is expensive. On a small box the polynomial often has
a close upper approximation of degree five in each variable.

Here is the complete one-dimensional test in [quintic.hpp](quintic.hpp).
For original degree $n$ and coefficients $p_0,\ldots,p_n$, choose
$q_0=p_0$, $q_5=p_n$ and approximate each of the first two derivatives at
the endpoints by choosing the other four ordinates. Rounding these
guesses in either direction is harmless. Elevate the trial to degree $n$,
writing $(a)_j=a(a-1)\cdots(a-j+1)$ for falling factorials.

$$
D=(n)_5,\qquad
R_i=\sum_{k=0}^5 {5\choose k}(i)_k(n-i)_{5-k} q_k .
$$

Indeed $R_i/D$ is its degree-$n$ Bernstein ordinate by multiplication by
$(t+(1-t))^{n-5}$. Add to **every** $q_k$ the same integer

$$
h=\left\lceil \max(0,\max_i (Dp_i-R_i))/D\right\rceil .
$$

The resulting polynomial majorizes the original on the complete interval
by nonnegativity and partition of unity. Both endpoints already agree
before this lift. Apply this operation to every line along each tensor
axis in turn. Each application preserves the upper inequality since the
other two Bernstein bases are nonnegative. Reduce the three separate edge
polynomials directly from degree $2d$ to five. Compute the cap envelopes
and the Gram test on the resulting box as usual.

The trial starts at depth 24 for bisectors. For plain coupled edges it
runs at depths 18, 24 and 30 on the remaining original-degree boxes when
$d\ge16$ and the size checks pass. On the same refined 32D input, retrying
on smaller boxes reduced the visit count from 820,357 to 240,000.
The entire reduced subtree has to pass. If a box remains open at depth 60, resume with the unchanged
original tensor. The original depth and visit limits still reject an
inconclusive traversal. Set `KISSING_FULL_DEGREE=1` to disable the local
reduction throughout.

## Arithmetic and parallel traversal

For input magnitude at most $B\ge1$ and $n\le52$, the endpoint formulas
give trial magnitudes at most
$(1+4n/5+4n(n-1)/20)B<2^{10}B$.
The lift adds at most the trial maximum in absolute value plus $B$.
More precisely the trial factor is below 574 and the lifted factor
is below $2^{11}$. Three tensor passes start below $2^{61}$, so the last
trial starts below $2^{83}$. Its elevation uses $D<2^{29}$. For an edge
$n\le104$, there is one pass from below $2^{75}$, trial factor below
$2^{12}$ and $D<2^{34}$. In the factored evaluation the two partial sums
before the last three falling factors have magnitude below
$16(n+4)^2\max|q_k|$. The nonnegative weights of the final six terms
sum to $D$. All intermediate products and differences fit signed 128-bit
integers.

The [worker pool](subtrees.hpp) transfers a copy of a child tensor,
its three edges, degree, box and depth to an idle worker. Each thread owns
its recursion buffers. A reduced subtree stays on one worker so a retry
uses the original input. The visit counter is shared. The root can pass
only if every queued subtree has finished successfully, the queue is empty
and all workers have joined. The same proof checks apply with one worker.
