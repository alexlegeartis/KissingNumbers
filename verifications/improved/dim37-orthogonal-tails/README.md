# 602,192 kissing points in 37 dimensions

The [earlier construction](../dim37-two-octad-extension/) has 601,356 points. An extra orthogonal direction in one of four frames adds 8,192 dense points. Rebuilding the sparse layers gives a net gain of **836**.

| Layer | Before | Here |
|---|---:|---:|
| Main binary code | 131,072 | 131,072 |
| Translates on 24 body positions | 32 × 4,096 | 34 × 4,096 |
| Full even octads | 2,624 × 128 | 2,570 × 128 |
| Half octads | 9 × 64 | 3 × 64 |
| Stars | 33 × 16 | 15 × 16 |
| Roots | 559 × 4 | 616 × 4 |
| **Total** | **601,356** | **602,192** |

## Construction

Use squared norm 32 with pairwise products at most 16. Body positions are 0–31. The last five axes have local indices 0–4. In [verify.py](verify.py) the negative signs of the main body run through the span of `MAIN`. Insert eight zeros in `GOLAY` at byte $h$ and add a binary offset at the remaining 24 positions. For each of the first four offsets XOR the base with $0,27,46,53$ respectively, shifted left by eight bits only for $h=0$. Append offset 1,348 for $h=2$. Take both signs of each tail for the same body coset.

Write $ij$ for the two lines represented by $2(e_i-e_j)$ and $2(e_i+e_j)$ in that order. Use
$$
a=2(e_0+e_3),\qquad b_\pm=\sqrt2(e_0-e_3)\pm2e_4 .
$$

| Omitted byte | Base offset | Lines in order | Groups |
|---:|---:|---|---:|
| 0 | 198,144 | 01, 23 | 8 |
| 1 | 589,827 | 02, 14 | 8 |
| 2 | 1,289 | $a,b_+,b_-$ and 12 | 10 |
| 3 | 2,565 | 13, 24 | 8 |

Each line of [supports.txt](supports.txt) is a decimal mask with bit zero on position zero. Take all even signings of eight entries of magnitude 2. The [projective orbit generator](../dim37-38-qr-merge/supports37.py) reconstructs [Brouwer's 2,742 supports](https://aeb.win.tue.nl/codes/cwc/d8/a36.8.8.2742H). Append an unused axis and permute according to `PERM`. Of 2,331 compatible initial masks, 2,243 remain. The exchange adds 327 others, with 275 masks using the new axis.

On masks `0x1900016006`, `0x19048000a8` and `0x1924048040` take all even signings with equal signs on positions 32 and 35. Each of the 15 entries in `STARS` specifies a centre of magnitude 4 with either sign and four leaves of magnitude 2 with even sign parity. Finally take all four signings of two entries of magnitude 4 on every pair except the 50 distinct centre–leaf pairs.

The [dense generators](../dim34-38-signed-support-extensions/d37.json) come from [S. Ma's witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing) under the [MIT license](Ma-LICENSE.txt). The additional offset, frame and sparse selection are checked here.

## Verification

Run the following command here with Python 3.10+ and assertions enabled. It uses the standard library. The checker computes minimum distances of projected cosets, compares products exactly in $\mathbb Z[\sqrt2]$, tests all sparse support intersections and verifies the half-octad signs and root deletions.

```sh
python3 verify.py
```

With NumPy, export three files of signed bytes, 37 per row without a header. Decode $\pm3$ as $\pm2\sqrt2$ and leave all other entries unchanged. Divide by $\sqrt{128}$ for unit vectors. [pairs.cpp](pairs.cpp) checks every unordered pair directly without the construction tables.

```sh
python3 verify.py --export work
g++ -std=c++20 -O3 -fopenmp pairs.cpp -o work/pairs
OMP_NUM_THREADS=8 work/pairs work/d37.bin 602192
OMP_NUM_THREADS=8 work/pairs work/d37-roots.bin 602152
OMP_NUM_THREADS=8 work/pairs work/d37-full.bin 601960
```

The first file gives 181,317,301,336 pairs, 499,376,288 contacts and 301,096 antipodal pairs. [claims.json](claims.json) includes its SHA-256 digest. The second keeps all roots and omits the stars. The third also omits all half octads.

## Optional conditional maximum

The [proof](BOUND.md) allows simultaneous replacement of 271,568 points in specified families. It does not assert global optimality. [scan.cpp](scan.cpp) tests all octad supports against the specified subset in [fixed.txt](fixed.txt). [project.cpp](project.cpp) checks the projected main code by the [syndrome method](../../../research/dim37-40-sign-limits-20261229/). [bound.py](bound.py) checks the remaining finite cases.

```sh
mkdir -p work
g++ -std=c++20 -O3 scan.cpp -o work/scan
g++ -std=c++20 -O3 project.cpp -o work/project
work/scan work/free.txt work/omissions.txt fixed.txt < supports.txt
python3 bound.py work
```

The last command suffices for complete stars. To allow arbitrary subsets of individually signed stars, run `python3 bound.py work 8` instead. The last argument gives the worker count. This invokes [stars_exact.py](stars_exact.py) with OR-Tools CP-SAT (tested with 9.15.6755). The extended upper bound uses the solver's infeasibility verdict. The construction and the direct pair check are independent of this step.
