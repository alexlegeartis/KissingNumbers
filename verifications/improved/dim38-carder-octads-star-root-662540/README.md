# A coordinated star–root exchange gives 662,540 contacts in 38D

**Verified lower bound:** 662,540, sixteen above [Henry Cohn's 662,524](https://cohn.mit.edu/kissing-numbers/) (checked 4 December 2026). This is an exact construction, not an upper bound or a claim of absolute optimality.

## The retained layers

Use Philip Carder's [3,106 octad supports](https://aeb.win.tue.nl/codes/cwc/d8/a38.8.8.3106H), credited in [Brouwer's table](https://aeb.win.tue.nl/codes/Andw.html) and by Cohn. Every support has weight eight and distinct supports overlap in at most four coordinates. On each, put the 128 even sign patterns. These supply 397,568 unit rays, after normalization.

Keep our [four-bank square lift](../dim38-binary-square-cosets-660280/), using Grassl's binary [36,16,10] code and the same two affine shifts and all four square headings. This supplies 262,144 rays. The dense compatibility estimates there work for any norm-eight root or star of the displayed shapes, and for every weight-eight support, independent of the sparse point sets. In particular swapping in Carder's new support list does not change the estimates. The full signed D38 root stock has 2,812 rays, which with these two layers gives exactly the current 662,524 comparator.

## Coordinated exchange

A star has a heavy entry of magnitude 2, four light entries of magnitude 1, and zeros elsewhere. In every family below use both heavy signs and all eight even-parity light signs, giving 16 rays per family. Indices are zero-based, with bit 0 the least significant bit of the source support word.

| Heavy coordinate | Light coordinates |
|---:|:---|
| 2 | 17, 23, 24, 37 |
| 37 | 2, 9, 20, 25 |
| 4 | 3, 27, 28, 36 |
| 36 | 4, 8, 12, 29 |
| 10 | 17, 20, 31, 36 |
| 36 | 9, 10, 14, 24 |
| 26 | 2, 7, 31, 37 |
| 37 | 3, 12, 26, 33 |

These insert 128 distinct stars and remove precisely the 112 roots that exceed the allowed inner product with at least one of them. A star ordinarily forbids one signed root per light coordinate, with the corresponding heavy and light signs. Across families, reciprocal choices of the heavy and light coordinates share all four signs of the same root. Here there are four such shared root pairs and no other deletions; thus the net gain is 16. The replay verifies the count by scanning all signed roots, without relying on this description of the overlaps.

An octad can meet each star in total absolute weight at most four (verify the source list). Distinct stars have dot product at most four, and each remaining root has dot product at most four with every star. As their raw squared norms are eight and the octads may be represented at magnitude one, these are exactly the relevant half-angle conditions. Dense interactions use the previous square-lift estimates, rechecked by the standalone script. Roots versus octads and distinct roots use the standard root bounds, independent of which roots were removed. All three groups have different supports or magnitudes, and the dense bank has full support.

Final count: 397,568 octad rays + 262,144 dense rays + 2,700 remaining roots + 128 stars = **662,540**.

## Reproduce

Save Carder's source from the link above as `a38.8.8.3106H`; it is not redistributed here. Run with Node.js 18 or later:

```sh
node verify.cjs a38.8.8.3106H
```

The parser checks 3,106 distinct source words and pins their ordered uppercase, LF-separated hex token checksum (64-bit FNV-1a, `018d60f5cc50ccb98`); correctness does not depend on collision resistance because it rechecks the full angular criteria. Expected: support overlap 4, square-lift minima `10,8,8,6`, maximum star dot and star–octad load 4, 112 root deletions, and 662,540 contacts.
