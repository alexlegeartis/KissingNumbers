# Larger signed codes in the ten- and eleven-row Golay layers

| Dimension | Earlier count | New count | Gain |
|---:|---:|---:|---:|
| 89 | 15,185,911,314 | **15,187,022,354** | +1,111,040 |
| 91 | 25,923,534,172 | **25,924,645,212** | +1,111,040 |
| 92 | 34,513,590,376 | **34,514,701,416** | +1,111,040 |
| 93 | 49,546,830,840 | **49,547,941,880** | +1,111,040 |

Replace the 145,004,544 points of the [variable-puncture Golay layer](../dim88-89-golay-variable-punctures/)
in the [signed head constructions](../dim89-96-heads-and-rows/PROOF.md)
by 146,115,584 points on exactly the same supports and row matchings.
These are ordinary kissing lower bounds. The ternary construction in
90 dimensions uses different geometry.

## Two changes to the inner code

Each occupied row has a prescribed matching on four sites. It selects
one of four orthogonal axes with entries 2 and ±2 on a matched pair,
then applies a sign. With w rows the squared norm is 8w and the product
limit is 4w. Each unequal axis removes 8 from the maximum, and reversing
a sign on an equal axis removes 16. Thus three sign changes suffice
for identical axes in both lengths.

Generate the [predecessor dodecacode and Julin signs](../dim88-95-golay-shortening/)
in the order of [verify.py](verify.py). The occupied rows are in increasing
physical order. First shorten the dodecacode on the last symbol. The
result D has 1,024 words of length eleven and minimum distance six.

* In **ten rows**, puncture D once. All 1,024 words remain distinct and
  the minimum distance is five, exactly what is needed. The predecessor
  shortened twice, keeping 256 axis words. Keep the 72 sign words of
  length ten. Eleven patterns gain 11 × 768 × 72 = **608,256** points.
* In **eleven rows**, index D from zero after the first shortening, using
  the order of the binary generator masks. Assign index i the two parities
  of i AND 69 and i AND 10, low bit first. Use these bits to choose one of
  four isometric copies of the 144 Julin sign words. The four translations
  and coordinate permutations are in CHARTS. For each of the 256 indices
  j of label zero, add D[j] XOR 117 with either all positive or all
  negative signs. Here 117 encodes eleven quaternary symbols in consecutive
  two-bit slots, least significant first. The gain on 982 patterns is
  982 × 256 × 2 = **502,784** points.

Within the second coset, D already gives the required distance.
For each new axis word, 20 old words agree on six positions and 10
agree on seven. All other words agree on at most five. In each close
pair the old sign set projects onto neither constant pattern on those
shared axes. Thus at least one sign reverses and the product is at
most 8 × (7−2) = 40, below 44. The replay compares all 1024 × 256 pairs
and checks both missing patterns using the actual 144 signs.

The search for the four copies used the fact that the projected sign
code can omit words even on six coordinates. For each translated and
permuted copy, record the subset of the 30 dangerous differences on
which both constant projections are absent. A two-bit linear map
partitions those differences into four groups. Choose a map for which
each group is contained in the subset of at least one copy. The four
small witnesses suffice to reproduce the result.

## Retained layers

Between distinct matching patterns let q count shared rows and r
equal matching tags. The product bound is 4(q+r) against another
Golay pattern and 2√2(q+r) against a short matching pattern of row
norm squared four. In either case check (q+r)² ≤ wv for weights w,v.
The replay uses all 993 Golay patterns and all 925 short matching
patterns, including the superset before the 91–93D selection.

A flat or axial triality row sees at most 4. Use this row bound on all
retained seven-row flats with their actual support intersections and
on the dense bodies of squared norm at least 88. It gives 16 against
four-row triality modes, 12 against signed head triples and 20 against
the anisotropic triples of factors 1,2,2. A single ordinary D4 root
sees at most 4. All new points vanish on the head. These bounds cover
the changed interfaces. The unchanged points and their mutual angles
are inherited from the preceding proof.

Run with Python 3.10+ and the standard library from this directory.
The seven inputs in [inputs.sha256](inputs.sha256) must be present
in the sibling directories.

```sh
python3 -B test_verify.py
python3 -B verify.py
```
