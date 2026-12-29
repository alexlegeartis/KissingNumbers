# Binary projections and affine sign codes in 59–68 dimensions

The 59D construction uses 23 different projections of the binary code. It
overtakes the lift from P48p without using a single P48p direction. The
other nine constructions share its method for choosing sparse signs.
These are lower bounds compared with the [repository on 29 December
2026](https://github.com/alexlegeartis/KissingNumbers/tree/fcad470).
No unrestricted optimum or literature priority is asserted.

| Dimension | Earlier count | New count | Gain |
|---:|---:|---:|---:|
| 59 | 57,314,009 | **57,519,558** | +205,549 |
| 60 | 86,423,592 | **89,222,196** | +2,798,604 |
| 61 | 122,604,210 | **126,880,538** | +4,276,328 |
| 62 | 173,733,268 | **180,421,948** | +6,688,680 |
| 63 | 234,222,852 | **238,983,330** | +4,760,478 |
| 64 | 423,994,112 | **426,059,560** | +2,065,448 |
| 65 | 429,784,834 | **431,368,730** | +1,583,896 |
| 66 | 437,862,150 | **441,815,362** | +3,953,212 |
| 67 | 454,699,272 | **458,812,292** | +4,113,020 |
| 68 | 487,243,034 | **488,940,680** | +1,697,646 |

## Reproduce the counts

Run in this directory with Python 3.10+, SymPy and a C++17 compiler.
Keep the sibling [cubic list](../dim62-67-rm2-cubic-cosets/witness.txt) and
[DG generator](../dim60-61-dg-spike-banks/dg.py) in place.

```sh
python3 -B test_verify.py
python3 -B limit.py
python3 -B verify.py
```

[verify.py](verify.py) reconstructs the groups in [claims.json](claims.json).
[check.cpp](check.cpp) checks minima over all quadratic translates of 419
cubic differences and checks 5,813,638,613 support pairs. These are counts
of tests on groups. Products within the groups and comparisons with dense
words follow from the inequalities below. The replay uses integer arithmetic,
rational arithmetic and exact square roots. The search is unnecessary.

## A sharp limit on the original dense code

Let C be the union of [80 cubic translates](../dim62-67-rm2-cubic-cosets/)
of RM(2,6) with minimum Hamming distance 16. Let R be its binary linear
span of rank 30. Even a nonlinear subset of R with minimum distance 16
has at most **335,544,320 words**, attained by C.

[limit.py](limit.py) gives five words of weight 12 in R. They sum to zero
and have rank four. Partition R into the translates of their span.
Within each block of 16 words forbid the five differences. After translating
one selected vertex to zero only ten possible other vertices remain.
Checking all 252 ways of taking five of these ten rules out a six-set.
Thus at most five words per block survive, giving 5 times 2²⁶. This argument
does not bound codes outside R, weighted words, or the sparse construction.

## What changes in the sparse layer

A support consists of 16 unit magnitudes and zeros elsewhere. For each
pair sharing nine or ten positions choose eight of the common positions
and impose opposite parities on their negative signs. One mismatch suffices
to reduce the product to at most eight. Every recorded pair is checked,
and every pair that needs a check is counted independently. Larger overlaps
are excluded.

The [earlier construction](../dim60-joint-parity-banks/) kept full
extended Hamming codes. Here the number of signs varies with the affine
checks on a support. Include the overall parity row and row-reduce.
Let r be the resulting rank. Group the 16 positions by their equal columns.
If the largest group has size m, append ceil(log₂ m) rows encoding distinct
local indices within each group. Those rows are independent modulo the
old ones by restriction to a largest group. Thus we get
2^(16 − r − ceil(log₂ m)) signs before any tail restrictions. Odd-weight
differences fail overall parity. A two-bit difference fails because the columns
are distinct. Within the support the product is therefore at most 16 − 2·4.
This adapts the [equal-column argument for dodecads](../dim96-adapted-dodecad-fibres/)
to joint constraints between the new and retained supports. The verifier
uses the actual rank and intersects each sign code with its permitted
patterns by further elimination.

The search generated weight-16 supports in R and in nine cosets in its
orthogonal complement. It allowed a support to change its shared checks
with several neighbors at once. It first sought 2,048 signs per support
and then admitted smaller subsets. For example, 2,100 of the 43,855 supports
in 64D use more than five checks. In 59D the search could also remove
a previously mandatory support when few of its tail signs could survive.
The final files describe all retained supports, independently of this search.

## The projection in 59D

Coordinates of the binary code are indexed by the integers 0 through 63.
Remove the eight sites (0,20,41,61,3,23,42,62) from the dense word and
keep the remaining 56 signs. The physical tail uses sites (62,42,23), in
that order. A positive label i names site i of the one-based list (0,20,41).
A negative label −i names site i in (62,42,23). A set of labels specifies
exactly the negative signs among the eight removed sites.

* Each of the twelve pairs (ai,bj) for i < j and a,b in {−1,1} gets
  the D₃ root 2a eᵢ + 2b eⱼ. The empty set gets (0.75,0,0).
* The labels −1 and 1 get (−1.1,0,0) and (1.82,0,0.4). Each signed label
  ai for i in {2,3} gets 0.225 e₁ + 1.49a eᵢ.
* The four triples (−1,2a,3b) get (−c,1.3a,1.3b), with c = 1.31
  for b positive and 1.30 otherwise.

The restrictions of quadratic words to the eight positions fill the even
subspace. Of the 80 cubic representatives, 64 have even parity there.
The 13 even and ten odd labels therefore give
(13·64 + 10·16)·2¹⁵ = 32,505,856 words. The four triples alone contribute
2,097,152 words. Their use requires the changes to the singletons.

For another 229,376 points, use the four omitted triples (1,2a,3b) with
tail (1,a,b). At one of the 56 ordinary positions multiply the sign by
5.47. Each site receives its own disjoint quadratic translate of the
Delsarte–Goethals code inside an odd cubic class. The verifier checks the
quadratic lists for disjointness and computes all prefix multiplicities.

The sparse words occupy the 59 physical sites. Use odd parity. With all
three tail sites occupied require all three signs positive. With two
occupied exclude exactly (0,−1,−1), (0,−1,1), (0,1,−1), (1,−1,0).
The excluded cases are necessary for the uniform mixed bound used here.
They are tested separately in [test_verify.py](test_verify.py).

## Joint inequalities in 59–63D

[heads and spikes](verify.py) specify the other projections in full.
They use the earlier [D₄ fold](../dim60-d4-affine-cube-fold/), one or two
coordinates for the [four marked positions](../dim60-61-rm80-puncture/),
and the equality section of two positions. In 61–63D the physical tail
sites are part of the sparse binary support. This permits 16-site sign
codes with free tail signs. In 60D only supports with exactly three occupied
tail sites require all three signs positive. The 62D spikes use four
full DG projections. In 63D the two complementary prefixes get opposite
heights at each spike site.

With n ordinary positions and Hamming distance h on the removed sites,
the ordinary dot product is at most n − 32 + 2h. At different spike sites
add (a − 1) + (b − 1) for the two multipliers, with multiplier one on
ordinary rows. At the same spike site use the DG distance 24 and the bound
n − 48 + 2h + ab − 1. Add the actual tail product and compare with half
the product of the radii. All norm changes are included.

Each sparse support is orthogonal over the binary field to R. Its original
dense signs have even parity there. For each physical tail pattern, count
the sign mismatches with the original signs at those sites. If this count
is even, odd sparse parity forces a mismatch in the ordinary part, saving
at least two in the product. The complete finite list of cases is checked.

## Dimensions 64–68

The ordinary body uses C. In 64D use the [two multipliers](../dim64-65-dg-split-amplitudes/)
on each assigned coordinate pair. In 65–68D use the three profiles of the
[diagonal construction](../dim65-68-dg-diagonal-triples/) on 21 disjoint
coordinate triples. In each assigned cubic class replace the 131,072 DG
owners by the corresponding profiles. The net gains are 4,194,304 or
5,505,024. The verifier bounds products using distance 16 across different
groups, distance 24 between distinct owners within a group, and direct
multiplication within one owner. A negative multiplier on an occupied
site forces a mismatch against even signs on the ordinary sparse support.

For 65–68D the attached words use fourteen body sites and two signed tail
sites. The names 2422, 5073 and 6823 refer to the [three cubic classes](../dim65-66-anisotropic-q14/).
Within one family use the same sign rule as on the 16-site supports,
including even overall parity. With the ordinary sparse layer every body
intersection has size at most eight. With a different class the body
intersection is at most seven.

* In 65D keep equal tail signs on class 5073 and compress the diagonal
  isometrically to a single axis. In 66D keep both equal-sign patterns in
  each class. Rotate the three lines to angles 0°, 60°, 120°. The maximum
  absolute product between different lines is one at squared radius two.
* In 67D use all sign patterns on each of the three coordinate pairs.
  In 68D assign each class to two complementary coordinate pairs. The
  support search assigns two disjoint lists simultaneously. A comparison
  between the lists has zero tail product and body overlap at most eight.
  Comparisons between classes use at most one common tail coordinate.

Against the three multiplier profiles, equal tail signs force even body
parity and give the same mismatch saving on a reversed site. Opposite
signs in 67–68D may leave odd body parity. Their product with (t,t,0,0)
or its three-dimensional restriction is at most |t|. The verifier checks
this second inequality without a parity saving.

In 67–68D also use [DG words on tail roots](../dim66-68-dg-d4-tail-donors/).
All but the two directions parallel to the profile tail get a translate
with tail 3.1 times the root. The three body labels in the checker give
distance at least 14 to C and at least 16 across different translates.
Within a translate use distance 24. When both tail sites of a sparse
support coincide with the new root sites, the checker proves opposite
parity, forcing one mismatch. With at most one common tail site absolute
magnitudes suffice. All the checks use the new support lists.

Finally include all signings of the affine four-sets on the available
binary coordinates, up to 64. Three sites determine the fourth by XOR,
so distinct sets intersect in at most two sites. Each four-set sees at most
four against a sparse point of squared norm 16. The pure directions are
the coordinate poles in 60D, the tail poles in 59D and 61–63D, no poles
in 64D, and the two poles, regular hexagon, D₃ and D₄ roots respectively
in 65–68D. Their bounds follow from the checked maximum component or
tail norm. In 59–63D each component at a pole has absolute value at most
half the length of the point. In 65–68D the squared tail norm of each
non-pure point is at most one quarter of its squared norm.

## Data

Each gzip stream contains consecutive little-endian records. The header
is an unsigned 64-bit body mask and unsigned 16-bit count of comparisons
with earlier masks. For attached words append sites 64 and 65 to the
fourteen positions when decoding. Each comparison gives a zero-based
16-bit earlier index, a 16-bit subset of the current positions in increasing
order, and one byte for the current parity. Impose its opposite on the
other support. The body65 file serves all four dimensions 65–68.
The pairs files serve 65–67 and the split files serve 68 alone.
