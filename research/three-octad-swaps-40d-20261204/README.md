# 40D: exact cap for three octad replacements and arbitrary star signs

4 December 2026. **No new lower bound.** Start from [Carder's 1,139,175-point
40D construction](https://doi.org/10.5281/zenodo.24619144), using the
[offline copy of the exact source archive](../carder/zenodo-24619144/kissing-records-2026-11-28.zip).
Keep the 589,823 dense rays and 40 daughters. Take all 4,267 octad supports,
allow up to three to be replaced one for one, and use complete signed
octad banks. Allow arbitrary subsets of signed D40 roots and **arbitrary**
sign selections of stars with one entry of magnitude 2 and four entries
of magnitude 1. This entire class has at most 1,139,175 points.

## Support rigidity

Two complete octad supports must overlap in at most four coordinates,
regardless of their sign parities. Index each incumbent five-subset by
its unique owning octad. For a proposed new support enumerate its
five-subsets and take the union of owning octads, its mandatory deletions.
The exact search counts zero novel supports with no deletions, 16 with
one, 676 with two and 2,450 with three. Each of the 16 single switches
has a different owner. The 120 two-switch and 560 three-switch choices
are all unions of these single switches. No mutually compatible
two- or three-support replacement involves a multi-owner candidate in
the allowed budget. This also precludes increasing the number of octad
supports by dropping at most three incumbent supports: with 0 or 1
deletion use the zero/one-owner census, with 2 or 3 use the compatible
triples census and the distinct singleton owners.

A star template (heavy coordinate c, four light coordinates L) can
coexist with a complete octad if and only if its absolute load on the
octad is ≤4: for a conflict, the octad can align every overlapping sign
and fix its own parity at an unused coordinate. Its only possible
obstructions are octads containing c and at least three members of L.
The complete stock admits exactly Carder's eight templates. The search
enumerates all templates requiring the deletion of at most three
octads, and checks them against each replacement set. **None of the
696 valid nonempty stock changes unlocks even one new template.**

## Arbitrary star signs cannot help on the surviving templates

Each admissible template has at most 16 stars, because for each fixed
heavy sign the admissible light sign set is independent in the
4-cube and has size ≤8. Fix one light coordinate and its sign as well:
the remaining light signs lie in a 3-cube, giving at most four stars.
Every star excludes its four signed heavy–light roots. In Carder's
template list the eight centers are distinct, and the only reciprocal
heavy–light supports form four disjoint pairing packages. For two
paired families of sizes m,n≤16, the three nonreciprocal light
positions of each family force at least 3m/4+3n/4 root deletions, and
the reciprocal support adds at least max(m,n)/4 more. Their net gain
relative to retaining every root is at most min(m,n)/4≤4. If one
template was killed by a switch, take its family size as zero. Charges
from different packages concern disjoint root supports. Hence every
possible partial-sign selection gains at most 16 over keeping all
3,120 roots. Adding the fixed dense, daughter and octad counts gives
1,139,175. Dropping incompatible roots or filtering more stars against
the daughters can only reduce the total.

## Offline replay

```sh
node research/three-octad-swaps-40d-20261204/verify.cjs research/carder/zenodo-24619144/kissing-records-2026-11-28.zip
```

The checker pins SHA-256, exhausts the stated supports and template
geometry, and uses no dependencies beyond Node's standard library.
The geometry is stated separately above. It is not a global upper
bound or an exclusion of losing an octad altogether, changing the
dense or daughter layer, inventing new sparse amplitudes, or making a
connected exchange of four or more old supports. No record row changed.
