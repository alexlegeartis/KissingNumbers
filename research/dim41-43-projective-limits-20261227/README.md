# Extending the 40D projective octads to 41–43D

Keep the [two projective lines](../../verifications/improved/dim38-40-two-projective-lines/) as the starting point. We allow deletion of any of the 5,415 original octads and insertion of octads containing at least one new axis. All retained and inserted octads must intersect pairwise in at most four axes. For an insertion using **exactly one new axis**, assume that at most one original octad meets its other seven axes in five or more places. This restriction refers to the original configuration before deletions. The other insertions can displace any number of old octads.

The point budgets allow 128 signings per octad, all signed roots, the same 655,360 dense points and the [4,096 additional signs](../../verifications/improved/dim38-40-projective-sign-layers/). The count even allows all of those points to survive any new mixed constraints.

| Dimension | Upper bound on net additional octads | Point budget | Existing lower bound |
|---|---:|---:|---:|
| 41 | 325 | 1,397,456 | 1,460,076 |
| 42 | 1,470 | 1,544,180 | 1,991,475 |
| 43 | 3,024 | 1,743,260 | 2,921,672 |

These are limits on that extension rule. The search for larger configurations can change the dense layers, change the starting support code or allow the seven old axes to displace several original octads.

## Counting argument

Run `python3 -B check.py` here with Python 3.10 or later. [The replay](check.py) imports the projective support generators. It checks transitivity on unordered triples of a line. Each seven-set has a triple on at least one of the two lines, so fixing such a triple in turn on each line covers every orbit. For each representative, its five-subsets identify all conflicting original octads. Expand the orbits with at most one conflict and deduplicate.

No seven-set is free. Among the 63,840 seven-sets with one conflicting original octad, 43,320 lie inside it. Each of those costs one deletion. Even with different new axes two seven-sets from the same octad share at least six old axes, so a deletion pays for at most one such insertion.

The remaining 20,520 seven-sets each have intersection five with their conflicting octad. Exactly 3,420 four-subsets occur in 58 of these seven-sets. Each of the 20,520 uses at least seven of these frequent four-subsets. Two insertions with the same new axis cannot reuse a four-subset. Thus there are at most ⌊3,420/7⌋ = 488 such insertions per new axis.

In 41D, seven-sets with the same conflicting original octad must still be compatible with one another. Each of the 1,710 groups of size four and 1,140 groups of size twelve admits at most three compatible members, verified by checking every choice of four. A contained seven-set cannot coexist with an intersection-five seven-set for the same deletion since they share at least four old axes and the new axis. The net increase is therefore at most ⌊2·488/3⌋ = 325.

In 42D and 43D charge only the contained seven-sets against deletions. For each fixed pair of new axes, the remaining six old axes of an insertion cannot share a triple with another such insertion. This permits at most ⌊C(40,3)/C(6,3)⌋ = 494 per pair. For all three new axes in 43D, the five old axes cannot share a pair, giving at most ⌊C(40,2)/C(5,2)⌋ = 78 further insertions.
