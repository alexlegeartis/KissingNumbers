# Distance counterexamples in the Γ72 lifts in 77–85D

The withdrawn December 2026 repository certificates for 77–85D each contain a pair
of distinct points with squared norms 8 and inner product **5**. After
normalization their product is **5/8**, above the allowed 1/2. These
witnesses therefore fail to establish their advertised lower bounds.
The examples concern extra mixed layers. They leave the parent Γ72
lattice and the independent P48p lifts in 49–59D unaffected.

## Reproduce the pairs

Run in this directory with Python 3.10+, NumPy and SymPy. The script reads
the original witnesses from this checkout and uses the original integral
Leech frame. It prints one example per dimension.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B check.py
OPENBLAS_NUM_THREADS=1 python3 -B check.py --original
```

The second command also runs the original parent programs. It compares
the selected layout entries, labels and all three nonzero block vectors
up to sign with the independently reconstructed ones.

All row, phase, color and bit indices below are zero-based. The first
two row numbers index the stored list, before any reordering. The layout
bit specifies an occupied 6+6 entry for each row, and first_B gives its
first block's B label.

```
dim row_i row_j color phase_i phase_j layout_bit first_B
77 0 12 2 63 122 4 6903344
78 0 27 2 77 58 1 11637962
79 0 10 0 18 20 1 11637962
80 0 15 0 53 112 3 9091325
81 0 4 0 83 124 7 9518435
82 0 2 1 35 28 5 11145556
83 0 134 2 80 100 0 7525294
84 0 43 1 13 52 4 6903344
85 0 5 0 99 6 1 11637962
```

## Calculation

In the two rows the color agrees, the phases differ, and the two
signed tails have squared norm 2 and product 1. For the antipodal
witnesses choose the pair of tail signs giving the positive product.
For the signed witnesses the signs are already fixed.

After a common permutation of blocks the two heads have raw Leech
coordinates (s,u,0) and (s,v,0). All three nonzero blocks have squared
norm 6. The layout allows both signs of each block, so choose signs
giving ⟨u,v⟩ = 2. The checker constructs the blocks, checks their labels
and syndromes, and verifies ‖u−v‖² = 8. The head metric divides raw
products by two. Each complete point has squared norm (6+6)/2 + 2 = 8,
and their product is (6+2)/2 + 1 = 5. Equivalently, the squared distance
is 8/2 + 2 = 6, below the required 8.

## Source of the discrepancy

When one norm-six block changes, raw squared distance eight corresponds
to a signed inner product of **two**, since 6 + 6 − 2·2 = 8. The test
for two norm-eight blocks uses four. Applying that test to two norm-six
blocks misses the conflict. With the same A label and different B labels
the raw difference in the changed block has squared norm at least eight
for either sign, hence the absolute product is at most two.

* In [77–80D](../../verifications/improved/dim81-85-gamma72-half-sign/two_profiles.py)
  and [81D](../../verifications/improved/dim81-84-antipodal-tail-codes/metric_profiles.py),
  `links` previously tested `abs(dot) == 4` on the two norm-six blocks. The list
  used to prevent restoration of clipped 6+6 rows was consequently empty.
  The restoration step starts with the complement of the occupied mask,
  so it fills every 6+6 entry. This is why the script can use all first
  1,024 bits there. The [81D extension](../../verifications/improved/dim81-gamma72-d9-octad/)
  keeps all the old points.
* In [82–83D](../../verifications/improved/dim82-83-gamma72-signed-packets/refill.py),
  [84D](../../verifications/improved/dim84-85-gamma72-norm4-tail-weave/refill.py)
  and [85D](../../verifications/improved/dim85-gamma72-signed-apron/refill.py)
  the corresponding comparison previously used the same threshold. The script
  explicitly reads the two selected `full66` bits and checks their signed
  tails with rational and radical parts separated. Later sign changes to
  the 4+8 packets and additional norm-four layers leave these entries in place.

## Correction on 29 December 2026

The [replacement](../../verifications/improved/dim77-85-gamma72-rebuilt/)
rebuilds the selected layers. Its regression tests reproduce all nine
signed products. The old helpers now test the correct inequality and the
old verification entry points report the withdrawal. The historical masks
and ledgers remain available here for reproducing the failure.

The [subsequent extensions](../../verifications/improved/dim77-84-gamma72-extra-triples/README.md)
exceed the withdrawn 77–84D figures. The first replacement already
exceeded the earlier 85D figure.

These counterexamples give no upper bound on the possible kissing numbers.
