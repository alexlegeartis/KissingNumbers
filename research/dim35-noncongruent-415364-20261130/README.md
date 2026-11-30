# A noncongruent 415,364-point kissing configuration in dimension 35

**This matches Philip Carder’s 415,364, and does not improve the record.** It is not an orthogonal image of Carder’s configuration: the two exact codes have **207,610** and **207,666** antipodal pairs, respectively.

This tied construction was first found and independently validated during our 30 November 2026, 00:30 UTC research round (exact witness at approximately 00:47 UTC); the explicit comparison with Carder was independently replayed at 03:51 UTC. Carder’s same-size configuration and changes belong to [his archived release v2](https://doi.org/10.5281/zenodo.24619144). One of the three listed octad replacements also appears in that release. We make no novelty or priority claim for that individual replacement or for the numerical lower bound.

## Construction and checks

Begin from the [415,360-point construction](../../verifications/improved/dim35-joint-star-root/) and retain the binary affine layer of size 131,072 and all twelve heads. Exchange three literal complete signed octad supports (zero-based coordinates):

| Removed | Inserted |
| --- | --- |
| 0,8,13,18,20,26,29,31 | 3,5,6,8,13,18,26,29 |
| 2,3,5,6,13,18,20,31 | 0,2,8,13,16,17,26,29 |
| 0,5,6,10,11,13,15,16 | 5,6,8,10,11,13,15,16 |

The attached witness orders the supports according to the parent, pins a valid common sign parity for each complete octad, removes 8 old star rows and inserts 32. Re-enumerate all signed roots that coexist with these rows and the unchanged heads. Totals are 131,072 dense points, 281,856 signed octads, 286 stars, 2,138 roots and 12 heads, giving 415,364. The replay checks inherited source hashes, distinct supports and pairs, exact integer angular inequalities across all changed components, and the dense difference code. No optimizer or floating point is used.

## Geometric distinction

An orthogonal transformation preserves the number of unordered antipodal pairs. Each full signed octad contributes 64 such pairs: negating all eight signs preserves the prescribed parity. The binary layer is antipodal because its difference code contains the all-ones word. Distinct support cardinalities separate all five layers for this calculation. Count the small explicit layers by testing for the negated row.

| Antipodal pairs | This construction | Carder v2 |
| --- | ---: | ---: |
| Dense layer | 65,536 | 65,536 |
| Signed octads | 140,928 | 140,928 |
| Stars | 71 | 143 |
| Roots | 1,069 | 1,053 |
| Heads | 6 | 6 |
| **Total** | **207,610** | **207,666** |

From the repository root, run:

    python -B research/dim35-noncongruent-415364-20261130/verify.py

Pass Carder’s original 35D witness NPZ as the only argument to verify the second column of the comparison as well. The file SHA-256 is f3805dfea917b2eacb9c738924e9a4d4b2b7ab1a6abfda0b0257265716603c32, inside the 35D submission in release v2. Carder’s original verification script was also run unchanged. His data are not redistributed in this folder.
