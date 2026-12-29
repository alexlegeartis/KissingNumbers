# A joint fit of 18 short-body families in 42 dimensions

The [integer certificate](delta42.npz) gives **1,994,419 points**, an increase
of **1,642** over the [reference 42D result](../dim41-42-neighbor-exchanges/).
Both constructions start from the same [affine section of P48q](../dim41-43-affine-sections/).

| Change to the original section | Points |
|---|---:|
| Original section, including six pure heads | 1,991,475 |
| Remove family 183 | −30 |
| Refit 41,927 points at squared body radius 14 and 2,894 at radius 12 | 0 |
| Add fitted directions from 18 other residue classes at radius 12 | +2,974 |
| **Result** | **1,994,419** |

## How to reconstruct the points

Use the [parent archive](../dim41-43-affine-sections/configuration_42.npz).
A family with residue c and squared body radius r contains the integer bodies
x with x ≡ c modulo 3 and xᵀGx = 3r. Write the eight head numerators as
(a,a,b,−b,a,a,a,−a). The ray in 42 coordinates is (24x,a,b) with metric
diag(G,18,6). Keep the six pure heads with zero body.

For each of the 44,851 rows of `remove`, delete the indicated body from the
zero-based family in `groups`. Insert the 47,795 rows of `rays` using the same
metric. Normalize every direction separately. The first 2,974 rays correspond
to the rows of `seeds` and `seed_heads`. The remaining 44,821 correspond in
order to the removed points outside family 183. Only `rays` enters the new
point count.

## Search

We tried changing the six large families at radius 16 and fitting the smaller
layers to alternative hexagons. The best result came from keeping all seven
families at radii 18 and 16 and rebuilding the shorter layers.

We started with 495 bodies in each of 18 unused residue classes. Each class
had one of three heads with numerators (8,0), (−4,12) or (−4,−12). The 8,910
trial directions had 175,071 conflicts with the original section. Removing the
30 points of family 183 left 65,904 distinct obstructing points at radius 14
and 5,139 at radius 12.

Two candidates were linked if they shared one of those points. This gave
six connected components of 1,485 candidates each. We fitted candidates with
their neighbors individually to estimate how much each neighbor had to
move. Simulated annealing penalized pairs that needed large displacements
of a shared neighbor, especially in opposite directions. We then optimized
the selected rays and their neighbors jointly, pruning candidates with large
residuals. Combining parts of different runs required another joint fit
because moving the points can introduce conflicts between components.

The [first fit](https://github.com/alexlegeartis/KissingNumbers/tree/869c535ae295172d34d623796e833a7d1010cf3f/verifications/improved/dim42-eighteen-families) reached 1,994,382. For the second fit we ranked the remaining 5,973 candidates using the displacements of the already fitted neighbors. We tried up to 44 more seeds per component. The final increments in the six components were 5, 9, 10, 7, 1 and 5. We refitted the combined system and converted the floating-point proposal to integer rays before checking it.

## Exact verification

Run this command here with NumPy and a C++17 compiler supporting OpenMP
and 128-bit integers.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B verify.py --workers 8
```

The optional `--cache DIR` reuses body enumerations. The [verifier](verify.py)
checks the 18 distinct residue classes, the initial heads, the counts in each
changed layer and the correspondence of every fitted ray to its starting
direction. Each such pair has normalized inner product greater than 99/100.

The [shared verifier](../dim41-42-neighbor-exchanges/verify.py) pins the
parent data, verifies the shell populations and checks each removal.
The parent proof covers unchanged pairs. The [integer product tests](../dim41-42-neighbor-exchanges/check.cpp)
cover all 94,181,051,195 pairs involving an inserted ray, including the
comparisons with the six pure heads. For squared lengths u and v, these tests
prove that twice the inner product is at most √(uv). The [rounding bounds](../dim41-42-neighbor-exchanges/#exact-verification)
apply unchanged. No numerical optimization is needed for the replay.
