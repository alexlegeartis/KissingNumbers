# Radial splits in 25 dimensions

Fix just the 971 circles in [exchange25.json](exchange25.json). Each has centre m, shift v and points

    x(θ) = (m + (v/2) cos θ, √12 sin θ).

Choose any three angles separately on each circle. All vectors have squared norm 32 and the product limit is 16. The 1,942 endpoints m ± v/2 are distinct members of the Leech shell.

**Claim.** Take any shell vector u other than those endpoints. For 0 < λ ≤ √3/2, the pair

    P± = (λu, ±√(32(1−λ²)))

cannot coexist with the 971 triples. Even moving each proposed point by at most min(λ/32, 1/128) in unit chord distance cannot suffice. No other equatorial or added point is needed in the proof. A larger λ makes the unperturbed pair violate the product limit with each other.

## Reducing to three circles or fewer

Write a = u·m and b = u·v/2. For each angle the larger product against the unperturbed pair is

    F(θ,λ) = λ(a + b cos θ) + √(384(1−λ²)) |sin θ|.

Each triple must have cyclic gaps at least γ = arccos(−1/3), from the product between points of the same circle. At least one angle satisfies |sin θ| ≥ √(2/3). Otherwise the triple sits in two open arcs each of length γ. On a circle with a ≥ 8 we have |b| ≤ 16−a ≤ 8. For 0 < λ ≤ 1/5 the large-sine angle has

    F ≥ λ(8 − 8/√3) + 16 √(1−λ²) > 16 + λ.

The last step follows by squaring to get √(1−λ²) ≥ 1−0.51λ² in this interval. This exceeds the maximum change in product from the permitted perturbation.

For λ ≥ 1/5 we allow F up to 16 + 1/4 everywhere. This covers the stated perturbation since the original squared norm is 32. The following table lists the obstructions in [circles.py](circles.py). A, B and C denote circles from the three classes in certificate order. We write each cross product as

    L(x,y) = e + f cos x + g cos y + h cos x cos y + 12 sin x sin y.

Define four types by their coefficients (e,f,g,h).

| Type | Coefficients |
|---|---|
| AC | (10, 2, 2, −6) |
| AC2 | (6, 2, 6, −6) |
| AB | (8, 0, 0, −8) |
| BC | (8, 0, 0, 0) |

| Sites | Profiles (a,b) needed | Cross products needed |
|---:|---|---|
| 118,239 | (16,0) | None |
| 71,186 | (12,4) or (12,−4) | None |
| 3,246 | A (8,−8), C unrestricted | AC |
| 957 | A (8,8), C (8,−8) | AC2 |
| 990 | A (8,8), B (8,−8), C (8,0) | AB, AC, BC |

The checker computes the maximum a directly at every site and checks all coefficient and incidence conditions of the needed witnesses. At a = 16 the two endpoint inequalities force b = 0. For the last 990 sites the code requires a single triangle of circles. Three unrelated edges would be insufficient.

## A finite cover including the boundaries

Use the three closed λ intervals with endpoints 0.2, 0.6, 0.81 and 0.866026. For each interval, partition the angle circle into 224 closed cells at integer directions of length approximately one million. The checker verifies their ordering, all four quadrant boundaries and the squared lengths. Trigonometry only proposes these integers. The subsequent comparisons use integer arithmetic.

* Each coordinate divided by one million differs from the corresponding coordinate of the unit direction by less than 2 × 10⁻⁶. The sum of the absolute linear coefficients and twice the absolute bilinear coefficients in a cross test is at most 52. The product error is less than 0.0002. For F the same allowance covers endpoint rounding and rounding the scaled square root down by less than one unit. All scaled comparisons fit in signed 64-bit arithmetic.
* For fixed θ, F is concave in λ. For fixed λ and a single quadrant, positivity of F − 16.25 at both angular endpoints implies positivity throughout the cell. Indeed a unit vector between two rays is a positive linear combination of their unit directions with coefficient sum at least one, allowing zero coefficients at the endpoints. Here the constant λa is less than 16.25. For cross products apply the same argument one angle at a time, since the constant in each step is at most 16. Thus a cell or cell pair is discarded only if all its corners fail, including the rounding allowance.
* Any 68 consecutive angular steps span less than γ, checked by endpoint products. The quadrant checks ensure the span is less than π. Thus indices differing by at most 67 steps cannot supply two points of a triple. Given a first cell, the earliest available second and latest available third give the largest possible gap between those two under the other cyclic gap requirements. This is the test in `supports`.

For the two-circle cases, enumerate a complete first triple and test the remaining cells for a second triple. In the last case enumerate A and B triples, first testing the two neighbours separately, then test all compatible A and B choices together against C. Even in the highest λ interval, none of the 89,524 remaining combinations leaves room for a third triple. The cover deliberately admits extra cell combinations. Its emptiness therefore excludes all actual angle choices.
