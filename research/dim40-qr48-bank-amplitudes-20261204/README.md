# The fixed QR48 cut stays at nine banks under separate amplitude changes

No numerical lower bound changes. This is an exact obstruction for replacing the dense layer of the [40D QR construction](../../verifications/improved/dim40-qr-central-split/) by whole QR48 banks with moderate, independently chosen amplitudes. It is not a bound for unrestricted 40D configurations.

Use the extended binary QR48 code with coordinates 0–7 erased. A bank is the complete projected coset with one fixed eight-bit prefix. Allow each bank its own positive amplitude vector `a`, with `sum(a_i²)=1` and

```
1/50 <= a_i² <= 1/32     for every retained coordinate i.
```

Scale the binary signs inside that bank coordinatewise by `a`. This permits different norms of the coordinates, and their locations can differ with the prefix. The upper endpoint would also suffice to clear every ordinary signed octad and root without using its signs. The obstruction below does not assume that any sparse layer is retained.

## A finite upper bound by averaging exact differences

For two banks with amplitudes `a,b`, write `c_i=a_i b_i`. Necessarily `1/50 <= c_i <= 1/32`. The possible amplitude interval has width `1/(20√2)`, so

```
sum(c_i) = 1 - ||a-b||²/2 >= 1 - 20/(20√2)² = 39/40.
```

It is also at most 1. Given the XOR `p` of the two eight-bit prefixes, every QR mother word with prefix `p` occurs as a difference between the two full banks. For any one of these words with projected body mask `w`, the geometric dot product is `sum(c_i) − 2 sum_{i in w} c_i`. If the banks are compatible, every such dot is at most 1/2.

For each of the 211 prefix differences whose minimum projected Hamming distance is below ten, [the witness](averaging_witness.json) lists finitely many projected body masks with nonnegative integral weights. Form a weighted average of their dot products. The minimum possible average in the product box and sum constraints is **strictly greater than 1/2** in every case. To minimize the weighted sum exactly, put the mandatory mass on every coordinate, then allocate additional mass to the lowest coefficients first. Fill the negative coefficients up to the upper total before giving any nonnegative coefficient mass to meet the lower total. In units of `1/800` all the box endpoints and both mass limits are integral.

The remaining 44 nonzero prefix differences have projected Hamming distance at least ten, so the resulting prefix graph is exactly the flat-sign graph. Exact clique branching finds no ten prefixes. The origin and eight unit prefixes still attain nine banks at uniform amplitudes. Each bank has 65,536 vectors, and the maximum in this amplitude interval is therefore **589,824**.

## Reproduce

Run `python -B research/dim40-qr48-bank-amplitudes-20261204/verify.py` from the repository root. The standard-library checker regenerates all (2^{24}) mother words, checks the witness membership, integral bounds and clique result, and uses no optimizer. Linear optimization proposed the integer averaging weights, but does not enter the proof. Other cuts, nonconstant amplitudes within one bank, leaving the stated interval, and nonlinear mixtures or replacements of the binary carriers are outside this result.
