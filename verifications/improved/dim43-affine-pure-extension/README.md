# One additional point in the 43-dimensional affine kissing code

The new lower bound is **2,921,074**. We keep all 2,921,073 points from the [previous affine code](../dim41-43-affine-sections/) and add the pure head with direction \((-262749912,-915211823,-305532000)\). The body coordinate is zero. This is a one-point extension, not a change to the shell populations.

The new vector's product with any point of the old code is strictly below \(12/25=0.48\). For a head \(z/D\), body squared radius \(r\), and new pure direction \(v\), the product is
\[
\frac{v\cdot z}{\sqrt{(v\cdot v)(z\cdot z+rD^2)}}.
\]
All points of a full affine family have the same value. We check all 119 full heads, 3,165 explicit small-body heads, and three old pure heads. The test compares integers using a floor square root; no floating-point decision enters the certificate. The strict bound also proves the new point is distinct from all the existing points.

Run `python verifications/improved/dim43-affine-pure-extension/verify.py` from the repository root. Its record is an extension certificate pinned to a Git blob of the original archive. For a full replay, verify the pinned parent code with its [exact shell verifier](../dim41-43-affine-sections/verify.py), then run this check.

The affine parent uses the rank-40 complement of \(P_{48p}\) and builds on the [P48 antipode sections](https://github.com/wcgbg/sphere-packing/tree/a0bc7f51444e42c3cbae0d2a910039cd50013500/packings_out/records/dim40-delta41). The separate bound of 2,553,792 is from [Yang et al.](https://arxiv.org/abs/2609.35051v1).
