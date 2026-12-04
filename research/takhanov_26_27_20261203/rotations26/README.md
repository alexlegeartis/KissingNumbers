# Rotating a Leech row in Takhanov’s 26-dimensional configuration

Fix the 201,212-point v0.2 parent. Let $r=(h,u,0)$ be any of the 69,120 Leech roots with octad norm squared 64 and complementary norm squared 64. Write $t$ for any unit vector in the two-dimensional tail plane. Consider all interior tilts
$$
x=(h,u\cos\theta,8t\sin\theta),\qquad 0<\theta<\pi/2.
$$
Both signs of $u$ occur. The norm squared of $x$ is 128. A blocker is a parent row whose product with $x$ exceeds 64.

**Proposition.** Each tilt with at most three blockers has $r$ in the parent and $\cos\theta>4/5$. Any compatible collection of such tilts costs at least one distinct parent deletion per insertion.

Indeed, the product with the signed endpoint $r$ is $64(1+\cos\theta)>64$. Two tilts with this same endpoint have residual product at least $64(\cos\theta_1\cos\theta_2-\sin\theta_1\sin\theta_2)>64(16/25-9/25)>0$. Their common octad part already contributes 64, so they cannot coexist.

## Integer proof of the proposition

The replay loads all 9,132 off-equator parent rows and generates all 69,120 signed endpoints. For a guard with integral numerator $a$ and denominator $d$, put $v=64d-a_I\mathbin{\cdot}h$, $w=a_J\mathbin{\cdot}u$, and $T=8a_{\rm tail}$. It blocks the candidate whenever $w\cos\theta+(T\mathbin{\cdot}t)\sin\theta>v$.

The azimuth of $t$ covers the whole circle. For a missing endpoint the verifier finds at least four distinct off-equator blockers throughout $0<\theta<\pi/2$. For a retained endpoint it finds at least three off-equator blockers throughout $\arccos(4/5)\leq\theta<\pi/2$, in addition to the equatorial endpoint itself. Internal cell boundaries are included.

The initial subdivision uses rational points on the unit circle obtained from tangent half-angle parameters $0,1/7,1/3,1/2,3/4,1$. On each azimuth arc a lower bound for $T\mathbin{\cdot}t$ is the lesser of the two endpoint values, or $-\lceil\|T\|\rceil$ when the derivative changes from negative to positive inside. Substituting this bound gives a linear sine–cosine expression on the polar arc. The verifier discards this guard if the expression has an interior minimum. Otherwise its minimum occurs at an endpoint. Equalities are allowed only at excluded endpoints of the polar domain. If both endpoints have the same positive threshold value, strict concavity gives the strict interior bound. All comparisons use integer arithmetic on rational circle coordinates. The largest grid denominator is below 10,000 and all products fit signed 64-bit arithmetic for the pinned input.

Of 4,313,600 coarse cells, 4,300,572 have enough guards at the first resolution. Subdividing each remaining polar and azimuth interval into four intervals in the tangent half-angle parameter certifies all 208,448 subcells.

## Replay

Run from this directory with NumPy and a C++17 compiler.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python verify.py /path/to/KissingNumbers/version2/certificates
```

The input is R. Takhanov’s [v0.2 release](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2). The coordinate archive is hash-pinned. A temporary directory holds the projected guard arrays and the verifier executable.
