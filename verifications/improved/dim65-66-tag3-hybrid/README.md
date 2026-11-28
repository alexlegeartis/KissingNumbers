# 65D and 66D: a certified older diagonal slice in the anisotropic shell

| Dimension | Published anisotropic predecessor | Improved lower bound | Net gain |
|---|---:|---:|---:|
| 65 | 428,888,834 | **429,784,834** | +896,000 |
| 66 | 436,988,678 | **437,862,150** | +873,472 |

Against the project rows at the start of this construction sequence, 425,170,770 and 434,471,332, the full improvements are +4,614,064 (+1.085%) in 65D and +3,390,818 (+0.780%) in 66D. The separate historical comparison is [Edel–Rains–Sloane](https://arxiv.org/abs/math/0207291), 331,737,984 in 64D; adjoining two/six perpendicular tail points gives 331,737,986/331,737,990. These are verified lower bounds only.

## The exact replacement

Use the embedded 64D rank-30 weight-16 and ordinary four-site signs and the 21 diagonal triple-donor groups of the [anisotropic predecessor](../dim65-66-anisotropic-q14/README.md). That common component has 424,903,424 points in each dimension and includes neither earlier full tagged stock nor a pure-tail code. Discard its new 65D 3,892-bank shell entirely, or, for 66D, discard only its 3,914-bank coset 5073 shell.

From the [published diagonal-triples proof](../dim65-68-dg-diagonal-triples/verify.py) retain the actual rephased complete banks with exactly the two tail places in the first two coordinate axes (mask 3). Their original signed full code has 14 body sites and tail coordinates \((s_1,s_2)\in\{\pm1\}^2\). On each bank keep **only** \(s_1=s_2\). This retains two antipodal tail values \((1,1),(-1,-1)\); the body portions need not be antipodally related. Fixing two coordinates of a 2,048-word extended-Hamming sign coset leaves exactly 512 words for either fixed pair, because its dual has minimum weight eight and thus the two-coordinate projection is onto. The old source verified all 4,767 distinct banks with their actual rephased signs, including all bank–bank and bank–triple angles, and no deletions. A subset on the same coordinates keeps that proof. The common triple-donor tail vectors, likewise proportional to \((1,1)\), keep their original angle to these banks. In 65D compress the line isometrically to one axis; nothing changes in any of those angles or norms.

## Why this old slice fits this new carrier

All 4,767 body masks are in the **same** anisotropic class \(R+5073\) from the predecessor, not just in RM(3,6). The 3,904 generated mothers use the original offset 822310 added to each old dense cubic label, with every quadratic translate; 822310 and 5073 differ by the rank-eight cubic span of \(R\). For the 863 added tagged stock, the checker computes the ANF of each actual bitmask from the pinned gzip and checks degree at most three, weight 14 and the same cubic coset. The source count and mutual distinctness of all 4,767 as well as their completed affine sign charts come from the pinned historical checker. The incremental checker independently verifies coset membership for every family and reruns the preceding new-shell replay; it does not repeat the historical BMI2 program.

The retained bank norms are 16. Against every embedded weight-16 support in \(R\), the anisotropic difference coset has minimum binary weight 14, so the body intersection is at most eight. The old full dense mother and the four-site signs in the embedded base give raw dot at most 14 and 4 respectively, their relevant limits being 16 and 4. Against the diagonal donors preserve the original tags, bodies, signs and orientations, as above. This checks every old common-component type without bringing over the historical atlas layer or any unrelated old stock.

For 66D use the predecessor's \(R+2422\) and \(R+6823\) banks on the other two antipodal hexagon axes, at angle \(60^\circ\) from the axis of \((1,1)\). Any two distinct used cosets have anisotropic difference and hence pair support overlap at most seven. The raw head inner product between their axes has absolute value one, giving dot at most eight, irrespective of the body sign phases. Among either of those new cosets all checking is inherited from the predecessor, up to one rigid tail rotation. Mixed angles of those new cosets with the diagonal triple profiles were established there uniformly for *every* relative orientation. In 65D add two unit pure-tail poles; in 66D add the six unit hexagon vertices. The maximum normalized tail norm of a retained 14-body vector is \(\sqrt2/4<1/2\); the older diagonal donor tail has smaller normalized norm and the remaining common component has tail zero.

The totals are \(424903424+4767\cdot1024+2\) and \(424903424+(3892+4767+3996)\cdot1024+6\). No transformed higher-dimensional stock is counted on top of the already published bounds.

## Replay

From the repository root run:

    node verifications/improved/dim65-66-tag3-hybrid/verify.cjs .

The proof pins the actual archived 66D driver, rephase data, native checker and tagged witness, as well as the immediately prior new-shell verifier. The independent ancestry can additionally be replayed with the earlier package's documented native prerequisites; the new checker itself needs only Node.js and the two complete published packages in the same checkout. No solver or floating-point tolerance is used.
