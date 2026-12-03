# Reinserted hyperplane atlas row in 68 dimensions

**486,065,946 points**, an increase of **36,864** over the
[verified incumbent](../dim66-68-dg-rephased-banks/).

Take the incumbent, omit zero-based sparse banks
`3492, 10263, 10678, 24486, 25856, 26583`, and insert all 24 tails
on atlas row 89, with the original quadratic phases in the same order.
Replace the row's high-degree translation index 1607 by 138
(`0x88c04800` on its 32 sorted positions). The incumbent already
omits all 24 fibres on that row. Each inserted fibre and each removed
bank has 2,048 points.

The verifier uses the same deterministic affine sign completion and sign
translations as the incumbent. It checks all 80 parents and the 96
weight-four minimum differences against their active sites, the 22 DG
donors, and overlap parity on the 44 nonparallel atlas planes. Within
the reinserted plane the same 24 distinct phases have the same pairwise
distance bounds as before, since the common shift cancels. The four-site
and pole bounds depend only on absolute coordinate magnitudes and are
unchanged.

For each sparse bank that can conflict by magnitude, restrict its affine
signs and the inserted binary code to the overlap. The dual of the sum
of those projected linear spaces is the intersection of their annihilators.
The test obtains it by taking the completed sparse dual words supported
on the overlap and imposing orthogonality to every atlas generator.
The affine right-hand side includes both shifts and the fixed tail signs.
With dot products in units of √2 the bound is 12, and the magnitude sum
is at most 16. Thus a violation can occur only at zero disagreement,
or a single unit-weight disagreement if the sum exceeds 14. Test these
words directly by their syndromes. The same six banks are the only
conflicts for each of the 24 inserted fibres.

Run `python3 -B verify.py` from this directory. Requires a C++20
compiler and BMI2. Incumbent-incumbent inequalities are inherited from
the predecessor certificate; this replay checks the changes.
