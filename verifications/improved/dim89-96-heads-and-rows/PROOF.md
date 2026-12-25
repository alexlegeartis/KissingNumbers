# Three changes to kissing configurations in dimensions 89 through 96

All comparisons refer to [Kravatskiy's snapshot 2e19e6ec44bdaf59193d0971c309221244b42fcf](https://github.com/alexlegeartis/KissingNumbers/tree/2e19e6ec44bdaf59193d0971c309221244b42fcf/verifications/improved). Directory names below are relative to its verifications/improved directory. The supplied files certify changes to explicit constructions. They assume the indicated parent configurations, including the coding theorems used there. There is no claim of optimality or of an exhaustive literature search.

Normalize each nonzero vector individually. For squared norms R and S, a raw product at most √(RS)/2 suffices. This also proves distinctness. Across all three constructions the values in claims.json satisfy

    lower_bound = base + added − removed
    gain = lower_bound − comparison.

The base can precede the last augmentation in the comparison. No displaced augmentation is counted twice.

## Shared four-dimensional frames

Write E and O for the even and odd parity vertices of the sign cube in four coordinates, and A for the eight signed coordinate vectors of length 2. Each consists of four orthogonal axes with both signs. Within each frame take the representative with first nonzero entry positive, in lexicographic order, and label the four representatives 0 through 3. Between different frames absolute products equal 2. Entries on a signed two-coordinate D4 root give absolute product at most 2. These small identities are checked directly. The old triality frames and many ingredients of the inner codes originate in the snapshot.

## 89D and 91–93D. Signed heads on ordered triples

Use the 88-coordinate body in dim89-96-rs-axis-code-repack for 89D, dim91-92-anisotropic-three-row for 91–92D and dim93-anisotropic-three-row-transfer for 93D. The last includes the long shell of dim93-z8-long-radius-shell. A record in witness/triplesH.txt is five signed integers (padded with zeros after H = dimension − 88), followed by three distinct zero-based body row indices a,b,c. For H = 1 use head 2x, x = ±1. Otherwise x is a D_H root with two signed unit entries and the head is √2 x.

Place E, O, A in rows a,b,c respectively. Use every ordered triple of labels (i,j,i XOR j) and all eight independent signs in the body. The head is fixed. Each record gives 128 vectors of squared norm 16. Two distinct label triples agree in at most one place and changing even one sign on equal labels lowers the body product by at least 8. Thus the product including the head is at most 8.

For distinct records let q be the common row count and r the number carrying identical frames in both. Let G be half the **signed** head product. The search used the conflict rule

    q + r + G > 4.

The verifier rejects any such pair. The bound follows since a frame match contributes at most 4 and a different frame at most 2. Taking the signed head product allows more pairs than a bound on its absolute value would allow. The search repeatedly removed records, tried replacements and filled unblocked positions. Only the resulting records enter the proof.

### Interfaces with retained points

* A uniform four-row triality pattern matches at most one of the three different tags. Thus q+r ≤ 4. In 89D all triality patterns are uniform. In 91–93D the checker also tests each of the 40 complementary and 14 non-Steiner patterns explicitly. The retained 16 seven-row patterns must satisfy (q+r)² ≤ 28. The 17 anisotropic three-row patterns use the same test with each old row weighted by its factor and right hand side 36. These are precisely the raw product comparisons for squared norms 16, 28 and 36.
* A short matching pattern occupies at least five rows and sees at most 6√2 in total, so its squared product is at most 72 ≤ 4·20. A single ordinary D4 root sees at most 2. A doubled-root Golay pattern sees at most 12 and has squared norm at least 80.
* A short dense vector has squared norm at least 88. Its body sees at most 12 and its head has length at most √8, giving a total below 18. In 93D the long dense vector has squared norm 636/5. Its head entries have magnitude 14/5, giving a total at most 12 + 28√2/5 < 20. Both clear the caps.
* A unit pure-head point sees at most 2 from any record. Retain the two poles in 89D. In 91D and 92D add all 12 and 24 normalized D_H roots respectively. These are mutually compatible and the old body-only points are orthogonal to them. The old dense head has squared norm at most 8 out of at least 88. In 93D retain the 40 pure D5 roots and remove every head-body root from dim93-z8-split-d5-heads, costing 4·88·5 = 1,760.

The four files have 429, 1,524, 2,474 and 2,753 records. All these counts are recomputed by verify.py.

## 90D. More than one constant phase per word

Use the geometry and weight-15 census of [dim90-qr16-constant-rails](https://github.com/alexlegeartis/KissingNumbers/tree/2e19e6ec44bdaf59193d0971c309221244b42fcf/verifications/improved/dim90-qr16-constant-rails). Start at 21,956,420,122 from dim86-90-qr-pless-phase7906, with the QR weight-15 realization as in the 90D comparison. Use the same ternary self-dual extended QR48 minimum-15 theorem, dense shortening and small layers. The retained weight-15 words each get a translation of the same 7,906-word distance-five phase set. This preserves all their old inequalities because distinct outer words clear the cap independently of phases. The translations change jointly with the donor choices.

On each of the 45 planes let t_j be the unit equilateral triangle and h_j = t_j − t_(j−1), with indices modulo 3. For each marked weight-18 word u with prefix (0,1,2), delete the prefix. Map nonzero symbols 1,2 to h_j,−h_j and include the antipode. Its squared norm is 48. A single u can now occur for several j. In particular two distinct phases on the same u have product −24 and negating one gives +24, still admissible. For all different records the verifier computes twice the absolute product as

    |(6 if phases coincide else −3) · (same-sign overlap − opposite-sign overlap)|

and tests it against 48. The negative copy of an individual record is automatic.

For either sign of the dense triangle embedding the maximizing trit on each occupied plane is its phase, decreased by one on the corresponding signed subset. Both maximizing patterns have nonzero syndrome against the donor restriction, as checked in the ternary field. Every dense shortening annihilates this restriction by self-duality. One loss of 3/2 therefore reduces the product to at most 22.5. The old square, five-plane, three-plane and D-root bounds are 4√3, 15/2, 3√3 and 2√3 respectively, independent of phase, at old squared norms 4,5,3,2.

Against an old weight-15 outer word a full ternary distance of at least 18 gives shortened distance at least 16. The only other possible full distance is 15 by the minimum and divisibility by three. Shortening then gives 13 and hence a baseline squared Euclidean distance of 39. Let C and O be the same-sign and opposite-sign common positions in the old support. A phase different from j on C or equal to j on O raises the distance by at least 9, which suffices since 45 + 48 − 48 < √(45·48). Thus forbid old phase words whose j-symbol set contains C and avoids O. Both donor signs are checked for every old antipodal pair, with the same phase on the negative bank.

The search kept a list of possible translations for each old antipodal pair. Each proposed extra phase was accepted only if all affected lists stayed nonempty. The final lists are reduced to one choice per pair. Of 2,189 marked labels, 577 take one phase, 753 take two and 859 take three. This gives 4,660 pairs, a gain of 2(4,660 − 2,189) = 4,942 points.

The adapted C++ checker reconstructs the QR generator, all 415,104 parent minimum words, the 130,944 shortened words, all 31,248,465 pairs of phase words and 404,883 close signed incidences. In qr90/rails.bin the old little-endian QR1690v1 layout is retained. The eight-byte magic is followed by u32 record count and u16 shift count. Each record has two u48 masks and a u8 phase. Each shift has two u16 masks. The 65,472 u16 shift indices follow in ascending order of the positive old mask pairs (first nonzero symbol 1). The uniqueness check is now on the full word-phase pair.

## 94–96D. Removing grouped roots before choosing row patterns

Start with dim94-95-mixed-tetrad-axis-sign-fibres or dim96-mixed-tetrad-row-alphabet-repack, before the final concentrated six-coordinate layer. The earlier construction removed roots in its last step. Removing them before selecting new frame patterns allows several axial rows in one physical Reed–Solomon group. This enables whole new families of mixed frames. We then pack six-site supports around the new families.

Keep the six physical amplitude-four Reed–Solomon groups of dim93-96-e7-rs-root-augmentation, of sizes 14,16,16,16,16,16 for 94–95D and all 16 for 96D. Remove all four roots on every pair inside a group. The cost is 2,764 in 94–95D and 2,880 in 96D. The 95D exceptional coordinate is excluded from all new points. Every retained root through that coordinate has product at most 2√48 < 24 against any new point.

### Coordinates

In 96D use rows 0 through 23 in physical order. In 94–95D the 88 body coordinates fill rows 2 through 23. Introduce row 24 on the six eligible head sites, with two flat frames on its first four sites and an axial frame on all six. In 94D label the six head sites by (h₂,h₃,h₅,h₆,h₇,√3 h₀) in the eight-coordinate notation of dim94-95-e6-e7-head-exchange. This simply names the positions inside the last physical group. In 95D use (h₁,h₂,h₃,h₅,h₆,h₇) from dim95-e7-108-heads, skipping √2 h₀. These six positions are numbered 88 to 93 in the witness in both dimensions. Their magnitudes are at most 2 on every dense vector and the sum of magnitudes on the first four is at most 4. The checker reads all 68 and 108 head records to verify these statements. The old body-only layers vanish on the head.

### Six occupied rows

Each line of witness/modes94.txt or modes96.txt holds disjoint masks A,E,O of union size six, giving the frame on each occupied row. The same file is used in 94D and 95D. The old root restriction of one axial row per group is dropped. Against the amplitude-four layer the relevant bound is instead the sum, over physical groups, of the maximum entry magnitude on any eligible site of that group. The sum must be at most six. A straddling body row is charged in both groups. This gives raw product at most 24.

Read the occupied rows in increasing order. Construct the standard restricted quinary Reed–Solomon code from dim89-96-rs-axis-code-repack by evaluating cubics at 0 through 4 with leading coefficient as slot six. Omit symbols (0,0,0,0,4,4) respectively and relabel to 0 through 3 in increasing order. This gives 164 words. When row 24 is axial, admit **all five** leading coefficients. There are now 205 words. Append (3,3,3,3,3,5) to obtain 206 words using all six eligible axes. For the extra word the first five symbols correspond to field values (4,4,4,4,3). Four agreements omitting the fifth point would force the excluded constant 4. If one of the first four points is omitted, the fifth value 3 is fixed and the sum of all five evaluations of a cubic over F₅ must be zero. The missing value would have to be 0, forbidden there. Thus the new word agrees in at most three positions. The checker also tests every pair directly. Both lists have minimum distance three. Apply all 32 even sign patterns independently to each axis word. Within the mode at most three axes agree on different words, and equal words with different signs reverse at least two rows. All vectors have squared norm 24 and product at most 12.

Between modes let q count common rows and r count matching frames on those rows. The raw bound is 2(q+r), also on row 24 because an axial site outside the flat support contributes zero. The checker requires q+r ≤ 6 against every newly selected mode and all 925 or 1,771 old modes, including partial ones. On the old BCH supports any shared flat row is charged as a match. Their ordinary and paired supports are regenerated using the XOR rules in dim94-96-bch-flat-phase and dim94-96-bch-paired-group-append. For the 85 matching patterns in 94–95D, with old squared norm 4w, the bound is 2√2 q, so q² ≤ 3w suffices. Against the dense and doubled-root rows each new row contributes at most 4, giving at most 24 against squared norm 96.

The search enumerated patterns passing these tests against the retained stock, then formed a conflict graph on common four-row subsets. A greedy independent set was enlarged by perturbation and one-for-two exchanges. The witness contains 711 ordinary and 166 extended modes in 94–95D and 750 ordinary modes in 96D.

### Six individual sites

Read each consecutive six bytes of witness/sites94.bin or sites96.bin as strictly increasing coordinate indices. Use entries of magnitude 2 with all 32 even sign choices. The raw cap is 12 against squared norm 24 and 24 against squared norm 96.

* No four-subset repeats. Distinct supports therefore share at most three positions. Equal supports with different signs have product at most 8.
* Each support meets at most three physical groups, in arbitrary proportions. Thus it sees at most 24 against an amplitude-four Reed–Solomon point. The l1 norm 12 already suffices for the other long layers (magnitudes at most 2 on eligible sites) and for the BCH layers (magnitudes at most 1).
* Against every old or new six-row pattern, charge 4 once per occupied axial row and 2 per site on a flat row. On row 24 the flat charge includes only the four eligible flat sites. Test the sum against 12. For a matching pattern let m count the sites on its active rows, capped at two per row. The bound is 2√2 m and the check is m² ≤ 3w. The checker groups identical multiplicity profiles only after checking every literal support and all its four-subsets.

Candidate supports were ranked by the sum of the frequencies of their fifteen four-subsets in the admissible pool. Scanning from small to large and reserving each accepted four-subset gives the supplied witnesses. This permits even three or four sites in one ordinary row.

The resulting counts are 711·5,248 + 166·6,592 + 19,958·32 − 2,764 = 5,461,492 above the shared 94–95D bases and 750·5,248 + 7,187·32 − 2,880 = 4,163,104 above the 96D base. The last published layers had net increments of 114,536 and 938,848 respectively. Subtracting these gives the gains in the table.

## Scope of replay

The supplied integer checks cover new points within each class, interactions across new classes and their bounds against the old classes. The search is unnecessary for verification. The parent lower bounds, unchanged old-old inequalities and parent coding theorems are inherited. In particular this package does not independently prove the Z8 minimum or the QR48 minimum. The snapshot contains the proofs and references for these premises. Source data used in the Python checks are listed by path and SHA-256 in inputs.json. The 90D code checks its phase data separately. Passing --repo compares those files to the checkout.
