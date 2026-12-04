# Whole-bank continuation above 31D, 5 December 2026

The main positive result is the [67D and 68D hyperplane rebuild](../../verifications/improved/dim67-68-expanded-hyperplane-palette/).
The signed-translation freedom mattered after the layout was chosen.
With immutable sparse signs the 68D layout netted 903,168 points.
Recovering 96 sparse banks brought that to 1,099,776.

`atlas_geometry.py` reproduces the front-end geometric census.
For each of 126 affine hyperplanes, enumerate all 65,536 degree-three
and higher phases, check the 80 dense parents with every marked
minimum-weight exception, then check the off-axis donors at all
available tails. There are 23,630 surviving (plane, phase, tail)
triples in 67D and 82,278 in 68D before sparse costs and other atlas
planes. The output also records the exact number of incumbent
same-tail plane conflicts under the restricted-phase parity test
used in this search. Run `python3 atlas_geometry.py 68 /tmp/geom68.npz`
with NumPy. The independent certificate itself requires no NumPy.

The winning search jointly priced the union of sparse deletions and
atlases with different surviving tail masks. Then each paid bank
was tested over all sign translations modulo its dual space, holding
the total parity and every old sparse–sparse guard fixed. With the
same expanded 68D atlas fixed, I found no positive local insertions
in the fixed thin trace-kernel model when keeping the other tails
on the same plane and the other hyperplanes. That is not an
exclusion of a wholesale thin-kernel atlas.

## Lower shelves not superseded by the atlas result

- **32D.** The 171 admissible exceptional supports yield 43,776
  signed candidates with the other octads frozen. Pointwise ejection
  and signed-coordinate reflection walks did not beat the 1,824
  exceptional signs. The partial-sign CP model did not prove
  optimality.
- **36D.** A rotated-copy trade gives
  [506,646](../../verifications/improved/dim36-ct-rotation-exchange/).
  Joint ejection using all Coxeter–Todd triple-root candidates priced
  against the frozen two-block stock produced no further gain in the
  tested neighborhoods. More than 75 million new triples had at most
  three two-block blockers, so this is not a global closure.
- **37D.** Exact support trades did not find a second 12-flat disjoint
  except for at most four sites from the established one and costing
  at most 512 old points in the all-bank guard model. The tested
  disjoint 16-flat port was also infeasible under its conservative
  overlap constraints. Both results concern that interface only.
- **38D–40D.** The joint near-octad and signed-star pass gave a
  [four-point 38D gain](../../verifications/improved/dim38-joint-sparse-continuation/)
  and no gain in 39D or 40D in its capped support neighborhoods.
  Separately, the exact covering radius of the fixed [36,16,10]
  affine body kernel is eight. In 38D and 39D, that forces full-bank
  tail sets into the existing orthoplex bound. A better dense layer
  must change the kernel, admit partial banks, or change the amplitude
  regime. This does not bound general kissing constructions.
- **41D–43D.** Explored affine head-body motions and residue-difference
  shell tests. The larger variant shells were stopped without a new
  verified witness or an optimality claim.
