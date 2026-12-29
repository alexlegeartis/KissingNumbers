#!/usr/bin/env python3
"""Run every verification in this repository and report a single verdict.

    python run_all.py              # 274 scripts, including large exact certificate replays
    python run_all.py --full       # 424 scripts
    python run_all.py --list       # just list what would run
    python run_all.py --changed    # do not re-run a job whose inputs have not moved
    python run_all.py --only dim31 # just the jobs whose label or command matches
    python run_all.py --skip-paper --repository-only # leave the manuscript snapshot alone

    python run_all.py --sota --quick # short replays for the results labelled SOTA in README.md
    python run_all.py --sota         # also replay the slow coset and binary-code checks

The SOTA profile omits historical constructions, searches and manuscript checks. Its
coverage report distinguishes a fresh replay, reuse of earlier checks, deferred work,
and inherited inputs. See SOTA_VERIFY.md for the remaining population and GPU-family gaps.

--changed.  A verification that re-runs unchanged work is mostly a waste of an hour, so each
job records what it read and the digest of every one of those files, in .run_all_cache.json,
and is not re-run while all of them and its own package tree are unchanged and the interpreter
and library versions are the same.  WHAT A JOB READS IS MEASURED, NOT DECLARED: these scripts
reach across package boundaries -- dim68-69 reads dim73-95's Gram, dim32-44-ers-audit reads
RESULTS.md, dim49-63 reads a coordinate file from outside the repository altogether -- so a
hand-written list would be wrong the first time anyone added a read.  Every child therefore runs
with an audit hook (sys.addaudithook, the "open" event) that logs each file it opens, and an
import is charged to the SOURCE its .pyc came from.  A job whose entry has no measured set --
because it passed before this existed -- is skipped only when NOTHING in the tree has changed.
Uncertainty means run.

The verdict says how many were not re-run and when they last passed; a run that skipped
anything never claims more than it checked.  --changed is opt-in, and it is not what a release
does: for that, and for anyone reproducing the repository, run the whole thing.

The minutes in the table below are BUDGETS, deliberately generous, so their sum overstates
the total -- the fast set is quoted from a measured run instead (2327 s over 59 scripts,
2026-09-16, with the machine to itself; 4495 s over the same 59 the afternoon before, and
1557 s over 55 on one laptop at the 2026-08-30 release).  RUN IT ALONE: the same 59
scripts took 10844 s on that afternoon while another job held a few gigabytes,
and dim29-30-frame-layer/verify.py 30 alone went from 174 s to 8518 s -- 49 times -- because
its blocked matmuls start swapping.  Nothing failed, but a wall-clock budget elsewhere in
the suite can, so a contended run is not a verdict on anything except the machine.

Two budgets were not generous but wrong.  scripts/verify_poles.py was budgeted at 0.5
minutes, which was right when the axis layers were the lattice-shell ones (248 points at
k = 23) and 19x low once they became rotated copies (93 074).  It is still the longest job
in the fast set, at 517 s measured against a budget of 18 minutes -- and it has been over
its own budget twice, at 9.4 and again at 10.5, each time because the layers under it grew.
dim31-sqrt3-layer/verify31.py was shipped at 3.0 and measured at 205 s alone and 282 s in
the suite, so it was over its budget on the day it was written; it went to 8.0, and on
2026-09-17 the package was superseded by dim31-frame-layer/verify.py 31, budgeted at 7.0
against 409 s measured alone.  A budget
that is only ever written once is a budget that describes the day it was written.

Nor is the TOTAL comparable across days: the machine moves under it, and so does the suite.
Compare the per-job times, not the sum.

Each script exits non-zero if any of its own checks fails; this collects the results.
Nothing here re-proves anything that the individual scripts do not -- it is a convenience,
and the place to look when something breaks after an edit.

Requirements: Python 3.9+, numpy and scipy for the verifications, and sympy for the
paper's formula check. The October coset replay also uses threadpoolctl. The optional older population replay additionally needs
python-flint and a C++17 g++ compiler. OR-Tools is imported only by CP-SAT models that are not
run from here -- the retired ones kept for the record, and
verifications/improved/dim73-95-gamma72-caps/scripts/k11_optimal.py, which settles dimension
83's partition as exactly optimal rather than merely best-found.  A job that cannot import one of
the packages named in OPTIONAL below is reported as skipped, and the skip says which package;
a job that cannot import anything else has FAILED -- above all a module of this repository's
own, which used to be reported as a skip inside a run that reported 0 FAILED.

MEMORY.  Two of the `--full` jobs are memory-hungry and are better run on their own:

    verifications/superseded/dim27-triple-partition/scripts/verify_exhaustive.py    (all
        20 108 045 530 pairs, blocked, but the blocks are large)
    verifications/improved/dim49-63-p48-caps/scripts/regenerate.py                (~4 GB)

On a machine with little free memory, `--full` can lose the whole run to the first of
those.  Run them individually if that happens; each is self-contained and exits non-zero on
failure like everything else here.
"""
import hashlib
import json
import os, re
import subprocess
import sys
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
V = os.path.join(HERE, 'verifications')


def _paper():
    """the paper's directory, inside this package or beside it -- whichever holds it

    It shipped INSIDE from 2026-08-30 so that its three checkers run in a clone instead of
    skipping; before that it was a sibling, and a checkout may still be arranged that way.
    Both are accepted, and a layout with neither leaves the three jobs to skip as they did."""
    for c in (os.path.join(HERE, 'paper'), os.path.join(HERE, os.pardir, 'paper')):
        if os.path.exists(os.path.join(c, 'kissing46.tex')):
            return c
    return os.path.join(HERE, 'paper')


PAPER = _paper()

# (label, directory, argv, minutes, in the fast set?)
JOBS = [
    ('dim36-ct-triangle-refill: exact triangle switches and phase refill', os.path.join(V, 'improved', 'dim36-ct-triangle-refill'), ['verify.py'], 1.0, True),
    ('dim36-ct-triangle-refill: explicit changed-point pairs', os.path.join(V, 'improved', 'dim36-ct-triangle-refill'), ['verify_expanded.py'], 1.0, True),
    ('dim37-qr-flat-repack: exact signed 12-flat substitution', os.path.join(V, 'improved', 'dim37-qr-flat-repack'), ['verify.py'], 0.1, True),
    ('dim37-qr-radical-families: exact layered construction', os.path.join(V, 'improved', 'dim37-qr-radical-families'), ['verify.py'], 1.0, True),
    ('dim37-qr-radical-families: explicit radical pair audit', os.path.join(V, 'improved', 'dim37-qr-radical-families'), ['audit.py'], 1.0, True),
    ('dim37-qr-shared-stars: exact sparse insertion', os.path.join(V, 'improved', 'dim37-qr-shared-stars'), ['verify.py'], 1.0, True),
    ('dim37-qr-shared-stars: independent seven-site surd audit', os.path.join(V, 'improved', 'dim37-qr-shared-stars'), ['audit_six.py'], 1.0, True),
    ('dim37-qr-shared-stars: independent signed-root incidence', os.path.join(V, 'improved', 'dim37-qr-shared-stars'), ['audit.py'], 1.0, True),
    ('dim36-ct-nonlocal: exact CT phase code', os.path.join(V, 'improved', 'dim36-ct-nonlocal'), ['verify.py'], 1.0, True),
    ('dim36-ct-nonlocal: independent shell and coset audit', os.path.join(V, 'improved', 'dim36-ct-nonlocal'), ['verify_independent.py'], 1.0, True),
    ('dim38-qr-octad-switches: exact octad switches and signed stars', os.path.join(V, 'improved', 'dim38-qr-octad-switches'), ['verify.py'], 1.0, True),
    ('dim38-qr-octad-switches: independent signed-coordinate audit', os.path.join(V, 'improved', 'dim38-qr-octad-switches'), ['audit.py'], 1.0, True),
    ('dim38-qr-star-trades: exact star trade', os.path.join(V, 'improved', 'dim38-qr-star-trades'), ['verify.py'], 1.0, True),
    ('dim38-qr-star-trades: independent star and root audit', os.path.join(V, 'improved', 'dim38-qr-star-trades'), ['audit.py'], 1.0, True),
    ('dim38-qr-free-offsets: exact dense and sparse layers', os.path.join(V, 'improved', 'dim38-qr-free-offsets'), ['verify.py'], 1.0, True),
    ('dim38-qr-free-offsets: independent fibre audit', os.path.join(V, 'improved', 'dim38-qr-free-offsets'), ['audit.py'], 1.0, True),
    ('dim37-38-qr-merge: exact compressed code geometry', os.path.join(V, 'improved', 'dim37-38-qr-merge'), ['verify.py'], 1.0, True),
    ('dim37-38-qr-merge: independent difference and support audit', os.path.join(V, 'improved', 'dim37-38-qr-merge'), ['audit.py'], 1.0, True),
    ('dim36-37-ct-cell-rebuild: exact coset geometry', os.path.join(V, 'improved', 'dim36-37-ct-cell-rebuild'), ['verify.py'], 1.0, True),
    ('dim36-37-ct-cell-rebuild: independent short-shell audit', os.path.join(V, 'improved', 'dim36-37-ct-cell-rebuild'), ['audit.py'], 1.0, True),
    ('dim29-even-grid-exchange: exact projected-grid trade', os.path.join(V, 'improved', 'dim29-even-grid-exchange'), ['verify.py'], 1.0, True),
    ('dim26-ambient-guard-rebuild: exact ray exchange', os.path.join(V, 'improved', 'dim26-ambient-guard-rebuild'), ['verify.py'], 1.0, True),
    ('dim26-section-rational-kernel: exact section and rational kernel', os.path.join(V, 'improved', 'dim26-section-rational-kernel'), ['verify.py'], 7.0, True),
    ('33D joint signed refill and complete geometry', os.path.join(V, 'improved', 'dim33-joint-signed-refill'), ['verify.py'], 0.1, True),
    ('dim33-octad-switches: exact support and angle replay', os.path.join(V, 'improved', 'dim33-octad-switches'), ['verify.py'], 1.0, True),
    ('dim33-octad-switches: expanded integer-coordinate replay', os.path.join(V, 'improved', 'dim33-octad-switches'), ['audit.py'], 1.0, True),
    ('dim34-octad-switches: exact support and angle replay', os.path.join(V, 'improved', 'dim34-octad-switches'), ['verify.py'], 1.0, True),
    ('dim34-octad-switches: expanded integer-coordinate replay', os.path.join(V, 'improved', 'dim34-octad-switches'), ['audit.py'], 1.0, True),
    ('dim89-two-color-latitudes: asymmetric two-color latitude and sparse replay', os.path.join(V, 'improved', 'dim89-two-color-latitudes'), ['verify.py'], 1.0, True),
    ('dim92-96-shifted-dodecacode-outer-extension: larger shifted dodecacode pattern lists', os.path.join(V, 'improved', 'dim92-96-shifted-dodecacode-outer-extension'), ['verify_shifted.py'], 12.0, True),
    ('dim89-mixed-matching-rows: mixed matching row codes', os.path.join(V, 'improved', 'dim89-mixed-matching-rows'), ['verify.py'], 0.5, True),
    ('dim88-89-signed-row-designs: signed plane and row designs', os.path.join(V, 'improved', 'dim88-89-signed-row-designs'), ['verify.py'], 0.5, True),
    ('dim88-full-pless-chord-marks: full Pless census and chord ranks', os.path.join(V, 'improved', 'dim88-full-pless-chord-marks'), ['verify.py'], 15.0, True),
    ('dim88-89-golay-variable-punctures: variable-puncture Golay supports', os.path.join(V, 'improved', 'dim88-89-golay-variable-punctures'), ['verify.py'], 2.0, True),
    ('dim92-96-flat-rs-layers: flat Reed–Solomon layers', os.path.join(V, 'improved', 'dim92-96-flat-rs-layers'), ['verify_flat.py'], 2.0, True),
    ('dim61-66-nonary-affine-caps: signed nine-support affine cap geometry', os.path.join(V, 'improved', 'dim61-66-nonary-affine-caps'), ['verify.py'], 45.0, True),
    ('dim95-e7-108-heads: exact Gram and sparse-layer replay', os.path.join(V, 'improved', 'dim95-e7-108-heads'), ['verify.py'], 1.0, True),
    ('dim92-z8-variable-radius-heads: variable-radius and hexacode replay', os.path.join(V, 'improved', 'dim92-z8-variable-radius-heads'), ['verify_flat.py'], 2.0, True),
    ('dim93-z8-variable-radius-heads: variable-radius and hexacode replay', os.path.join(V, 'improved', 'dim93-z8-variable-radius-heads'), ['verify_flat.py'], 2.0, True),
    ('dim92-z8-variable-radius-heads-continuation: enlarged variable-radius and hexacode replay', os.path.join(V, 'improved', 'dim92-z8-variable-radius-heads-continuation'), ['verify_flat.py'], 2.0, True),
    ('dim93-z8-variable-radius-heads-continuation: enlarged variable-radius and hexacode replay', os.path.join(V, 'improved', 'dim93-z8-variable-radius-heads-continuation'), ['verify_flat.py'], 2.0, True),
    ('dim91-z8-asymmetric-planes: asymmetric head planes and sparse replay', os.path.join(V, 'improved', 'dim91-z8-asymmetric-planes'), ['verify_flat.py'], 2.0, True),
    ('dim61-62-omitted-fibre-spikes: omitted-fibre spikes', os.path.join(V, 'improved', 'dim61-62-omitted-fibre-spikes'), ['verify.py'], 0.5, True),
    ('dim62-coordinate-weighted-distance: coordinate-weighted 62D kernels', os.path.join(V, 'improved', 'dim62-coordinate-weighted-distance'), ['verify.py'], 0.5, True),
    ('dim61-62-marked-caps: Marked caps and nine-support refill', os.path.join(V, 'improved', 'dim61-62-marked-caps'), ['verify.py'], 10.0, True),
    ('dim63-balanced-nine-refill: Balanced signed nine-support refill', os.path.join(V, 'improved', 'dim63-balanced-nine-refill'), ['verify.py'], 75.0, True),
    ('dim63-64-dense-owner-clones: cloned dense owners', os.path.join(V, 'improved', 'dim63-64-dense-owner-clones'), ['verify.py'], 1.0, True),
    ('dim63-64-mixed-depth-clones: mixed-depth dense owner clones', os.path.join(V, 'improved', 'dim63-64-mixed-depth-clones'), ['verify.py'], 1.0, True),
    ('dim65-mixed-depth-transfer: mixed-depth transfer to 65D', os.path.join(V, 'improved', 'dim65-mixed-depth-transfer'), ['verify.py'], 1.0, True),
    ('dim66-67-mixed-depth-transfer: mixed-depth transfer to 66–67D', os.path.join(V, 'improved', 'dim66-67-mixed-depth-transfer'), ['verify.py'], 1.0, True),
    ('dim63-67-gf8-norm-poles: GF(8) norm pole replacement', os.path.join(V, 'improved', 'dim63-67-gf8-norm-poles'), ['verify.py'], 1.0, True),
    ('dim66-67-netto-signed-trades: signed Netto trades', os.path.join(V, 'improved', 'dim66-67-netto-signed-trades'), ['verify.py'], 1.0, True),
    ('dim65-67-bch-exterior-caps: exterior BCH cap bodies', os.path.join(V, 'improved', 'dim65-67-bch-exterior-caps'), ['verify.py'], 12.0, True),
    ('dim66-67-kerdock-axis-owners: Kerdock-axis owner lifts', os.path.join(V, 'improved', 'dim66-67-kerdock-axis-owners'), ['verify.py'], 12.0, True),
    ('dim94-95-mixed-triality: mixed triality six-row append', os.path.join(V, 'improved', 'dim94-95-mixed-triality'), ['verify.py'], 0.5, True),
    ('dim94-95-matching-row-append: matching-row append', os.path.join(V, 'improved', 'dim94-95-matching-row-append'), ['verify.py'], 0.5, True),
    ('dim96-mixed-triality-six-rows: mixed triality append', os.path.join(V, 'improved', 'dim96-mixed-triality-six-rows'), ['verify.py'], 0.5, True),
    ('dim96-affine-phase-projections: affine-phase append', os.path.join(V, 'improved', 'dim96-affine-phase-projections'), ['verify.py'], 0.5, True),
    ('dim96-partial-triality-fibres: partial triality fibre append', os.path.join(V, 'improved', 'dim96-partial-triality-fibres'), ['verify.py'], 0.5, True),
    ('dim89-96-rs-axis-code-repack: restricted Reed–Solomon axis repack', os.path.join(V, 'improved', 'dim89-96-rs-axis-code-repack'), ['verify.py'], 0.5, True),
    ('dim94-96-post-rs-partial-fibres: post-RS partial-fibre repack', os.path.join(V, 'improved', 'dim94-96-post-rs-partial-fibres'), ['verify.py'], 0.5, True),
    ('dim96-joint-dodecad-fibres: joint dodecad axis and sign append', os.path.join(V, 'improved', 'dim96-joint-dodecad-fibres'), ['verify.py'], 0.5, True),
    ('dim96-adapted-dodecad-fibres: adapted dodecad sign kernels', os.path.join(V, 'improved', 'dim96-adapted-dodecad-fibres'), ['verify.py'], 0.5, True),
    ('dim96-mixed-tetrad-axis-sign-fibres: mixed-tetrad axis and sign fibres', os.path.join(V, 'improved', 'dim96-mixed-tetrad-axis-sign-fibres'), ['verify.py'], 0.5, True),
    ('dim96-mixed-tetrad-row-alphabet-repack: mixed-tetrad row-alphabet repack', os.path.join(V, 'improved', 'dim96-mixed-tetrad-row-alphabet-repack'), ['verify.py'], 0.5, True),
    ('dim94-95-adapted-dodecad-fibres: adapted dodecad sign fibres in 94–95D', os.path.join(V, 'improved', 'dim94-95-adapted-dodecad-fibres'), ['verify.py'], 0.5, True),
    ('dim94-95-coordinate-aligned-dodecad-fibres: coordinate-aligned dodecad fibres in 94–95D', os.path.join(V, 'improved', 'dim94-95-coordinate-aligned-dodecad-fibres'), ['verify.py'], 0.5, True),
    ('dim94-95-mixed-tetrad-axis-sign-fibres: mixed-tetrad axis and sign fibres in 94–95D', os.path.join(V, 'improved', 'dim94-95-mixed-tetrad-axis-sign-fibres'), ['verify.py'], 0.5, True),
    ('dim91-93-complementary-parity-steiner-append: complementary parity Steiner append in 91–93D', os.path.join(V, 'improved', 'dim91-93-complementary-parity-steiner-append'), ['verify.py'], 0.5, True),
    ('dim91-92-anisotropic-three-row: anisotropic three-row append', os.path.join(V, 'improved', 'dim91-92-anisotropic-three-row'), ['verify.py'], 0.5, True),
    ('dim91-93-nonsteiner-triality-append: non-Steiner triality append in 91–93D', os.path.join(V, 'improved', 'dim91-93-nonsteiner-triality-append'), ['verify.py'], 0.5, True),
    ('dim62-partial-nonary-refill: exact partial signs and old blockers', os.path.join(V, 'improved', 'dim62-partial-nonary-refill'), ['verify.py'], 90.0, True),
    ('dim71-gamma72-single-block-refill: exact replacement in mixed shell', os.path.join(V, 'improved', 'dim71-gamma72-single-block-refill'), ['verify.py'], 90.0, True),
    ('dim77-84-gamma72-half-root-shells: exact half-root and D4 extension shells', os.path.join(V, 'improved', 'dim77-84-gamma72-half-root-shells'), ['verify.py'], 90.0, True),
    ('dim73-82-gamma72-depth6-lattice: explicit lattice shell and exact theta', os.path.join(V, 'improved', 'dim73-82-gamma72-depth6-lattice'), ['verify.py'], 30.0, True),
    ('dim93-z8-split-d5-heads: 46 full Z8 fibres and roots', os.path.join(V, 'improved', 'dim93-z8-split-d5-heads'), ['verify.py'], 0.5, True),
    ('dim93-anisotropic-three-row-transfer: anisotropic three-row transfer', os.path.join(V, 'improved', 'dim93-anisotropic-three-row-transfer'), ['verify.py'], 0.5, True),
    ('dim93-z8-long-radius-shell: exact long-head coset shell', os.path.join(V, 'improved', 'dim93-z8-long-radius-shell'), ['verify.py'], 4.0, True),
    ('dim94-96-hexary-parity-packing: Complementary parity six-row packings', os.path.join(V, 'improved', 'dim94-96-hexary-parity-packing'), ['verify.py'], 6.0, True),
    ('dim65-dg-dense-owners: Delsarte–Goethals dense owners', os.path.join(V, 'improved', 'dim65-dg-dense-owners'), ['verify.py'], 7.0, True),
    ('dim66-tail-signed-nine-refill: Signed tail-support Netto exchange', os.path.join(V, 'improved', 'dim66-tail-signed-nine-refill'), ['verify.py'], 75.0, True),
    ('dim64-65-partial-nonary-signs: exact signed phase comparison', os.path.join(V, 'improved', 'dim64-65-partial-nonary-signs'), ['verify.py'], 40.0, True),
    ('dim67-signed-nine-refill: exact signed Netto exchange', os.path.join(V, 'improved', 'dim67-signed-nine-refill'), ['verify.py'], 85.0, True),
    ('dim70-gamma72-a2-fibers: A2 normal fibers', os.path.join(V, 'improved', 'dim70-gamma72-a2-fibers'), ['verify.py'], 120.0, True),
    ('dim70-gamma72-alternate-a2-normals: alternate A2 normal embedding', os.path.join(V, 'improved', 'dim70-gamma72-alternate-a2-normals'), ['verify.py'], 120.0, True),
    ('dim70-gamma72-mixed-a2-normals: mixed A2 normals', os.path.join(V, 'improved', 'dim70-gamma72-mixed-a2-normals'), ['verify.py'], 30.0, True),
    ('dim77-85-delta-marginal: three-marginal shell certificate', os.path.join(V, 'improved', 'dim77-85-delta-marginal'), ['verify.py'], 35.0, True),
    ('dim74-85-gamma72-harmonic-latitudes: harmonic-theta latitude certificate', os.path.join(V, 'improved', 'dim74-85-gamma72-harmonic-latitudes'), ['verify.py'], 35.0, True),
    ('dim74-85-gamma72-rooted-exchange: exact rooted profile exchange', os.path.join(V, 'improved', 'dim74-85-gamma72-rooted-exchange'), ['verify.py'], 180.0, True),
    ('dim74-85-gamma72-fine-recurrence: finer exact rooted recurrence', os.path.join(V, 'improved', 'dim74-85-gamma72-fine-recurrence'), ['verify.py'], 180.0, True),
    ('dim76-85-mixed-shape-norm10: Shaped Gamma72 norm-ten latitudes', os.path.join(V, 'improved', 'dim76-85-mixed-shape-norm10'), ['verify.py'], 35.0, True),
    ('dim86-87-90-rotated-plane-trades: rotated plane trades', os.path.join(V, 'improved', 'dim86-87-90-rotated-plane-trades'), ['verify.py'], 0.5, True),
    ('dim86-87-remarked-square: Re-marked axial Pless and Steiner squares', os.path.join(V, 'improved', 'dim86-87-remarked-square'), ['verify.py'], 10.0, True),
    ('dim75-76-oriented-norm10-latitudes: Oriented polyhedral norm-ten latitude', os.path.join(V, 'improved', 'dim75-76-oriented-norm10-latitudes'), ['verify.py'], 12.0, True),
    ('dim88-axial-pless: shortened ternary sections and square design', os.path.join(V, 'improved', 'dim88-axial-pless'), ['verify.py'], 8.0, True),
    ('dim86-87-axial-pless: marked chord section and axial Pless layers', os.path.join(V, 'improved', 'dim86-87-axial-pless'), ['verify.py'], 8.0, True),
    ('dim86-87-ternary-chord-sections: QR48 chord sections, Pless phases and E8 poles', os.path.join(V, 'improved', 'dim86-87-ternary-chord-sections'), ['verify.py'], 4.0, True),
    ('dim91-93-triality-matching-transfer: triality and matching-row transfer', os.path.join(V, 'improved', 'dim91-93-triality-matching-transfer'), ['verify.py'], 0.5, True),
    ('dim91-93-flat-parity-extensions: flat six-/seven-row parity layers', os.path.join(V, 'improved', 'dim91-93-flat-parity-extensions'), ['verify.py'], 4.0, True),
    ('dim94-96-bch-flat-phase: BCH flat syndrome gluing', os.path.join(V, 'improved', 'dim94-96-bch-flat-phase'), ['verify.py'], 4.0, True),
    ('dim94-96-bch-paired-group-append: paired-group BCH append', os.path.join(V, 'improved', 'dim94-96-bch-paired-group-append'), ['verify.py'], 1.0, True),
    ('dim35-joint-star-root: exact joint signed-star and root repacking', os.path.join(V, 'improved', 'dim35-joint-star-root'), ['verify.py'], 1.0, True),
    ('dim35-octad-switches: exact signed layers and support switches', os.path.join(V, 'improved', 'dim35-octad-switches'), ['verify.py'], 1.0, True),
    ('dim35-octad-switches: independent signed-coordinate replay', os.path.join(V, 'improved', 'dim35-octad-switches'), ['audit.py'], 1.0, True),
    ('dim35-shared-root-heads: exact signed-root trade', os.path.join(V, 'improved', 'dim35-shared-root-heads'), ['verify.py'], 1.0, True),
    ('dim35-dense-pair-splits: exact joint dense and signed-sparse exchange', os.path.join(V, 'improved', 'dim35-dense-pair-splits'), ['verify.py'], 1.0, True),
    ('29D Takhanov auxiliary exchange and complete geometry', os.path.join(V, 'improved', 'dim29-takhanov-auxiliary-exchange'), ['verify.py'], 1.0, True),
    ('dim28-31-quaternary-frames: exact Golay reconstruction and all pairs', os.path.join(V, 'improved', 'dim28-31-quaternary-frames'), ['verify.py'], 0.6, True),
    ('dim29-30-frame-exchanges: complete exact geometry and integer steps', os.path.join(V, 'improved', 'dim29-30-frame-exchanges'), ['verify.py'], 1.8, True),
    ('dim31-mixed-heads: full pair verification', os.path.join(V, 'improved', 'dim31-mixed-heads'), ['verify.py'], 1.0, True),
    ('29D–31D antipodal recombinations: complete exact geometry', os.path.join(V, 'improved', 'dim29-31-antipodal-recombination'), ['verify.py'], 15.0, True),
    ('30D row midpoint packing and complete geometry', os.path.join(V, 'improved', 'dim30-row-midpoint-packing'), ['verify.py'], 1.0, True),
    ('30D reflected certificate unions and complete geometry', os.path.join(V, 'improved', 'dim30-reflected-certificate-unions'), ['verify.py'], 1.0, True),
    ('30D contact-sum exchange and complete geometry', os.path.join(V, 'improved', 'dim30-contact-sum-exchanges'), ['verify.py'], 1.0, True),
    ('28D Takhanov root exchange: complete exact geometry', os.path.join(V, 'improved', 'dim28-takhanov-root-exchange'), ['verify.py'], 1.0, True),
    ('28D Takhanov root exchange: semantic rejection controls', os.path.join(V, 'improved', 'dim28-takhanov-root-exchange'), ['negative_controls.py'], 0.2, True),
    ('30D and 31D joint midpoint exchanges: complete exact geometry', os.path.join(V, 'improved', 'dim30-31-midpoint-exchanges'), ['verify.py'], 2.0, True),
    ('88-89D punctured Z8 fibers',os.path.join(V,'improved','dim88-89-z8-prefix-anticode'),['verify.py'],2.0,True),
    ('87–89D nonlinear phase unions',os.path.join(V,'improved','dim87-89-hexagonal-phase-unions'),['verify.py'],2.0,True),
    ('79-86D norm-ten triangle layers',os.path.join(V,'improved','dim79-86-norm10-triangle-layers'),['verify.py'],180.0,True),
    ('70D D4 planar heads',os.path.join(V,'improved','dim70-gamma72-d4-planar-heads'),['verify.py'],180.0,True),
    ('92D four-row partition heads',os.path.join(V,'improved','dim92-four-row-partition-heads'),['verify.py'],2.0,True),
    ('92D two-alphabet fibers',os.path.join(V,'improved','dim92-two-alphabet-fibers'),['verify.py'],2.0,True),
    ('94–95D E6 and E7 head exchanges',os.path.join(V,'improved','dim94-95-e6-e7-head-exchange'),['verify.py'],2.0,True),
    ('93–96D E7 and RS/root augmentation',os.path.join(V,'improved','dim93-96-e7-rs-root-augmentation'),['verify.py'],2.0,True),
    ('93–96D three crosspolytope alphabets',os.path.join(V,'improved','dim93-96-three-crosspolytope-alphabets'),['verify.py'],2.0,True),
    ('91–92D direct latitude layers',os.path.join(V,'improved','dim91-92-direct-latitude-layers'),['verify.py'],2.0,True),
    ('90–92D nonlinear hexagonal phase layer',os.path.join(V,'improved','dim90-92-hexagonal-phase-layers'),['verify.py'],2.0,True),
    ('71D and87–91D lattice/code continuation', os.path.join(V, 'improved', 'dim68-91-lattice-code-continuation'), ['verify.py'], 5.0, True),
    ('30D certificate unions: complete exact geometry and integer exchange',
     os.path.join(V, 'improved', 'dim30-certificate-unions'), ['verify.py'], 3.0, True),
    ('30D certificate unions: semantic rejection controls',
     os.path.join(V, 'improved', 'dim30-certificate-unions'), ['negative_controls.py'], 0.5, True),
    ('26D/27D radical-orbit and E8 frame exchanges: complete exact geometry',
     os.path.join(V, 'improved', 'dim26-27-radical-orbits'), ['verify.py'], 3.0, True),
    ('26D/27D radical-orbit and E8 frame exchanges: semantic rejection controls',
     os.path.join(V, 'improved', 'dim26-27-radical-orbits'), ['negative_controls.py'], 0.5, True),
    ('29D/30D native design negative_controls.py', os.path.join(V, 'improved', 'dim29-30-native-partial-design'), ['negative_controls.py'], 3.0, True),
    ('29D/30D native design independent29/audit.py', os.path.join(V, 'improved', 'dim29-30-native-partial-design'), ['independent29/audit.py'], 3.0, True),
    ('29D/30D native design independent30/audit.py', os.path.join(V, 'improved', 'dim29-30-native-partial-design'), ['independent30/audit.py'], 3.0, True),
    ('29D/30D native partial designs: recipes, exact exchanges and complete geometry',
     os.path.join(V, 'improved', 'dim29-30-native-partial-design'), ['verify.py'], 5.0, True),
    ('dim61-62-66-affine-reconstruction: verify.py', os.path.join(V, 'improved', 'dim61-62-66-affine-reconstruction'), ['verify.py'], 3.0, True),
    ('dim61-62-66-affine-reconstruction: verify.py --independent', os.path.join(V, 'improved', 'dim61-62-66-affine-reconstruction'), ['verify.py', '--independent'], 3.0, True),
    ('dim63-65-affine-reconstruction: verify.py', os.path.join(V, 'improved', 'dim63-65-affine-reconstruction'), ['verify.py'], 3.0, True),
    ('dim63-65-affine-reconstruction: section63.py', os.path.join(V, 'improved', 'dim63-65-affine-reconstruction'), ['section63.py'], 3.0, True),
    ('dim63-65-affine-reconstruction: audit/audit.py', os.path.join(V, 'improved', 'dim63-65-affine-reconstruction'), ['audit/audit.py'], 3.0, True),
    ('dim63-65-affine-reconstruction: audit/section_audit.py', os.path.join(V, 'improved', 'dim63-65-affine-reconstruction'), ['audit/section_audit.py'], 3.0, True),
    ('31D annealed design: complete exact geometry and integer exchange',
     os.path.join(V, 'improved', 'dim31-annealed-design'), ['verify.py'], 3.0, True),
    ('31D joint design: complete exact geometry and independent integer exchange',
     os.path.join(V, 'improved', 'dim31-joint-design'), ['verify.py'], 3.0, True),
    ('30D Leech-Sloane section: complete exact geometry and independent integer reconstruction',
     os.path.join(V, 'improved', 'dim30-leech-sloane-section'), ['verify.py'], 2.0, True),
    ('31D Leech-Sloane module: complete exact geometry and independent integer reconstruction',
     os.path.join(V, 'improved', 'dim31-leech-sloane-module'), ['verify.py'], 2.0, True),
    ('30D Barnes-Wall module: complete exact geometry and independent integer reconstruction',
     os.path.join(V, 'improved', 'dim30-bw14-module'), ['verify.py'], 2.0, True),
    ('36-37D orbit exchange: fresh exact geometric replay',
     os.path.join(V, 'improved', 'dim36-37-orbit-exchange'), ['verify.py'], 1.0, True),
    ('36-37D orbit exchange: rejection controls',
     os.path.join(V, 'improved', 'dim36-37-orbit-exchange'), ['rejection_controls.py'], 0.3, True),
    ('61-67D compatible sign families: fresh exact code and layer replay',
     os.path.join(V, 'improved', 'dim61-67-compatible-sign-families'), ['verify.py'], 1.0, True),
    ('61-67D compatible sign families: rejection controls',
     os.path.join(V, 'improved', 'dim61-67-compatible-sign-families'), ['rejection_controls.py'], 0.6, True),
    ('68-69D extended Gamma72 moments: exact profiles, duals and geometry',
     os.path.join(V, 'improved', 'dim68-69-gamma72-extended-moments'), ['verify.py', '--enumerate'], 0.3, True),
    ('68-69D extended Gamma72 moments: independent exact proof',
     os.path.join(V, 'improved', 'dim68-69-gamma72-extended-moments'), ['verify_independent.py'], 0.5, True),
    ('68-69D extended Gamma72 moments: rejection controls',
     os.path.join(V, 'improved', 'dim68-69-gamma72-extended-moments'), ['rejection_controls.py'], 0.1, True),
    ('49D joint signed P48 exchange', os.path.join(V, 'improved', 'dim49-joint-signed-exchange'), ['final.py'], 12.0, False),
    ('54–60D complementary P48 tails', os.path.join(V, 'improved', 'dim54-60-p48-tail-antipodes'), ['verify.py'], 12.0, False),
    ('50–59D transported signed P48 trades', os.path.join(V, 'improved', 'dim50-59-p48-joint-transport'), ['verify.py'], 12.0, False),
    ('50–60D global P48 owner refill', os.path.join(V, 'improved', 'dim50-60-p48-global-owner-refill'), ['verify.py'], 120.0, False),
    ('60D matched norm-12 layer', os.path.join(V, 'improved', 'dim60-p48-n12-blockers'), ['audit_angles.py'], 60.0, False),
    ('60D common-class frame and signed tail', os.path.join(V, 'improved', 'dim60-p48-frame48-tail'), ['verify.py'], 150.0, False),
    ('62–67D cubic RM(2,6) cosets', os.path.join(V, 'improved', 'dim62-67-rm2-cubic-cosets'), ['verify.py'], 90.0, False),
    ('62–67D cubic self-sparse layers', os.path.join(V, 'improved', 'dim62-67-rm2-selfsparse'), ['verify.py'], 150.0, False),
    ('59D weighted Pless cube', os.path.join(V, 'improved', 'dim59-p48-frame-cube'), ['verify.py'], 120.0, False),
    ('59D antipodal pure-tail refill', os.path.join(V, 'improved', 'dim59-p48-pure94'), ['verify.py'], 95.0, False),
    ('Signed pure-tail trade', os.path.join(V, 'improved', 'dim59-p48-signed101'), ['verify.py'], 850.0, False),
    ('63–66D internal tags and BCH polar cells', os.path.join(V, 'improved', 'dim63-66-internal-tags-bch'), ['verify.py'], 95.0, False),
    ('77–84D half-root rephasing and appends', os.path.join(V, 'improved', 'dim77-84-gamma72-half-root-rephased'), ['verify.py'], 155.0, False),
    ('79–84D rational half-root shell extensions', os.path.join(V, 'improved', 'dim79-84-gamma72-half-root-appends'), ['verify.py'], 150.0, False),
    ('65–68D complete hyperplane atlas', os.path.join(V, 'improved', 'dim65-68-complete-hyperplane-atlas'), ['verify.py'], 160.0, False),
    ('36D Coxeter–Todd pocket trades', os.path.join(V, 'improved', 'dim36-ct-pocket-trade'), ['verify.py'], 220.0, False),
    ('65D optimal quadruple layer', os.path.join(V, 'improved', 'dim65-optimal-quadruple-layer'), ['verify.py'], 400.0, False),
    ('80D clipped Γ72–E8 fibres', os.path.join(V, 'improved', 'dim80-gamma72-partial-fibres'), ['verify.py'], 300.0, False),
    ('81–82D clipped Γ72–E8 sidecars', os.path.join(V, 'improved', 'dim81-82-gamma72-clipped-sidecars'), ['verify.py'], 400.0, False),
    ('82–84D full Γ72–E8 sidecar', os.path.join(V, 'improved', 'dim82-84-gamma72-full-sidecar'), ['verify.py'], 430.0, False),
    ('36D joint Coxeter–Todd trine relocation', os.path.join(V, 'improved', 'dim36-ct-joint-relocation'), ['verify.py'], 250.0, False),
    ('36D Coxeter–Todd multicell fibre reassignment', os.path.join(V, 'improved', 'dim36-ct-multicell-fibres'), ['verify.py'], 450.0, False),
    ('36D Coxeter–Todd whole-cell reallocation', os.path.join(V, 'improved', 'dim36-ct-whole-cell-response'), ['verify.py'], 380.0, False),
    ('62–63D single-mark signed shells', os.path.join(V, 'improved', 'dim62-single-mark-square'), ['verify.py'], 420.0, False),
    ('81–85D APN multipartite Γ72–D fibres', os.path.join(V, 'improved', 'dim81-85-gamma72-apn-multipartite'), ['verify.py'], 430.0, False),
    ('62–63D simultaneous support rephasing', os.path.join(V, 'improved', 'dim62-63-guarded-rephase'), ['verify.py'], 450.0, False),
    ('77–80D complete coupled Γ72 tails', os.path.join(V, 'improved', 'dim77-80-gamma72-apn-coupled-tails'), ['verify.py'], 505.0, False),
    ('81–85D complete D-type Γ72 fibres', os.path.join(V, 'improved', 'dim81-85-gamma72-apn-complete-dm'), ['verify.py'], 490.0, False),
    ('Antipodal support codes as Γ72 tails', os.path.join(V, 'improved', 'dim81-84-antipodal-tail-codes'), ['verify.py'], 850.0, False),
    ('Signed packets and additional norm-four tails', os.path.join(V, 'improved', 'dim84-85-gamma72-norm4-tail-weave'), ['verify.py'], 950.0, False),
    ('Shared phases and horizontal triple components', os.path.join(V, 'improved', 'dim84-85-all-profiles-append'), ['verify.py'], 850.0, False),
    ('Transferred Reed–Muller sign banks', os.path.join(V, 'improved', 'dim60-61-rm80-guard-transfer'), ['verify.py'], 650.0, False),
    ('60D affine-cube D4 fold', os.path.join(V, 'improved', 'dim60-d4-affine-cube-fold'), ['verify.py'], 0.1, True),
    ('60D affine-translate sign banks', os.path.join(V, 'improved', 'dim60-affine-translate-banks'), ['verify.py'], 0.2, True),
    ('60D joint parity sign banks', os.path.join(V, 'improved', 'dim60-joint-parity-banks'), ['verify.py'], 0.2, True),
    ('Delsarte–Goethals spikes on transferred banks', os.path.join(V, 'improved', 'dim60-61-dg-spike-banks'), ['verify.py'], 650.0, False),
    ('61D joint Hamming-bank transfer', os.path.join(V, 'improved', 'dim61-joint-hamming-transfer'), ['verify.py'], 0.2, True),
    ('Independent signed Γ72 norm-4+8 packets', os.path.join(V, 'improved', 'dim85-gamma72-signed-apron'), ['verify.py'], 950.0, False),
    ('Zinoviev–Ericson tail with all profiles', os.path.join(V, 'improved', 'dim85-gamma72-ze99-tail'), ['verify.py'], 650.0, False),
    ('Split-amplitude Delsarte–Goethals donors', os.path.join(V, 'improved', 'dim64-65-dg-split-amplitudes'), ['verify.py'], 650.0, False),
    ('Split-amplitude donors with retained hyperplanes', os.path.join(V, 'improved', 'dim65-68-dg-retained-atlas'), ['verify.py'], 650.0, False),
    ('Complete antipodal 510- and 604-point tails', os.path.join(V, 'improved', 'dim82-83-gamma72-antipodal-tails'), ['verify.py'], 850.0, False),
    ('Larger signed norm-4+8 packets', os.path.join(V, 'improved', 'dim82-83-gamma72-signed-apron'), ['verify.py'], 950.0, False),
    ('Independent signed Γ72 packets', os.path.join(V, 'improved', 'dim82-83-gamma72-signed-packets'), ['verify.py'], 850.0, False),
    ('Three-site donors with a 46-hyperplane atlas', os.path.join(V, 'improved', 'dim65-68-dg-diagonal-triples'), ['verify.py'], 850.0, False),
    ('68D outer sparse sign banks and pointwise refill', os.path.join(V, 'improved', 'dim68-outer-signed-banks'), ['verify.py'], 4.0, True),
    ('Expanded 67D and 68D hyperplane palettes and sparse sign recovery', os.path.join(V, 'improved', 'dim67-68-expanded-hyperplane-palette'), ['verify.py'], 4.0, True),
    ('36D Coxeter–Todd rotation exchange', os.path.join(V, 'improved', 'dim36-ct-rotation-exchange'), ['verify.py'], 4.0, True),
    ('38D coupled octad and star continuation', os.path.join(V, 'improved', 'dim38-joint-sparse-continuation'), ['verify.py'], 4.0, True),
    ('Rephased sparse banks and off-axis DG donors', os.path.join(V, 'improved', 'dim66-68-dg-rephased-banks'), ['verify.py'], 950.0, False),
    ('Delsarte–Goethals donors on D4 tail roots', os.path.join(V, 'improved', 'dim66-68-dg-d4-tail-donors'), ['verify.py'], 850.0, False),
    ('Three-site Delsarte–Goethals donors', os.path.join(V, 'improved', 'dim65-dg-three-site-donors'), ['verify.py'], 650.0, False),
    ('Larger ternary QR–Pless phases', os.path.join(V, 'improved', 'dim86-90-qr-pless-phase7906'), ['verify.py'], 650.0, False),
    ('Three Delsarte–Goethals spike prefixes', os.path.join(V, 'improved', 'dim62-dg-three-prefixes'), ['verify.py'], 650.0, False),
    ('Delsarte–Goethals spike banks', os.path.join(V, 'improved', 'dim62-63-dg-spike-banks'), ['verify.py'], 650.0, False),
    ('Orthogonal two-mark heads', os.path.join(V, 'improved', 'dim62-two-mark-diagonals'), ['verify.py'], 550.0, False),
    ('Shared-phase Γ72 contact refill', os.path.join(V, 'improved', 'dim85-shared-phase-refill'), ['verify.py'], 850.0, False),
    ('60–61D simultaneous sparse parity', os.path.join(V, 'improved', 'dim60-61-rm80-puncture'), ['verify_extra.py'], 500.0, False),
    ('60–61D punctured Reed–Muller signs', os.path.join(V, 'improved', 'dim60-61-rm80-puncture'), ['verify.py'], 450.0, False),
    ('60–61D independent parity audit', os.path.join(V, 'improved', 'dim60-61-rm80-puncture'), ['verify_independent.py'], 450.0, False),
    ('Coxeter–Todd cell perturbations and recovery', os.path.join(V, 'improved', 'dim36-ct-neutral-reheat'), ['verify.py'], 850.0, False),
    ('Barnes–Wall-type equality-section tails', os.path.join(V, 'improved', 'dim82-85-bw16-tail-sections'), ['verify.py'], 850.0, False),
    ('77–80D coupled horizontal profiles', os.path.join(V, 'improved', 'dim81-85-gamma72-half-sign'), ['verify77.py'], 850.0, False),
    ('81–85D half-sign tails and coupled profiles', os.path.join(V, 'improved', 'dim81-85-gamma72-half-sign'), ['verify.py'], 850.0, False),
    ('81–85D squared-norm-four and pure tail additions', os.path.join(V, 'improved', 'dim81-85-gamma72-norm4-layer'), ['verify.py'], 510.0, False),
    ('77–79D clipped Γ72 tail fibres', os.path.join(V, 'improved', 'dim77-79-gamma72-clipped-fibres'), ['verify.py'], 400.0, False),
    ('65–66D grouped four-site designs', os.path.join(V, 'improved', 'dim65-66-grouped-four-site-designs'), ['verify.py'], 380.0, False),
    ('66–68D nested affine face trades', os.path.join(V, 'improved', 'dim66-68-nested-affine-face-trades'), ['verify.py'], 180.0, False),
    ('36D shared-blocker trine fibres', os.path.join(V, 'improved', 'dim36-ct-double-trine'), ['verify.py'], 160.0, False),
    ('77–79D seven-chart Γ72 fibres', os.path.join(V, 'improved', 'dim77-79-gamma72-seven-charts'), ['verify.py'], 160.0, False),
    ('63–68D signed shelves and affine hyperplane heads', os.path.join(V, 'improved', 'dim63-68-affine-hyperplane-heads'), ['verify.py'], 160.0, False),
    ('63–67D shared-parity sparse supports', os.path.join(V, 'improved', 'dim63-67-signed-overlap'), ['verify.py'], 95.0, False),
    ('66–67D axial weight-12 additions', os.path.join(V, 'improved', 'dim66-67-rm2-axial-weight12'), ['verify.py'], 95.0, False),
    ('65D alternating-checksum polar shelves', os.path.join(V, 'improved', 'dim65-rm2-polar-lift'), ['verify.py'], 95.0, False),
    ('49-60D signed P48 refill: complete finite family verification',
     os.path.join(V, 'improved', 'dim49-60-p48-signed-refill'), ['verify.py'], 6.0, True),
    ('69D head compression: two exact proofs and rejection controls',
     os.path.join(V, 'improved', 'dim69-gamma72-head-compression'), ['rejection_controls.py'], 0.2, True),
    ("dims28,29: November sextet unions, complete exact geometry and direct integer changes",
     os.path.join(V, "improved", "dim28-29-november-sextets"), ["verify.py"], 4.0, True),
    ("60D antipodal840: exact tail, poles and 420 disjoint P48 classes",
     os.path.join(V, 'improved', 'dim60-antipodal840-lift'), ['verify.py'], 2.0, True),
    ("54-59D joint P48 class coverage",
     os.path.join(V, 'improved', 'dim54-59-p48-coverage'), ['verify.py'], 2.0, True),
    ("audit: all 70 claims, mutual and external consistency",
     HERE, ['audit.py'], 0.5, True),
    ("common: extremal theta series and one-point distributions",
     os.path.join(HERE, 'common'), ['theta.py'], 0.1, True),
    ("common: the EXACT vertex, against three COUNTED Leech cross-sections",
     os.path.join(HERE, 'common'), ['exact_vertex.py'], 0.2, True),
    ("common: the k-point LP, validated on the Leech and P_48",
     os.path.join(HERE, 'common'), ['kpoint_lp.py'], 0.2, True),
    ("common: ADVERSARIAL -- every known truth inside its own LP bracket",
     os.path.join(HERE, 'common'), ['validate_lp.py'], 3.5, True),
    ("common: the cap construction's algebra and count, exactly",
     os.path.join(HERE, 'common'), ['capalgebra.py'], 0.1, True),

    # The paper ships in this repository, at paper/, so these three run for everybody.  They
    # were skipped in every clone until 2026-08-30, because the paper was kept outside on the
    # grounds that it cites the repository -- which is true and was not a reason to withhold
    # the 900-odd checks that tie the manuscript to the computations.  They still SKIP, rather
    # than fail, in a checkout that has no paper: verified by running this file from a copy of
    # the package with paper/ removed.
    ("paper: every figure in kissing46.tex, recomputed",
     PAPER, ['factcheck.py'], 0.1, True),
    ("paper: no figure in kissing46.tex is unsupported by the repository",
     PAPER, ['unsupported.py'], 0.1, True),
    ("paper: every formula in kissing46.tex, re-derived",
     PAPER, ['formulas.py'], 0.2, True),

    ("dim 25: the 197579-point lens-head configuration, exactly",
     os.path.join(V, 'improved', 'dim25-lens-heads'), ['verify.py'], 4.0, True),
    ("dim 18: the 8358-point bent-coset hexagon over the odd Barnes-Wall lattice, exactly",
     os.path.join(V, 'improved', 'dim18-bent-hexagon'), ['verify18.py'], 0.5, True),
    ("dim 25: the same, as an independent floating-point net over all 197579 points",
     os.path.join(V, 'improved', 'dim25-lens-heads'), ['fullcheck.py'], 2.0, True),
    ("dim 26: the 199806-point two-LAYER configuration, exactly",
     os.path.join(V, 'improved', 'dim26-27-iota-triangles'), ['verify26.py'], 1.0, True),
    ("dim 27: the 201557-point two-LAYER configuration, exactly",
     os.path.join(V, 'improved', 'dim26-27-iota-triangles'), ['verify27.py'], 2.0, True),
    ("dim 28: the 204896-point configuration with the norm-8 frame layer, exactly",
     os.path.join(V, 'improved', 'dim28-norm8-frame-layer'), ['verify28.py'], 1.0, True),
    ("dim 28: the direction weight and the axis are at their ceilings, exhaustively",
     os.path.join(V, 'improved', 'dim28-norm8-frame-layer'), ['ceilings.py'], 0.3, True),
    ("dim 29: the 209968-point configuration with the norm-8 frame layer, exactly",
     os.path.join(V, 'improved', 'dim29-30-frame-layer'), ['verify.py', '29'], 4.5, True),
    ("dim 30: the 221012-point configuration with the norm-8 frame layer, exactly",
     os.path.join(V, 'improved', 'dim29-30-frame-layer'), ['verify.py', '30'], 4.5, True),
    ("dims 29, 30: the direction weight and the axis are at their ceilings, exhaustively",
     os.path.join(V, 'improved', 'dim29-30-frame-layer'), ['ceilings.py', '29'], 0.3, True),
    ("dim 30 again: the same report at k = 6",
     os.path.join(V, 'improved', 'dim29-30-frame-layer'), ['ceilings.py', '30'], 0.3, True),
    ("dim 31: the 238662-point configuration with the norm-8 frame layer, exactly",
     os.path.join(V, 'improved', 'dim31-frame-layer'), ['verify.py', '31'], 7.0, True),
    ("dim 31: the direction weight and the axis are at their ceilings, exhaustively",
     os.path.join(V, 'improved', 'dim31-frame-layer'), ['ceilings.py', '31'], 0.5, True),
    ("superseded 27: the 200540-point triple-partition configuration, from its coordinate file",
     os.path.join(V, 'superseded', 'dim27-triple-partition'),
     ['scripts/verify_configuration.py'], 0.2, True),
    ("dim 38: the Leech cap construction at codimension 14",
     os.path.join(V, 'improved', 'dim38-leech-large-codimension'),
     ['scripts/verify.py'], 0.2, True),
    ("dim 38: the axis rotation RE-DERIVED, descent then Cayley (a search: slow)",
     os.path.join(V, 'improved', 'dim38-leech-large-codimension'),
     ['scripts/axis_rotation.py'], 4.0, False),
    ("dims 38, 39: the Edel-Rains-Sloane chain and its codes",
     os.path.join(V, 'improved', 'dim39-ers-constant-weight'),
     ['scripts/verify.py'], 0.2, True),
    ("coxeter-todd: dims 36, 37, exact phase orbits and two latitude layers",
     os.path.join(V, 'improved', 'dim36-37-coxeter-todd'), ['verify.py'], 3.0, True),
    ("p48-heads: dims 41-46, partial 43D and coordinated 45D, inherited populations",
     os.path.join(V, 'improved', 'dim41-46-p48-heads'), ['verify.py'], 3.0, True),
    ("p48-heads: older 41/42/44 population certificate, fresh replay in a temporary copy",
     os.path.join(V, 'improved', 'dim41-46-p48-heads'),
     ['verify.py', '--replay-populations'], 20.0, False),
    ("p48-heads: recovered 43D seed, fresh populations and exact angles (2878155 points)",
     os.path.join(V, 'improved', 'dim41-46-p48-heads'),
     ['certify43.py'], 20.0, False),
    ("dims 46, 47: cross-sections of P_48, recovered not claimed",
     os.path.join(V, 'recovered', 'dim46-47-p48-cross-sections'), ['derive.py'], 0.1, True),
    ("october-p48: historical and refilled classes, all isometries and disjointness",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['verify_october.py'], 1.0, True),
    ("Z8 Golay: dimensions 88-96, two exact compressed-construction proofs",
     os.path.join(V, 'improved', 'dim88-96-z8-golay'), ['verify.py'], 5.0, True),
    ("october-codes: compression, support layers and central sections",
     os.path.join(V, 'improved', 'dim61-68-95-96-code-layers'), ['verify.py'], 5.0, True),
    ("dims 26-31: residual completions, full independent exact replay",
     os.path.join(V, 'improved', 'dim26-31-residual-completions'), ['verify.py'], 30.0, True),
    ("dim31: latitude-contact exchange, two complete exact coordinate proofs",
     os.path.join(V, 'improved', 'dim31-latitude-contact-exchange'), ['verify.py'], 4.0, True),
    ("dims 27,31: algebraic completion, full geometry and direct integer checks",
     os.path.join(V, 'improved', 'dim27-31-algebraic-completion'), ['verify.py'], 3.0, True),
    ("dims 27-31: joint refills, complete exact geometry and direct integer checks",
     os.path.join(V, 'improved', 'dim27-31-joint-refills'), ['verify.py'], 3.0, True),
    ("dims 26, 28, 29, 30: asymmetric exchanges, complete exact replay",
     os.path.join(V, 'improved', 'dim26-30-asymmetric-exchanges'), ['verify.py'], 10.0, True),
    ("dim27: quadratic normal module, complete independent all-pairs replay",
     os.path.join(V, 'improved', 'dim27-quadratic-normal-module'), ['verify.py'], 5.0, True),
    ("dim31: normal-module exchange, complete independent all-pairs replay",
     os.path.join(V, 'improved', 'dim31-normal-module-exchange'), ['verify.py'], 5.0, True),
    ("dims 26, 27: shared midpoint replacements, exact independent replay",
     os.path.join(V, 'improved', 'dim26-27-midpoint-replacements'), ['verify.py'], 1.0, True),
    ('dims 32-35: signed layers and coordinated heads, two independent exact proofs',
     os.path.join(V, 'improved', 'dim32-35-signed-layers'), ['verify.py'], 1.0, True),
    ('dim25-point-split: independent exact proof', os.path.join(V, 'improved', 'dim25-point-split'), ['verify.py'], 1.0, True),
    ('dim25-point-split: arithmetic and corruption controls', os.path.join(V, 'improved', 'dim25-point-split'), ['self_test.py'], 1.0, True),
    ('dim25-critical-cluster: independent exact proof', os.path.join(V, 'improved', 'dim25-critical-cluster'), ['verify.py'], 1.0, True),
    ('dim25-critical-cluster: arithmetic and corruption controls', os.path.join(V, 'improved', 'dim25-critical-cluster'), ['self_test.py'], 1.0, True),
    ('dim25-collective-deformation: independent exact replay', os.path.join(V, 'improved', 'dim25-collective-deformation'), ['verify.py'], 1.0, True),
    ('dim31-dual-centres: independent exact replay', os.path.join(V, 'improved', 'dim31-dual-centres'), ['verify.py'], 5.0, True),
    ('dim38-triangle-hamming: exact layer and interactions', os.path.join(V, 'improved', 'dim38-triangle-hamming'), ['verify.py'], 1.0, True),
    ('dim38-triangle-hamming: independent coordinate audit', os.path.join(V, 'improved', 'dim38-triangle-hamming'), ['audit.py'], 1.0, True),
    ('dim38-joint-latitudes: independent exact replay', os.path.join(V, 'improved', 'dim38-joint-latitudes'), ['verify.py'], 1.0, True),
    ('dim39-deformed-orbits: independent exact replay', os.path.join(V, 'improved', 'dim39-deformed-orbits'), ['verify.py'], 1.0, True),
    ('dim39-qr-three-coordinate-heads: exact dense/sparse replay', os.path.join(V, 'improved', 'dim39-qr-three-coordinate-heads'), ['verify.py'], 8.0, True),
    ('dim39-qr-pentapolar: exact Hamming and head geometry', os.path.join(V, 'improved', 'dim39-qr-pentapolar'), ['verify.py'], 5.0, True),
    ('dim44-d4-section: parent minimum and exact moment proof', os.path.join(V, 'improved', 'dim44-d4-section'), ['verify.py'], 10.0, False),
    ('dim45-p48m-d4-heads: exact projected counts and rational heads', os.path.join(V, 'improved', 'dim45-p48m-d4-heads'), ['verify.py', '--moments'], 10.0, False),
    ('dim45-p48n-d4-heads: exact projected counts and rational heads', os.path.join(V, 'improved', 'dim45-p48n-d4-heads'), ['verify.py', '--moments'], 10.0, False),
    ('dim41-43-affine-sections: fresh enumeration and integer geometry', os.path.join(V, 'improved', 'dim41-43-affine-sections'), ['verify.py'], 60.0, False),
    ('dim40-qr-central-split: QR48 and exact angular certificate', os.path.join(V, 'improved', 'dim40-qr-central-split'), ['verify.py'], 8.0, True),
    ('dim40-p48q-affine-refill: fresh lattice and exact angular replay', os.path.join(V, 'improved', 'dim40-p48q-affine-refill'), ['verify.py'], 6.0, False),
    ('dim40-affine-centre-refill: exact gluing and refill', os.path.join(V, 'improved', 'dim40-affine-centre-refill'), ['verify.py'], 0.1, True),
    ('dim40-affine-centre-refill: fresh lattice and explicit cross-layer pairs', os.path.join(V, 'improved', 'dim40-affine-centre-refill'), ['verify_expanded.py'], 6.0, False),
    ('dim40-affine-shells: independent exact replay', os.path.join(V, 'improved', 'dim40-affine-shells'), ['verify.py'], 5.0, True),
    ("dims 29, 30: midpoint replacements, exact independent replay",
     os.path.join(V, 'improved', 'dim29-30-midpoint-replacements'), ['verify.py'], 2.0, True),
    ("dim 38: latitude extension and exact rational axis rotation",
     os.path.join(V, 'improved', 'dim38-latitude-extension'), ['verify.py'], 0.2, True),
    ("dim 39: neutral support changes and exact root replacements",
     os.path.join(V, 'improved', 'dim39-root-replacements'), ['verify.py'], 0.2, True),
    ("dims 73, 77-79, 82-85, 87: norm-ten addition and exact existence proofs",
     os.path.join(V, 'improved', 'dim73-88-gamma72-cosets'), ['verify_norm10.py'], 0.3, True),
    ("dim 28: joint Leech layers, exact independent replay",
     os.path.join(V, 'improved', 'dim28-joint-leech-layers'), ['verify.py'], 1.0, True),
    ("dims 64, 65: signed support augmentation and BCH owner caps",
     os.path.join(V, 'improved', 'dim64-65-signed-parity'), ['verify.py'], 1.0, True),
    ("october-codes-full: all 2^36 words of the 73-coordinate binary code",
     os.path.join(V, 'improved', 'dim61-68-95-96-code-layers'), ['verify.py', '--full-codes'], 7.0, False),
    ("dim 73: completed lattice plus non-lattice cap surgery",
     os.path.join(V, 'improved', 'dim73-88-gamma72-cosets'), ['verify73.py'], 0.1, True),
    ("october-cosets: Gamma72 nearest subsets and all repaired/scaled cross products",
     os.path.join(V, 'improved', 'dim73-88-gamma72-cosets'), ['verify.py'], 60.0, True),
    ("dims 49-63: the P_48 lattice, class and arithmetic",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['verify.py'], 0.1, True),
    ("dims 49-63: the result table",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['final.py'], 0.1, True),
    ("dims 49-63: regenerate and re-verify all 1400 classes",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['scripts/regenerate.py'], 8.0, False),
    ("dims 62, 63: the Edel-Rains-Sloane sign code (level 0)",
     os.path.join(V, 'improved', 'dim62-63-ers-chain'), ['scripts/verify.py'], 0.1, True),
    ("dims 62, 63: the FULL chain, levels 1 and 2 built, tau(8) and tau(16) reproduced",
     os.path.join(V, 'improved', 'dim62-63-ers-chain'), ['scripts/verify_chain.py'], 0.6, True),
    ("dims 57-63: the cap-direction line systems, exactly (lambda(k) = tau(k)/2)",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['scripts/verify_capdirs.py'], 0.3, True),
    ("dims 49-63: the cap construction's absolute ceiling, against level 0",
     os.path.join(V, 'improved', 'dim49-63-p48-caps'), ['scripts/ceiling.py'], 0.1, True),
    ("dims 70, 71: cross-sections of Gamma_72",
     os.path.join(V, 'improved', 'dim70-71-gamma72-cross-sections'), ['derive.py'], 0.2, True),
    ("dims 73-95: CALIBRATION against Cohn's table, dims 25-31",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'), ['scripts/calibrate.py'], 2.0, True),
    ("dims 73-95: zero-sum triple partitions of A_1 ... E_8",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'), ['scripts/triples.py'], 0.3, True),
    ("k-point LP: TIGHT on the Leech through k = 4, against counted embeddings",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/leech_truth.py'], 0.1, True),
    ("dim 69: the A_3 triple at the Hermite floor, exactly",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/verify69.py'], 0.1, True),
    ("dim 68: the programme's EXACT optimum, 361275480, by the dual vertex",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/verify68.py'], 5.5, True),
    ("dims 68, 69, 70: every LP certificate re-derived by a second arithmetic path",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/recheck_cert.py'], 1.0, True),
    ("dim 69: the bound does not depend on which basis presents the Gram",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/presentation_invariance.py'], 1.5, True),
    ("dim 68: the four-point LP certificate, both bases",
     os.path.join(V, 'improved', 'dim68-69-gamma72-cross-sections'),
     ['scripts/k4d4.py'], 15.0, False),
    ("dims 81-95: cap-direction configurations and partitions, exactly",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_parts.py'], 2.0, True),
    ("dims 84-85: the Kappa cap sets K_12 and K_13 RE-DERIVED from the Golay code",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/kappa_caps.py'], 4.0, True),
    ("dims 84-85: their axis layers RE-DERIVED, one plane rotation per block (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/kappa_poles.py'], 20.0, False),
    ("dims 84, 88, 90: the perfect triple partitions RE-DERIVED from an order-3 isometry",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/omega_parts.py', '12', '16', '18'], 6.0, True),
    ("dims 92, 94: the same, at rank 20 and 22 (a search; the k = 22 Gram is 1.2e9 pairs)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/omega_parts.py', '20', '22'], 60.0, False),
    ("dims 89, 91, 93: the perfect triple partitions of the ODD k RE-DERIVED (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/oddparts.py', '17', '19', '21'], 8.0, True),
    ("dim 95: the same at k = 23, whose triple table is 115 million rows (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/oddparts.py', '23'], 60.0, False),
    ("the identity of every shipped cap set, as a digest",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/capsha.py'], 0.2, True),
    ("dims 81-95: all 32000 classes pairwise disjoint (needs scripts/classes)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_all32000.py'], 2.0, False),
    ("dim 95: the 950 extension classes, full Gram each (needs scripts/classes)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_ext.py'], 1.5, False),
    ("dims 74-80: the root-lattice axis layers, every legal shell, exactly",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/poles18.py'], 0.2, True),
    ("dims 75-95: the axis rotations RE-DERIVED, Cayley over each metric (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/axis_rotate.py'], 25.0, False),
    ("dims 75-95: the axis layers, exactly",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_poles.py'], 18.0, True),
    ("dims 91-93: the axis layers from the RECORD configuration, RE-DERIVED (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/axis_record.py'], 120.0, False),
    ("dim 83: the axis layer over Z[sqrt2], RE-DERIVED (a search)",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/axis_sqrt2.py'], 30.0, False),
    ("dims 85-90: the axis layers from the PUBLISHED record configurations, RE-DERIVED",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/axis_cohn.py'], 90.0, False),
    ("dims 85-93: the record-configuration axis layers, exactly",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_record.py'], 12.0, True),
    ("dim 83: the k = 11 configuration, exactly in Z[sqrt2]",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify11.py'], 0.5, True),
    ("dims 73-95: the 120 Gamma_72 classes, exactly",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_classes.py', 'data/disjoint_classes.npz'], 0.5, True),
    ("dims 81-95: the 32000-class family REBUILDS and matches its shipped sizes",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_rebuild.py', '60'], 1.5, True),
    ("dims 86-94: the GPU class family's certificate, without a GPU",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/gpu/check_cert.py'], 0.1, True),
    ("dims 87-94: compact symmetry classes, cap directions, poles and counts, on CPU",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'),
     ['scripts/verify_symmetry.py', '--complete'], 2.0, True),
    ("dims 73-80: the result table",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'), ['final73-80.py'], 0.5, True),
    ("dims 81-95: the result table",
     os.path.join(V, 'improved', 'dim73-95-gamma72-caps'), ['final81-95.py'], 0.1, True),

    ("superseded 44, 45: the LP brackets, and Sun-Wang inside them",
     os.path.join(V, 'superseded', 'dim44-45-p48-cross-sections'), ['brackets.py'], 40.0, False),

    ("closed 9-19: every record is maximal (needs Cohn's data set)",
     os.path.join(V, 'closed', 'dim09-19-record-maximality'), ['sweep.py'], 1.5, True),
    ("closed 22, 23: Lambda_21/22/23 are maximal",
     os.path.join(V, 'closed', 'dim22-23-maximal-cross-sections'), ['verify.py'], 0.1, True),
    ("closed 17-24: the layer identity, as a structure inside the Leech lattice",
     os.path.join(V, 'closed', 'dim17-24-layer-identity'), ['layers.py'], 0.6, True),
    ("closed 17-24: the flat layer exactly, and dims 20 and 21 rebuilt from the Golay code",
     os.path.join(V, 'closed', 'dim17-24-layer-identity'), ['flats.py'], 1.8, True),
    ("closed 17-24: the deep-hole radius rule, and A(16,8,6) = 16",
     os.path.join(V, 'closed', 'dim17-24-layer-identity'), ['equator.py'], 0.4, True),
    ("closed: the class problem, 425 bound exactly, by two routes",
     os.path.join(V, 'closed', 'class-problem-upper-bound'), ['certificate.py'], 0.1, True),
    ("closed 25: the ceiling of the lens-head construction, 196560 + 971 + alpha + 3",
     os.path.join(V, 'closed', 'dim25-construction-ceiling'), ['verify.py'], 17.0, False),
    ("closed 32-44: the Edel-Rains-Sloane audit",
     os.path.join(V, 'closed', 'dim32-44-ers-audit'), ['PIPELINE.py'], 0.1, True),
    ("closed 96: the cap construction at k = 24, and its Leech triples exactly",
     os.path.join(V, 'closed', 'dim96-ers-takeover'), ['cap96.py'], 0.1, True),
    ("closed 96: Edel-Rains-Sloane takes over, 12886999232 against 6480558568",
     os.path.join(V, 'closed', 'dim96-ers-takeover'), ['ers96.py'], 0.1, True),
    ("closed: the ERS level-0 floor in EVERY claimed dimension (62, 63 use it)",
     os.path.join(V, 'closed', 'dim96-ers-takeover'), ['ers_sweep.py'], 0.1, True),
    ("closed: the FULL ERS chain in every claimed dimension, and each claim's exposure",
     os.path.join(V, 'closed', 'dim96-ers-takeover'), ['ers_exposure.py'], 0.2, True),
    ("closed: why the table stops at 96 -- what 96 and a direct sum already imply",
     os.path.join(V, 'closed', 'dim96-ers-takeover'), ['above96.py'], 0.2, True),
    ("closed 19: the Cayley graph structure",
     os.path.join(V, 'closed', 'dim17-23-cohn-li-mechanism'),
     ['scripts/verify19.py'], 0.1, False),
    ("closed 17: alpha = 192 exactly, by a six-number Delsarte dual",
     os.path.join(V, 'closed', 'dim17-layered-family'),
     ['scripts/theta17.py'], 0.4, True),
    ("closed 17: the frame measured from the record (needs Cohn's data set)",
     os.path.join(V, 'closed', 'dim17-layered-family'),
     ['scripts/frame17.py'], 1.5, False),
]


JOBS.append(('49-60D pointwise P48 refill: two exact proofs and complete tails',
             os.path.join(V, 'improved', 'dim49-60-p48-pointwise-refill'), ['verify.py'], 12.0, True))

# Current additions share a single definition for scheduling and coverage.
_CERTIFICATE_REPLAYS = [
    ('dim42-eighteen-families', [42], ('verify.py',), 'Check the enlarged 42D exchange with 18 short-body families'),
    ('dim38-projected-line', [38], ('verify.py',), 'Rebuild the four square banks and 1,024 projected signs in 38D'),
    ('dim41-42-neighbor-exchanges', [41, 42], ('verify.py',), 'Check the enlarged exchanges in 41D and 42D'),
    ('dim45-nine-movable-groups', [45], ('verify.py',), 'Check the 45D joint fit and three new groups (45 GB scratch)'),
    ('dim49-59-p48-exchanges', list(range(49, 60)), ('verify.py',), 'Check signed P48p exchanges, disjoint ownership and all tails'),
    ('dim41-short-body-exchange', [41], ('verify.py',), 'Check the projected 41D families and 153 inserted rays'),
    ('dim38-five-sign-cosets', [38], ('verify.py',), 'Rebuild five cosets and verify all sign, octad, root and dense products in 38D'),
    ('dim43-coupled-displacements', [43], ('verify.py',), 'Check 344,529 displacement bounds and the 43D exchange'),
    ('dim43-45-rebuilt-sections', [43], ('verify43.py',), 'Recount all 438 affine families and exclude short differences in 43D'),
    ('dim43-45-rebuilt-sections', [45], ('verify45.py',), 'Rebuild 16 groups and check 399,816 adjusted rays in 45D'),
    ('dim25-orbit-replacement', [25], ('verify.py',), 'Check all 25D integer directions after the orbit replacement'),
    ('dim29-sign-orbits', [29], ('verify.py', '--family'), 'Check the 29D sign orbits, all pairs and a family of inequivalent configurations'),
    ('dim30-antipodal-exchange', [30], ('verify.py',), 'Rebuild the 30D exchange and check all scalar products by antipodal pairs'),
    ('dim33-35-e8-partial-triangles', [33, 34, 35], ('verify.py',), 'Rebuild partial triangles and check every product pair on one, three and six tail lines'),
    ('dim32-e8-trimmed-triangle', [32], ('verify.py',), 'Rebuild the 32D code with one trimmed edge and check all product distances'),
    ('dim36-e8-reoriented-triangles', [36], ('verify.py',), 'Rebuild the four E8 blocks and D4 tails and check all products and lifts'),
    ('dim31-35-e8-exchanges', [31, 32, 33, 34, 35], ('verify.py',), 'Rebuild the 31D matchings and all 32–35D root products, then check every product pair'),
    ('dim31-sevenfold-rematching', [31], ('verify_orbits.py',), 'Check order-seven seed orbits, final matchings and 31D shell saturation'),
    ('dim31-e7-line-matchings', [31], ('verify.py',), 'Rebuild all heavy line matchings, check every product pair and test 31D shell saturation'),
    ('dim31-e7-hexagons', [31], ('verify.py',), 'Rebuild E7 matchings, check every product pair and prove 31D shell saturation'),
    ('dim31-three-octads', [31], ('verify.py',), 'Three octads, cyclic exchanges and all signed point pairs'),
    ('dim32-e8-split-triangles', [32], ('verify.py',), 'Split triangles on heavy antipodal pairs and shell saturation in 32D'),
    ('dim32-e8-alternating-forms', [32], ('verify.py',), 'Two alternating forms on four E8 blocks, triangle orientations and saturation in 32D'),
    ('dim33-35-e8-packets', [33, 34, 35], ('verify.py',), 'Three-root packets on four E8 blocks, all lifts and all pairs of products'),
    ('dim32-34-e8-tournaments', [32, 33, 34], ('verify.py',), 'Four E8 blocks, tournaments, orthogonal extensions and saturation in the 32D lattice shell'),
    ('dim37-two-octad-extension', [37], ('verify.py',), 'Rebuild the 37D octad exchange and recheck all dense and sparse layers'),
    ('dim38-40-projective-sign-layers', [38, 39, 40], ('verify.py',), 'Sign layers on projective lines, parity checks and a rational rotation'),
    ('dim32-34-four-e8-blocks', [32, 33, 34], ('verify.py',), 'Four E8 blocks, exact product distances and two extensions'),
    ('dim45-three-new-shells', [45], ('verify.py',), 'Three additional shells and 268,788 individual displacements in 45D'),
    ('dim35-reciprocal-star-exchange', [35], ('verify.py',), 'Rebuild the signed octads, count reciprocal pairs and recheck all geometric constraints'),
    ('dim38-40-two-projective-lines', [38, 39, 40], ('verify.py',), 'Seven projective orbits, two shortenings, dense differences and signed octads'),
    ('dim43-45-wider-exchanges', [43, 44, 45], ('verify.py',), 'Local exchanges in 43D and 45D and exact rotation in 44D'),
    ('dim25-31-leech-recombinations', list(range(25, 32)), ('verify.py',), 'All pairs, height intervals and antipodal components'),
    ('dim41-45-coupled-exchanges', [41, 43, 44, 45], ('verify.py',), 'Projection, coupled exchanges and exact rotation on inherited sections'),
    ('dim34-38-signed-support-extensions', [34, 35, 37, 38], ('verify.py',), 'All dense differences, projective extensions, half octads, stars and roots'),
    ('dim32-antipodal-orbits', [32], ('verify.py',), 'Antipodal orbit construction, signed octads, dense signs and roots'),
    ('dim39-40-five-block-orbits', [39, 40], ('verify.py',), 'Five-block orbit construction, dense banks, stars and roots'),
    ('dim39-signed-octad-exchanges', [39], ('verify.py',), 'Dense affine banks, full and half octads, roots and mixed products'),
    ('dim35-37-octad-rebuild', [35, 36, 37], ('verify.py',), 'All dense differences, rebuilt octads, signed families, stars and roots'),
    ('dim33-38-joint-sign-exchanges', [33, 34, 38], ('verify.py',), 'All dense differences, signed supports, stars and roots'),
    ('dim41-45-tilted-exchanges', [41, 43, 44, 45], ('verify.py',), 'Exact tilted rays, changed families and relative rotation, inherited parent geometry'),
    ('dim49-59-p48-reassignment', list(range(49, 60)), ('verify.py',), 'Signed P48p classes, exact disjoint ownership and tails, inherited lattice minimum and shell count'),
    ('dim89-96-heads-and-rows', list(range(89, 97)), ('verify.py',), 'Changed layers and all mixed interfaces, inherited parent geometry'),
    ('dim33-recentered-dense-split', [33], ('verify.py',), 'Recentered dense-pair split'),
    ('dim34-dense-pair-split', [34], ('verify.py',), 'Dense antipodal-pair split'),
    ('dim39-binary-orthoplex-cosets-834460', [39], ('verify.cjs',), 'Orthoplex of affine binary cosets'),
    ('dim40-joint-octad-star-rebuild', [40], ('verify.py',), 'Joint octad and star rebuild'),
    ('dim45-p48m-partial-section', [45], ('verify.py',), 'P48m section with tilted directions'),
    ('dim59-p48-signed103', [59], ('verify.py',), 'Eight-for-six pure-tail exchange'),
    ('dim62-dg-fourth-kerdock', [62], ('verify.py',), 'Four spike prefixes with a Kerdock subcode'),
    ('dim63-doubled-spike-quotient', [63], ('verify.mjs',), 'Doubled spike quotient'),
    ('dim64-rank32-outer-banks', [64], ('verify.cjs', '../../..', 'witness.bin'), 'Rank-32 outer support extension'),
    ('dim65-66-tag3-hybrid', [65, 66], ('verify.cjs', '../../..'), 'Diagonal hybrid of weight-14 banks'),
    ('dim67-balanced-chart-restoration', [67], ('verify.py',), 'Balanced Hamming chart restoration'),
    ('dim81-gamma72-d9-octad', [81], ('verify.py',), 'D9 roots and even-octad tail layer'),
    ('dim82-83-gamma72-norm4-tail-weave', [82, 83], ('verify.py',), 'Norm-four and five-cube tail layers'),
    ('dim90-qr16-constant-rails', [90], ('verify.py',), 'QR16 constant rails'),
    ('dim94-95-concentrated-six-coordinate-supports', [94, 95], ('verify.cjs', '../../..'), 'Concentrated six-coordinate signed layer'),
    ('dim96-concentrated-six-coordinate-supports', [96], ('verify.cjs', '../../..'), 'Concentrated six-coordinate signed layer'),
]
for _pkg, _dims, _argv, _label in _CERTIFICATE_REPLAYS:
    JOBS.append((_pkg + ': ' + _label, os.path.join(V, 'improved', _pkg),
                 list(_argv), 15.0, False))

# Jobs needed for the current README records, without rediscovering constructions or
# replaying their superseded versions. Do not infer geometric verification from a count
# driver, a manifest, or the GPU run's receipt.
def _sota_jobs(quick=False):
    wanted = {
        ('dim79-86-norm10-triangle-layers',('verify.py',)),
        ('dim70-gamma72-d4-planar-heads',('verify.py',)),
        ('dim88-89-z8-prefix-anticode',('verify.py',)),
        ('dim87-89-hexagonal-phase-unions',('verify.py',)),
        ('dim92-four-row-partition-heads',('verify.py',)),
        ('dim92-two-alphabet-fibers',('verify.py',)),
        ('dim94-95-e6-e7-head-exchange',('verify.py',)),
        ('dim93-96-e7-rs-root-augmentation',('verify.py',)),
        ('dim93-96-three-crosspolytope-alphabets',('verify.py',)),
        ('dim91-92-direct-latitude-layers',('verify.py',)),
        ('dim90-92-hexagonal-phase-layers',('verify.py',)),
        ('dim68-91-lattice-code-continuation', ('verify.py',)),
        ('dim28-takhanov-root-exchange', ('verify.py',)),
        ('dim28-takhanov-root-exchange', ('negative_controls.py',)),
        ('dim29-even-grid-exchange', ('verify.py',)),
        ('dim29-takhanov-auxiliary-exchange', ('verify.py',)),
        ('dim26-ambient-guard-rebuild', ('verify.py',)),
        ('dim26-section-rational-kernel', ('verify.py',)),
        ('dim33-joint-signed-refill', ('verify.py',)),
        ('dim33-octad-switches', ('verify.py',)),
        ('dim33-octad-switches', ('audit.py',)),
        ('dim34-octad-switches', ('verify.py',)),
        ('dim34-octad-switches', ('audit.py',)),
        ('dim89-two-color-latitudes', ('verify.py',)),
        ('dim92-96-shifted-dodecacode-outer-extension', ('verify_shifted.py',)),
        ('dim89-mixed-matching-rows', ('verify.py',)),
        ('dim88-89-signed-row-designs', ('verify.py',)),
        ('dim88-full-pless-chord-marks', ('verify.py',)),
        ('dim88-89-golay-variable-punctures', ('verify.py',)),
        ('dim92-96-flat-rs-layers', ('verify_flat.py',)),
        ('dim61-66-nonary-affine-caps', ('verify.py',)),
        ('dim95-e7-108-heads', ('verify.py',)),
        ('dim92-z8-variable-radius-heads', ('verify_flat.py',)),
        ('dim93-z8-variable-radius-heads', ('verify_flat.py',)),
        ('dim92-z8-variable-radius-heads-continuation', ('verify_flat.py',)),
        ('dim93-z8-variable-radius-heads-continuation', ('verify_flat.py',)),
        ('dim91-z8-asymmetric-planes', ('verify_flat.py',)),
        ('dim61-62-omitted-fibre-spikes', ('verify.py',)),
        ('dim62-coordinate-weighted-distance', ('verify.py',)),
        ('dim61-62-marked-caps', ('verify.py',)),
        ('dim63-balanced-nine-refill', ('verify.py',)),
        ('dim63-64-dense-owner-clones', ('verify.py',)),
        ('dim63-64-mixed-depth-clones', ('verify.py',)),
        ('dim65-mixed-depth-transfer', ('verify.py',)),
        ('dim66-67-mixed-depth-transfer', ('verify.py',)),
        ('dim63-67-gf8-norm-poles', ('verify.py',)),
        ('dim66-67-netto-signed-trades', ('verify.py',)),
        ('dim65-67-bch-exterior-caps', ('verify.py',)),
        ('dim66-67-kerdock-axis-owners', ('verify.py',)),
        ('dim94-95-mixed-triality', ('verify.py',)),
        ('dim94-95-matching-row-append', ('verify.py',)),
        ('dim96-mixed-triality-six-rows', ('verify.py',)),
        ('dim96-affine-phase-projections', ('verify.py',)),
        ('dim96-partial-triality-fibres', ('verify.py',)),
        ('dim89-96-rs-axis-code-repack', ('verify.py',)),
        ('dim94-96-post-rs-partial-fibres', ('verify.py',)),
        ('dim96-joint-dodecad-fibres', ('verify.py',)),
        ('dim96-adapted-dodecad-fibres', ('verify.py',)),
        ('dim96-mixed-tetrad-axis-sign-fibres', ('verify.py',)),
        ('dim96-mixed-tetrad-row-alphabet-repack', ('verify.py',)),
        ('dim94-95-adapted-dodecad-fibres', ('verify.py',)),
        ('dim94-95-coordinate-aligned-dodecad-fibres', ('verify.py',)),
        ('dim94-95-mixed-tetrad-axis-sign-fibres', ('verify.py',)),
        ('dim91-93-complementary-parity-steiner-append', ('verify.py',)),
        ('dim91-92-anisotropic-three-row', ('verify.py',)),
        ('dim91-93-nonsteiner-triality-append', ('verify.py',)),
        ('dim62-partial-nonary-refill', ('verify.py',)),
        ('dim71-gamma72-single-block-refill', ('verify.py',)),
        ('dim77-84-gamma72-half-root-shells', ('verify.py',)),
        ('dim73-82-gamma72-depth6-lattice', ('verify.py',)),
        ('dim93-anisotropic-three-row-transfer', ('verify.py',)),
        ('dim93-z8-long-radius-shell', ('verify.py',)),
        ('dim94-96-hexary-parity-packing', ('verify.py',)),
        ('dim65-dg-dense-owners', ('verify.py',)),
        ('dim66-tail-signed-nine-refill', ('verify.py',)),
        ('dim64-65-partial-nonary-signs', ('verify.py',)),
        ('dim67-signed-nine-refill', ('verify.py',)),
        ('dim70-gamma72-a2-fibers', ('verify.py',)),
        ('dim70-gamma72-alternate-a2-normals', ('verify.py',)),
        ('dim70-gamma72-mixed-a2-normals', ('verify.py',)),
        ('dim77-85-delta-marginal', ('verify.py',)),
        ('dim74-85-gamma72-harmonic-latitudes', ('verify.py',)),
        ('dim74-85-gamma72-rooted-exchange', ('verify.py',)),
        ('dim74-85-gamma72-fine-recurrence', ('verify.py',)),
        ('dim76-85-mixed-shape-norm10', ('verify.py',)),
        ('dim86-87-90-rotated-plane-trades', ('verify.py',)),
        ('dim86-87-remarked-square', ('verify.py',)),
        ('dim75-76-oriented-norm10-latitudes', ('verify.py',)),
        ('dim88-axial-pless', ('verify.py',)),
        ('dim86-87-axial-pless', ('verify.py',)),
        ('dim86-87-ternary-chord-sections', ('verify.py',)),
        ('dim91-93-triality-matching-transfer', ('verify.py',)),
        ('dim91-93-flat-parity-extensions', ('verify.py',)),
        ('dim94-96-bch-flat-phase', ('verify.py',)),
        ('dim94-96-bch-paired-group-append', ('verify.py',)),
        ('dim35-joint-star-root', ('verify.py',)),
        ('dim35-octad-switches', ('verify.py',)),
        ('dim35-octad-switches', ('audit.py',)),
        ('dim35-shared-root-heads', ('verify.py',)),
        ('dim35-dense-pair-splits', ('verify.py',)),
        ('dim28-31-quaternary-frames', ('verify.py',)),
        ('dim29-30-frame-exchanges', ('verify.py',)),
        ('dim31-mixed-heads', ('verify.py',)),
        ('dim29-31-antipodal-recombination', ('verify.py',)),
        ('dim30-row-midpoint-packing', ('verify.py',)),
        ('dim30-reflected-certificate-unions', ('verify.py',)),
        ('dim30-31-midpoint-exchanges', ('verify.py',)),
        ('dim30-certificate-unions', ('verify.py',)),
        ('dim30-certificate-unions', ('negative_controls.py',)),
        ('dim26-27-radical-orbits', ('verify.py',)),
        ('dim26-27-radical-orbits', ('negative_controls.py',)),
        ('dim61-62-66-affine-reconstruction', ('verify.py',)),
        ('dim61-62-66-affine-reconstruction', ('verify.py', '--independent')),
        ('dim63-65-affine-reconstruction', ('verify.py',)),
        ('dim63-65-affine-reconstruction', ('section63.py',)),
        ('dim63-65-affine-reconstruction', ('audit/audit.py',)),
        ('dim63-65-affine-reconstruction', ('audit/section_audit.py',)),
        ('dim29-30-native-partial-design', ('verify.py',)),
        ('dim29-30-native-partial-design', ('negative_controls.py',)),
        ('dim29-30-native-partial-design', ('independent29/audit.py',)),
        ('dim29-30-native-partial-design', ('independent30/audit.py',)),

        ('dim31-annealed-design', ('verify.py',)),
        ('dim36-ct-triangle-refill', ('verify.py',)),
        ('dim36-ct-triangle-refill', ('verify_expanded.py',)),
        ('dim36-ct-nonlocal', ('verify.py',)),
        ('dim36-ct-nonlocal', ('verify_independent.py',)),
        ('dim37-qr-flat-repack', ('verify.py',)),
        ('dim37-qr-radical-families', ('verify.py',)),
        ('dim37-qr-radical-families', ('audit.py',)),
        ('dim37-qr-shared-stars', ('verify.py',)),
        ('dim37-qr-shared-stars', ('audit.py',)),
        ('dim37-qr-shared-stars', ('audit_six.py',)),
        ('dim38-qr-octad-switches', ('verify.py',)),
        ('dim38-qr-octad-switches', ('audit.py',)),
        ('dim38-qr-star-trades', ('verify.py',)),
        ('dim38-qr-star-trades', ('audit.py',)),
        ('dim38-qr-free-offsets', ('verify.py',)),
        ('dim38-qr-free-offsets', ('audit.py',)),
        ('dim37-38-qr-merge', ('verify.py',)),
        ('dim37-38-qr-merge', ('audit.py',)),
        ('dim36-37-ct-cell-rebuild', ('verify.py',)),
        ('dim36-37-ct-cell-rebuild', ('audit.py',)),
        ('dim36-37-orbit-exchange', ('verify.py',)),
        ('dim36-37-orbit-exchange', ('rejection_controls.py',)),
        ('dim61-67-compatible-sign-families', ('verify.py',)),
        ('dim61-67-compatible-sign-families', ('rejection_controls.py',)),
        ('dim68-69-gamma72-extended-moments', ('verify.py', '--enumerate')),
        ('dim68-69-gamma72-extended-moments', ('verify_independent.py',)),
        ('dim68-69-gamma72-extended-moments', ('rejection_controls.py',)),
        ('dim49-joint-signed-exchange', ('final.py',)),
        ('dim54-60-p48-tail-antipodes', ('verify.py',)),
        ('dim50-59-p48-joint-transport', ('verify.py',)),
        ('dim50-60-p48-global-owner-refill', ('verify.py',)),
        ('dim60-p48-n12-blockers', ('audit_angles.py',)),
        ('dim60-p48-frame48-tail', ('audit_angles.py',)),
        ('dim62-67-rm2-cubic-cosets', ('verify.py',)),
        ('dim62-67-rm2-selfsparse', ('verify.py',)),
        ('dim59-p48-frame-cube', ('verify.py',)),
        ('dim59-p48-pure94', ('verify.py',)),
        ('dim59-p48-signed101', ('verify.py',)),
        ('dim63-66-internal-tags-bch', ('verify.py',)),
        ('dim65-68-complete-hyperplane-atlas', ('verify.py',)),
        ('dim36-ct-pocket-trade', ('verify.py',)),
        ('dim65-optimal-quadruple-layer', ('verify.py',)),
        ('dim80-gamma72-partial-fibres', ('verify.py',)),
        ('dim81-82-gamma72-clipped-sidecars', ('verify.py',)),
        ('dim82-84-gamma72-full-sidecar', ('verify.py',)),
        ('dim36-ct-joint-relocation', ('verify.py',)),
        ('dim36-ct-multicell-fibres', ('verify.py',)),
        ('dim36-ct-whole-cell-response', ('verify.py',)),
        ('dim62-single-mark-square', ('verify.py',)),
        ('dim81-85-gamma72-apn-multipartite', ('verify.py',)),
        ('dim62-63-guarded-rephase', ('verify.py',)),
        ('dim77-80-gamma72-apn-coupled-tails', ('verify.py',)),
        ('dim81-85-gamma72-apn-complete-dm', ('verify.py',)),
        ('dim81-84-antipodal-tail-codes', ('verify.py',)),
        ('dim84-85-gamma72-norm4-tail-weave', ('verify.py',)),
        ('dim84-85-all-profiles-append', ('verify.py',)),
        ('dim60-61-rm80-guard-transfer', ('verify.py',)),
        ('dim60-d4-affine-cube-fold', ('verify.py',)),
        ('dim60-affine-translate-banks', ('verify.py',)),
        ('dim60-joint-parity-banks', ('verify.py',)),
        ('dim60-61-dg-spike-banks', ('verify.py',)),
        ('dim61-joint-hamming-transfer', ('verify.py',)),
        ('dim85-gamma72-signed-apron', ('verify.py',)),
        ('dim85-gamma72-ze99-tail', ('verify.py',)),
        ('dim64-65-dg-split-amplitudes', ('verify.py',)),
        ('dim65-68-dg-retained-atlas', ('verify.py',)),
        ('dim82-83-gamma72-antipodal-tails', ('verify.py',)),
        ('dim82-83-gamma72-signed-apron', ('verify.py',)),
        ('dim82-83-gamma72-signed-packets', ('verify.py',)),
        ('dim65-68-dg-diagonal-triples', ('verify.py',)),
        ('dim68-outer-signed-banks', ('verify.py',)),
        ('dim67-68-expanded-hyperplane-palette', ('verify.py',)),
        ('dim36-ct-rotation-exchange', ('verify.py',)),
        ('dim38-joint-sparse-continuation', ('verify.py',)),
        ('dim66-68-dg-rephased-banks', ('verify.py',)),
        ('dim66-68-dg-d4-tail-donors', ('verify.py',)),
        ('dim65-dg-three-site-donors', ('verify.py',)),
        ('dim86-90-qr-pless-phase7906', ('verify.py',)),
        ('dim62-dg-three-prefixes', ('verify.py',)),
        ('dim62-63-dg-spike-banks', ('verify.py',)),
        ('dim62-two-mark-diagonals', ('verify.py',)),
        ('dim85-shared-phase-refill', ('verify.py',)),
        ('dim60-61-rm80-puncture', ('verify_extra.py',)),
        ('dim60-61-rm80-puncture', ('verify.py',)),
        ('dim60-61-rm80-puncture', ('verify_independent.py',)),
        ('dim36-ct-neutral-reheat', ('verify.py',)),
        ('dim82-85-bw16-tail-sections', ('verify.py',)),
        ('dim81-85-gamma72-half-sign', ('verify.py',)),
        ('dim81-85-gamma72-half-sign', ('verify77.py',)),
        ('dim81-85-gamma72-norm4-layer', ('verify.py',)),
        ('dim77-79-gamma72-clipped-fibres', ('verify.py',)),
        ('dim65-66-grouped-four-site-designs', ('verify.py',)),
        ('dim66-68-nested-affine-face-trades', ('verify.py',)),
        ('dim36-ct-double-trine', ('verify.py',)),
        ('dim77-79-gamma72-seven-charts', ('verify.py',)),
        ('dim63-68-affine-hyperplane-heads', ('verify.py',)),
        ('dim77-84-gamma72-half-root-rephased', ('verify.py',)),
        ('dim79-84-gamma72-half-root-appends', ('verify.py',)),
        ('dim63-67-signed-overlap', ('verify.py',)),
        ('dim66-67-rm2-axial-weight12', ('verify.py',)),
        ('dim65-rm2-polar-lift', ('verify.py',)),
        ('dim49-60-p48-signed-refill', ('verify.py',)),
        ('dim28-29-november-sextets', ('verify.py',)),
        ('dim49-60-p48-pointwise-refill', ('verify.py',)),
        ('dim54-59-p48-coverage', ('verify.py',)),
        ('dim60-antipodal840-lift', ('verify.py',)),
        ('common', ('capalgebra.py',)),
        ('dim31-latitude-contact-exchange', ('verify.py',)),
        ('dim27-31-algebraic-completion', ('verify.py',)),
        ('dim27-31-joint-refills', ('verify.py',)),
        ('dim26-30-asymmetric-exchanges', ('verify.py',)),
        ('dim27-quadratic-normal-module', ('verify.py',)),
        ('dim31-normal-module-exchange', ('verify.py',)),
        ('dim18-bent-hexagon', ('verify18.py',)),
        ('dim32-35-signed-layers', ('verify.py',)),
        ('dim25-point-split', ('verify.py',)),
        ('dim25-point-split', ('self_test.py',)),
        ('dim25-critical-cluster', ('verify.py',)),
        ('dim25-critical-cluster', ('self_test.py',)),
        ('dim25-collective-deformation', ('verify.py',)),
        ('dim31-dual-centres', ('verify.py',)),
        ('dim39-qr-three-coordinate-heads', ('verify.py',)),
        ('dim39-qr-pentapolar', ('verify.py',)),
        ('dim44-d4-section', ('verify.py',)),
        ('dim45-p48m-d4-heads', ('verify.py', '--moments')),
        ('dim45-p48n-d4-heads', ('verify.py', '--moments')),
        ('dim41-43-affine-sections', ('verify.py',)),
        ('dim40-qr-central-split', ('verify.py',)),
        ('dim40-p48q-affine-refill', ('verify.py',)),
        ('dim40-affine-centre-refill', ('verify.py',)),
        ('dim40-affine-centre-refill', ('verify_expanded.py',)),
        ('dim40-affine-shells', ('verify.py',)),

        ('dim26-31-residual-completions', ('verify.py',)),
        ('dim26-27-midpoint-replacements', ('verify.py',)),
        ('dim28-joint-leech-layers', ('verify.py',)),
        ('dim29-30-midpoint-replacements', ('verify.py',)),
        ('dim38-triangle-hamming', ('verify.py',)),
        ('dim38-triangle-hamming', ('audit.py',)),
        ('dim38-joint-latitudes', ('verify.py',)),
        ('dim39-deformed-orbits', ('verify.py',)),
        ('dim73-88-gamma72-cosets', ('verify_norm10.py',)),
        ('dim36-37-coxeter-todd', ('verify.py',)),
        ('dim41-46-p48-heads', ('verify.py',)),
        ('dim49-63-p48-caps', ('verify_october.py',)),
        ('dim49-63-p48-caps', ('final.py',)),
        ('dim49-63-p48-caps', ('scripts/verify_capdirs.py',)),
        ('dim61-68-95-96-code-layers', ('verify.py',)),
        ('dim88-96-z8-golay', ('verify.py',)),
        ('dim64-65-signed-parity', ('verify.py',)),
        ('dim68-69-gamma72-cross-sections', ('scripts/verify69.py',)),
        ('dim68-69-gamma72-cross-sections', ('scripts/recheck_cert.py',)),
        ('dim70-71-gamma72-cross-sections', ('derive.py',)),
        ('dim73-88-gamma72-cosets', ('verify73.py',)),
        ('dim73-95-gamma72-caps', ('scripts/verify_symmetry.py', '--complete')),
        ('dim73-95-gamma72-caps', ('final73-80.py',)),
        ('dim73-95-gamma72-caps', ('final81-95.py',)),
    }
    if not quick:
        wanted.remove(('dim61-68-95-96-code-layers', ('verify.py',)))
        wanted.add(('dim61-68-95-96-code-layers', ('verify.py', '--full-codes')))
        wanted.add(('dim73-88-gamma72-cosets', ('verify.py',)))
    wanted.update((pkg, argv) for pkg, _, argv, _ in _CERTIFICATE_REPLAYS)
    current_packages = {package for _, package in _sota_records().values()}
    wanted = {job for job in wanted if job[0] == 'common' or job[0] in current_packages}
    jobs = []
    found = set()
    for lab, directory, argv, minutes, fast in JOBS:
        selector = (os.path.basename(directory), tuple(argv))
        if selector in wanted:
            found.add(selector)
            jobs.append((lab, directory, argv, minutes, fast))
    if found != wanted:
        raise ValueError('SOTA profile has no job for %r' % sorted(wanted - found))
    return [(next(lab for lab, d, argv, _, _ in JOBS if d == HERE and argv == ['audit.py']), HERE, ['audit.py', '--repository-only'], 0.5, True)] + jobs


def _sota_records():
    """The current README labels are the scope; validate their values and packages.

    This deliberately does not assert that a literature search proves global priority.
    Adding a new labelled record without a verification route fails closed.
    """
    with open(os.path.join(HERE, 'RESULTS.md'), encoding='utf-8') as fh:
        registry = {}
        for line in fh:
            cells = line.split('|')
            if len(cells) < 7 or not cells[1].strip().isdigit():
                continue
            dimension = int(cells[1])
            value = int(''.join(c for c in cells[3] if c.isdigit()))
            package = re.search(r'\(verifications/improved/([^/)]+)(?:/[^)]*)?\)', line)
            if not package or dimension in registry:
                raise ValueError('ambiguous registry row: %s' % line.strip())
            registry[dimension] = (value, package.group(1))
    records = {}
    with open(os.path.join(HERE, 'README.md'), encoding='utf-8') as fh:
        for line in fh:
            cells = line.split('|')
            if len(cells) < 11 or not cells[1].strip().isdigit() or cells[5].strip() != '**SOTA**':
                continue
            dimension = int(cells[1])
            value = int(''.join(c for c in cells[4] if c.isdigit()))
            if dimension in records or registry[dimension][0] != value:
                raise ValueError('SOTA/registry mismatch in dimension %d' % dimension)
            records[dimension] = registry[dimension]
    if not records:
        raise ValueError('README.md contains no recognised SOTA rows')
    return records


def _sota_coverage(jobs, results=None):
    """Report scope per dimension, including steps absent from the selected profile."""
    groups = [
        ('dim88-89-z8-prefix-anticode',[88,89],[('verify.py',)],'complete inherited parent replay, exact fibers, punctured and mixed-latitude geometry; pointwise normalization'),
        ('dim87-89-hexagonal-phase-unions',[87,88,89],[('verify.py',)],'audited dense/phase inputs and exact independent union geometry'),
        ('dim79-86-norm10-triangle-layers',[79,80,81,82,83,84,85,86],[('verify.py',)],'exact local triangle duals and rational independence recurrence; published Gamma72 shell premises'),
        ('dim70-gamma72-d4-planar-heads',[70],[('verify.py',)],'exact profile geometry and source-bound direct population replay'),
        ('dim92-four-row-partition-heads',[92],[('verify.py',)],'independent ring fibers, sparse codes and cross-layer geometry'),
        ('dim92-two-alphabet-fibers',[92],[('verify.py',)],'independent ring fibers, sparse codes and cross-layer geometry'),
        ('dim94-95-e6-e7-head-exchange',[94,95],[('verify.py',)],'exact E6 and mixed E7 head audit with inherited parent and augmentation replay'),
        ('dim93-96-e7-rs-root-augmentation',[93,94,95,96],[('verify.py',)],'complete E7, RS and root augmentation audit with inherited parent replay'),
        ('dim93-96-three-crosspolytope-alphabets',[93,94,95,96],[('verify.py',)],'exact crosspolytope/root-head geometry, ring fibers and full parent minimum replay'),
        ('dim91-92-direct-latitude-layers',[91,92],[('verify.py',)],'exact linear phase enumeration, outer membership and signed-grid latitude geometry'),
        ('dim90-92-hexagonal-phase-layers',[90,91,92],[('verify.py',)],'all phase pairs, explicit outer membership, exact block geometry and complements; published minimum15 parents'),
        ('dim68-91-lattice-code-continuation', [68,69,71,87,88,89,90,91], [('verify.py',)], 'exact rational shell/head geometry, generator ranks and sparse counts; published minimum and design inputs retained'),
        ('dim28-takhanov-root-exchange', [28], [('verify.py',), ('negative_controls.py',)],
         'complete exact geometry for 223528 points, pinned Takhanov source and independent integer exchange'),
        ('dim26-ambient-guard-rebuild', [26], [('verify.py',)], 'exact ray exchange against pinned source; optional full all-pairs check'),
        ('dim26-section-rational-kernel', [26], [('verify.py',)], 'exact section replay and rational kernel; optional full exterior pair check'),
        ('dim33-joint-signed-refill', [33], [('verify.py',)], 'complete exact pair-category geometry and optional expanded replay'),
        ('dim33-octad-switches', [33], [('verify.py',), ('audit.py',)], 'two octad swaps, 32 new stars and all independent signed geometry'),
        ('dim34-octad-switches', [34], [('verify.py',), ('audit.py',)], 'complete support and discrete geometry, exact rank and uniqueness of all 391,004 integer rows'),
        ('dim89-two-color-latitudes', [89], [('verify.py',)], '14 Z8 fibers, exact individual-radius geometry and sparse replay'),
        ('dim92-96-shifted-dodecacode-outer-extension', list(range(92, 97)), [('verify_shifted.py',)], 'exhaustive outer pairs and independently enumerated quotient cosets'),
        ('dim89-mixed-matching-rows', [89], [('verify.py',)], 'exact matching tags and inner codes across four radii'),
        ('dim88-89-signed-row-designs', [88, 89], [('verify.py',)], 'exact signed plane supports and row-code interfaces'),
        ('dim88-full-pless-chord-marks', [88], [('verify.py',)], 'exact Pless census and QR chord rank'),
        ('dim88-89-golay-variable-punctures', [88, 89], [('verify.py',)], 'variable-puncture Golay supports: exact replay'),
        ('dim92-96-flat-rs-layers', list(range(92, 97)), [('verify_flat.py',)], 'flat Reed–Solomon layers: exact replay'),
        ('dim61-66-nonary-affine-caps', list(range(61, 67)), [('verify.py',)], 'signed nine-support affine caps and exact parent compatibility'),
        ('dim95-e7-108-heads', [95], [('verify.py',)], '108 Gram-dominated E7 heads and inherited sparse layers'),
        ('dim92-z8-variable-radius-heads', [92], [('verify_flat.py',)], 'variable-radius fibers, retained sparse layer and hexacode appendix'),
        ('dim93-z8-variable-radius-heads', [93], [('verify_flat.py',)], 'variable-radius fibers, retained sparse layer and hexacode appendix'),
        ('dim92-z8-variable-radius-heads-continuation', [92], [('verify_flat.py',)], 'larger mixed-radius Z8 fibers, sparse and hexacode layers'),
        ('dim93-z8-variable-radius-heads-continuation', [93], [('verify_flat.py',)], 'larger mixed-radius Z8 fibers, sparse and hexacode layers'),
        ('dim91-z8-asymmetric-planes', [91], [('verify_flat.py',)], '24 asymmetric head planes with Golay and hexacode layers'),
        ('dim61-62-omitted-fibre-spikes', [61,62], [('verify.py',)], 'exact omitted-fibre code and weighted angular replay'),
        ('dim62-coordinate-weighted-distance', [62], [('verify.py',)], 'exact weighted distances and translated occupancy'),
        ('dim61-62-marked-caps', [61,62], [('verify.py',)], 'exact marked capsule phases and pinned support exchange'),
        ('dim63-balanced-nine-refill', [63], [('verify.py',), ('audit.py',)], 'exact balanced signed nine-support refill'),
        ('dim63-64-dense-owner-clones', [63,64], [('verify.py',)], 'exact cyclic-owner multiple spike replacement and pinned phases'),
        ('dim63-64-mixed-depth-clones', [63,64], [('verify.py',)], 'exact mixed-depth cyclic-owner clone trades'),
        ('dim65-mixed-depth-transfer', [65], [('verify.py',)], 'exact BCH-aligned mixed-depth clone transfer'),
        ('dim66-67-mixed-depth-transfer', [66, 67], [('verify.py',)], 'exact 66–67D mixed-depth clone transfer'),
        ('dim63-67-gf8-norm-poles', [63,64,65,66,67], [('verify.py',)], 'exact exterior BCH norm simplex pole exchange and balance'),
        ('dim66-67-netto-signed-trades', [66,67], [('verify.py',)], 'signed triple and nine-support phase replay on the exterior-cap stock'),
        ('dim65-67-bch-exterior-caps', [65,66,67], [('verify.py',)], 'exact BCH codes, geometric interfaces and inherited stock'),
        ('dim66-67-kerdock-axis-owners', [66,67], [('verify.py',), ('owner_caps.py',)], 'exact construction replay'),
        ('dim94-95-mixed-triality', [94,95], [('verify.py',)], 'mixed triality angles and actual physical groups'),
        ('dim94-95-matching-row-append', [94,95], [('verify.py',)], 'exact matching-frame append and inherited interfaces'),
        ('dim96-mixed-triality-six-rows', [96], [('verify.py',)], 'exact mixed axial and flat parity interfaces'),
        ('dim96-affine-phase-projections', [96], [('verify.py',)], 'exact affine projections and mixed interfaces'),
        ('dim96-partial-triality-fibres', [96], [('verify.py',)], 'exact partial axis words and mixed interfaces'),
        ('dim89-96-rs-axis-code-repack', [89, 91, 92, 93, 94, 95, 96], [('verify.py',)], 'exact restricted Reed–Solomon axis repack'),
        ('dim94-96-post-rs-partial-fibres', [94, 95, 96], [('verify.py',)], 'exact post-RS partial-fibre repack'),
        ('dim96-joint-dodecad-fibres', [96], [('verify.py',)], 'exact joint dodecad axis and sign append'),
        ('dim96-adapted-dodecad-fibres', [96], [('verify.py',)], 'exact adapted dodecad sign kernels'),
        ('dim96-mixed-tetrad-axis-sign-fibres', [96], [('verify.py',)], 'exact mixed-tetrad axis and sign fibres'),
        ('dim96-mixed-tetrad-row-alphabet-repack', [96], [('verify.py',)], 'exact mixed-tetrad row-alphabet repack'),
        ('dim94-95-adapted-dodecad-fibres', [94,95], [('verify.py',)], 'exact adapted dodecad sign fibres in 94–95D'),
        ('dim94-95-coordinate-aligned-dodecad-fibres', [94,95], [('verify.py',)], 'exact coordinate-aligned dodecad fibres in 94–95D'),
        ('dim94-95-mixed-tetrad-axis-sign-fibres', [94,95], [('verify.py',)], 'exact mixed-tetrad axis and sign fibres in 94–95D'),
        ('dim91-93-complementary-parity-steiner-append', [91,92,93], [('verify.py',)], 'exact complementary parity Steiner append in 91–93D'),
        ('dim91-92-anisotropic-three-row', [91,92], [('verify.py',)], 'exact anisotropic three-row triality append'),
        ('dim91-93-nonsteiner-triality-append', [91,92,93], [('verify.py',)], 'exact non-Steiner triality append in 91–93D'),
        ('dim62-partial-nonary-refill', [62], [('verify.py',)], 'partial nonary sign refill'),
        ('dim71-gamma72-single-block-refill', [71], [('verify.py',)], 'single-block shell refill'),
        ('dim77-84-gamma72-half-root-shells', list(range(77, 85)), [('verify.py',)], 'half-root construction with exact convolved contact counts'),
        ('dim73-82-gamma72-depth6-lattice', list(range(73, 83)), [('verify.py',)], 'explicit depth-six lattice with exact contact count'),
        ('dim93-anisotropic-three-row-transfer', [93], [('verify.py',)], 'exact anisotropic 93D transfer'),
        ('dim93-z8-long-radius-shell', [93], [('verify.py',)], 'exact 93D long-shell cosets and retained predecessor'),
        ('dim94-96-hexary-parity-packing', [94,95,96], [('verify.py',)], 'exact construction replay'),
        ('dim65-dg-dense-owners', [65], [('verify.py',)], 'exact delsarte–goethals dense owners'),
        ('dim66-tail-signed-nine-refill', [66], [('verify.py',), ('audit.py',)], 'exact signed tail-support netto exchange'),
        ('dim64-65-partial-nonary-signs', [64, 65], [('verify.py',)], 'exact signed partial nonary fibers'),
        ('dim67-signed-nine-refill', [67], [('verify.py',), ('audit.py',)], 'exact and independent signed Netto exchange replay'),
        ('dim70-gamma72-a2-fibers', [70], [('verify.py',)], 'direct Gamma72 A2 fiber counts and projected geometry'),
        ('dim70-gamma72-alternate-a2-normals', [70], [('verify.py',)], 'alternate Γ72 A2 normal embedding'),
        ('dim70-gamma72-mixed-a2-normals', [70], [('verify.py',)], 'exact mixed A2 link and harmonic counts'),
        ('dim77-85-delta-marginal', list(range(77, 86)), [('verify.py',)], 'exact three-marginal shell and graph certificate'),
        ('dim74-85-gamma72-harmonic-latitudes', list(range(74, 86)), [('verify.py',)], 'exact harmonic theta shell and graph certificate'),
        ('dim74-85-gamma72-rooted-exchange', list(range(74, 86)), [('verify.py',)], 'exact rooted shell profile exchange and graph certificate'),
        ('dim74-85-gamma72-fine-recurrence', list(range(74, 86)), [('verify.py',)], 'finer exact evaluation of the rooted graph bound'),
        ('dim76-85-mixed-shape-norm10', [76,77,78,79,80,81,82,83,84,85], [('verify.py',)], 'exact shell moments and shaped latitude graph duals'),
        ('dim86-87-90-rotated-plane-trades', [86,87,90], [('verify.py',)], 'exact angular plane trades on pinned Steiner designs'),
        ('dim86-87-remarked-square', [86,87], [('verify.py',)], 'exact marked projection and Steiner square and root layers'),
        ('dim75-76-oriented-norm10-latitudes', [75,76], [('verify.py',)], 'exact polyhedral angles and oriented shell triangle duals'),
        ('dim88-axial-pless', [88], [('verify.py',)], 'shortened QR48 and Pless with induced square and D88 layers'),
        ('dim86-87-axial-pless', [86, 87], [('verify.py',)], 'marked QR48 projection, axial Pless orbit and phase replay'),
        ('dim86-87-ternary-chord-sections', [86, 87], [('verify.py',)], 'QR48 chord sections, Pless phases and E8 poles: exact replay'),
        ('dim91-93-triality-matching-transfer', [91,92,93], [('verify.py',)], 'exact triality and matching fabric, retained flat interfaces'),
        ('dim91-93-flat-parity-extensions', [91, 92, 93], [('verify.py',)], 'flat six-/seven-row parity layers: exact replay'),
        ('dim94-96-bch-flat-phase', [94, 95, 96], [('verify.py',)], 'BCH flat syndrome gluing: exact replay'),
        ('dim94-96-bch-paired-group-append', [94, 95, 96], [('verify.py',)], 'paired physical groups and exact BCH coset phase replay'),
        ('dim35-joint-star-root', [35], [('verify.py',)], 'exact replay of 415360 directions with joint signed-star and root repacking'),
        ('dim35-octad-switches', [35], [('verify.py',), ('audit.py',)], 'seven octad switches and exact signed star/root replay'),
        ('dim35-shared-root-heads', [35], [('verify.py',)], 'exact signed-layer and shared-root checks plus independent coordinate expansion for all 67258188 changed/anchor products'),
        ('dim35-dense-pair-splits', [35], [('verify.py',)], 'pinned source reconstruction, exact inherited layer geometry and all changed interactions'),
        ('dim29-even-grid-exchange', [29], [('verify.py',)], 'exact integer exchange replay for 232157 points; --full independently checks all final pairs'),
        ('dim29-takhanov-auxiliary-exchange', [29], [('verify.py',)],
         'complete exact geometry for 232154 points and the pinned 22-for-21 exchange'),
        ('dim28-31-quaternary-frames', [28, 31], [('verify.py',)], 'quaternary frames and complete exact pair geometry for 224656 and 251942 points'),
        ('dim29-30-frame-exchanges', [29, 30], [('verify.py',)], 'exact geometry and signed integer exchanges for 232515 and 249336 points'),
        ('dim31-mixed-heads', [31], [('verify.py',)], 'exact geometry and signed integer exchange for 251600 points'),
        ('dim29-31-antipodal-recombination', [29, 30, 31], [('verify.py',)],
         'complete exact geometry and signed-int64 delta checks for 232272, 248508 and 251536 points'),
        ('dim30-row-midpoint-packing', [30], [('verify.py',)],
         'complete exact geometry for 248506 points and the signed-integer midpoint exchange'),
        ('dim30-reflected-certificate-unions', [30], [('verify.py',)],
         'complete exact geometry for 248416 points and the 456-for-391 signed-int64 exchange'),
        ('dim30-contact-sum-exchanges', [30], [('verify.py',)],
         'complete exact geometry for 248351 points, pinned exchange and separate signed-int64 changed pairs'),
        ('dim30-31-midpoint-exchanges', [30, 31], [('verify.py',)],
         'complete exact geometry for 248289 and 251524 points, pinned source exchanges and independent signed-int64 changed pairs'),
        ('dim30-certificate-unions', [30], [('verify.py',), ('negative_controls.py',)],
         'complete exact geometry of 248212 points and 30804474366 unordered pairs; pinned 52-for-20 exchange and separate integer delta checks'),
        ('dim26-27-radical-orbits', [26,27], [('verify.py',), ('negative_controls.py',)],
         'complete exact geometry of 201188 and 209884 points, all 20238205078 and 22025541786 unordered pairs; independent integer exchanges and semantic rejection controls'),
        ('dim61-62-66-affine-reconstruction', [61,62,66], [('verify.py',), ('verify.py', '--independent')], 'exact new affine classes, all affected support pairs, independent brute-force kernels and direct sign-pair replay; unchanged layers use parent package'),
        ('dim63-65-affine-reconstruction', [63,64,65], [('verify.py',), ('section63.py',), ('audit/audit.py',), ('audit/section_audit.py',)], 'exact affine sign classes and explicit relabeled 63D section; independent replay plus retained parent geometry'),
        ('dim29-30-native-partial-design', [29], [('verify.py',), ('negative_controls.py',), ('independent29/audit.py',), ('independent30/audit.py',)],
         'native partial-design recipe, exact source/delta reconstruction and complete final geometry for231814 and248180 points; retained historical proofs remain available'),
        ('dim31-annealed-design', [31], [('verify.py',)],
         'complete exact geometry for all 251420 points; exact int32 exchange with 2218 additions and 2052 removals from251254; historical packages retained'),
        ('dim30-bw14-module', [30], [('verify.py',)],
         'complete exact geometry for all 248020 points; separate integer Barnes-Wall reconstruction, pinned-source exchange and every inserted pair; four malformed-input controls'),
        ('dim36-ct-triangle-refill', [36], [('verify.py',), ('verify_expanded.py',)], 'exact Coxeter-Todd triangle switches and phase refill, with explicit changed-point pairs'),
        ('dim36-ct-nonlocal', [36], [('verify.py',), ('verify_independent.py',)], 'complete Coxeter-Todd phase layer and all coset pairs'),
        ('dim38-qr-octad-switches', [38], [('verify.py',), ('audit.py',)], 'ten verified octad switches, 288 stars, 240 root deletions and unchanged QR fibres'),
        ('dim38-qr-star-trades', [38], [('verify.py',), ('audit.py',)], '144 explicit stars with 128 root deletions'),
        ('dim38-qr-free-offsets', [38], [('verify.py',), ('audit.py',)], '31 full QR fibres with independently optimized offsets and two retained sparse layers'),
        ('dim37-qr-flat-repack', [37], [('verify.py',)], 'exact signed 12-flat repacking on the verified radical-family predecessor'),
        ('dim37-qr-radical-families', [37], [('verify.py',), ('audit.py',)], '168 radical families, exact affected geometry and explicit 57,797,376 radical pairs'),
        ('dim37-qr-shared-stars', [37], [('verify.py',), ('audit.py',), ('audit_six.py',)], 'exact sparse geometry, shared signed-root accounting, and radical-layer replay'),
        ('dim37-38-qr-merge', [37,38], [('verify.py',), ('audit.py',)], 'exact integer dense compression, projective octads and sparse cross products'),
        ('dim36-37-ct-cell-rebuild', [36,37], [('verify.py',), ('audit.py',)], 'complete exact Coxeter-Todd short-shell, equator coset and two-sided latitude geometry'),
        ('dim36-37-orbit-exchange', [36,37], [('verify.py',), ('rejection_controls.py',)],
         'fresh exact Coxeter-Todd source replay and all replacement interactions; no floating-point angle tolerance'),
        ('dim61-67-compatible-sign-families', [67], [('verify.py',), ('rejection_controls.py',)],
         'fresh exact compatible-support, sign-family, code and layer replay with malformed-input controls'),
        ('dim68-69-gamma72-extended-moments', [68,69], [('verify.py','--enumerate'), ('verify_independent.py',), ('rejection_controls.py',)],
         'two independent exact D7 profile/population and geometry proofs; published Gamma72 inputs, finite orientation existence and two 69D poles; no ambient shell enumeration'),
        ('dim28-29-november-sextets', [28], [('verify.py',)], 'complete exact integer geometry with no tolerance; independent direct-int64 inserted pairs and pinned source reconstruction; no inherited geometry assumptions'),
        ('dim49-60-p48-pointwise-refill', list(range(49,61)), [('verify.py',)], 'two exact head proofs; every added pair and full-coordinate ownership; complete direction and pole checks; published P48 minimum/population'),
        ('dim54-59-p48-coverage', list(range(54,60)), [('verify.py',)], 'exact root/quadratic tails, 7783-line base, class isometries and full-coordinate disjointness; published P48 minimum/population'),
        ('dim60-antipodal840-lift', [60], [('verify.py',)], 'exact 840-direction and 841-pole pairs, 7783-line base, 420 isometries and full-coordinate disjointness; inherited published P48 minimum and shell population'),
        ('dim31-latitude-contact-exchange', [31], [('verify.py',)], 'two independent complete pair enumerations: bounded exact integer BLAS and direct integer all-pairs without antipodal compression; full reconstruction and rejection controls; no inherited geometric assumptions'),
        ('dim27-31-algebraic-completion', [27,31], [('verify.py',)], 'all norms, distinctness and unordered pairs in complete explicit coordinates; independent direct-int64 changed pairs; no lattice or population assumptions'),
        ('dim27-31-joint-refills', [27, 28, 29, 30, 31], [('verify.py',)], 'all norms and all unordered point pairs; bounded exact integer BLAS and separate direct-int64 checks of every inserted point'),
        ('dim26-30-asymmetric-exchanges', [26, 28, 29, 30], [('verify.py',)], 'complete explicit integer codes; exact opposite-pair and unpaired-point checks cover every unordered pair'),
        ('dim27-quadratic-normal-module', [27], [('verify.py',)], 'complete quadratic coordinates; all 5491467600 distinct antipodal-line pairs checked exactly without baseline assumptions'),
        ('dim31-normal-module-exchange', [31], [('verify.py',)], 'complete explicit integer coordinates; all 7881966235 distinct antipodal-line pairs checked without baseline assumptions'),
        ('dim18-bent-hexagon', [18], [('verify18.py',)], ''),
        ('dim32-35-signed-layers', [32, 33, 34, 35], [('verify.py',)], 'two independent exact representations; full dense-code enumeration and every exceptional pair type'),
        ('dim25-point-split', [25], [('verify.py',), ('self_test.py',)], 'independently rebuilt Golay/Leech shell; complete exact pair coverage with explicit shell and circle lemmas, integer intervals and exact biquadratic signs; seven corruption controls'),
        ('dim25-critical-cluster', [25], [('verify.py',), ('self_test.py',)], 'independently rebuilt Golay/Leech shell; complete exact pair coverage with rational conic contact preservation, integer intervals and exact biquadratic signs; seven corruption controls'),
        ('dim25-collective-deformation', [25], [('verify.py',)], ''),
        ('dim31-dual-centres', [31], [('verify.py',)], ''),
        ('dim39-qr-three-coordinate-heads', [39], [('verify.py',)], 'exact quotient distances and projected sparse signs'),
        ('dim39-qr-pentapolar', [39], [('verify.py',)], 'exact Hamming quotient and rational head checks'),
        ('dim40-qr-central-split', [40], [('verify.py',)], 'full QR48 Gray replay and exact surd layer inequalities; Smart support input independently checked and pinned'),
        ('dim40-p48q-affine-refill', [40], [('verify.py',)], 'fresh lattice and affine-core enumeration with exact cross-layer products'),
        ('dim40-affine-centre-refill', [40], [('verify.py',), ('verify_expanded.py',)], 'exact gluing and refill, with a fresh affine-core enumeration and direct cross-layer pairs'),
        ('dim40-affine-shells', [40], [('verify.py',)], ''),

        ('dim26-31-residual-completions', [26,27,28,29,30,31], [('verify.py',)], 'full independent coordinate replays and self-contained shell lemma; exact quadratic fields in 30D/31D'),
        ('dim26-27-midpoint-replacements', [26, 27], [('verify.py',)], ''),
        ('dim28-joint-leech-layers', [28], [('verify.py',)], ''),
        ('dim29-30-midpoint-replacements', [29, 30], [('verify.py',)], ''),
        ('dim36-37-coxeter-todd', [36, 37], [('verify.py',)], ''),
        ('dim38-triangle-hamming', [38], [('verify.py',), ('audit.py',)], '768 triangular Hamming points, exact geometry with the pinned 38D parent'),
        ('dim38-joint-latitudes', [38], [('verify.py',)], ''),
        ('dim39-deformed-orbits', [39], [('verify.py',)], ''),
        ('dim41-43-affine-sections', [41, 42, 43], [('verify.py',)], 'fresh counts for every affine shell and exact integer angle checks'),
        ('dim44-d4-section', [44], [('verify.py',)], 'exact shell counts by spherical moments and certified class distances'),
        ('dim45-p48n-d4-heads', [45], [('verify.py', '--moments')], 'exact projected counts and relative angles; inherits the certified minimum-six lattice'),
        ('dim41-46-p48-heads', [46], [('verify.py',)],
         'inherited body populations; the latest large shells are not all freshly enumerated'),
        ('dim49-joint-signed-exchange', [49], [('final.py',)], 'complete exact final signed class and inherited mother-shell geometry'),
        ('dim54-60-p48-tail-antipodes', [60], [('verify.py',)], 'exact tail pairs and ownership; inherited unchanged signed P48 configuration'),
        ('dim50-59-p48-joint-transport', [50,51,52,53,54,55,56,57,58,59], [('verify.py',)], 'exact changed pairs and signed ownership; inherits unchanged predecessor'),
        ('dim50-60-p48-global-owner-refill', [50,51,52,53,54,55,56,57,58,59,60], [('verify.py',)], 'exact changed-pair comparisons, global signed ownership and composed tail geometry'),
        ('dim60-p48-n12-blockers', [60], [('audit_angles.py',)], 'exact norm-12 paired layer, old label permutation and the integer shared-blocker charge'),
        ('dim60-p48-frame48-tail', [60], [('audit_angles.py',)], 'literal frame, signed tail angles and conservative exact owner charge'),
        ('dim62-67-rm2-cubic-cosets', [62,63,64,65,66,67], [('verify.py',)], 'two exact minimum-distance enumerators and inherited sparse geometry'),
        ('dim62-67-rm2-selfsparse', [62,63,64,65,66,67], [('verify.py',)], 'two code reconstructions, exact sections and tagged supports'),
        ('dim59-p48-frame-cube', [59], [('verify.py',)], 'exact Pless head checks, removal counts and variable-radius tails'),
        ('dim59-p48-pure94', [59], [('verify.py',)], 'pure-tail separation and exact pole deletion accounting'),
        ('dim59-p48-signed101', [59], [('verify.py',)], 'verify.py: exact signed pure-tail separation and inherited interfaces'),
        ('dim63-66-internal-tags-bch', [63,64,65,66], [('verify.py',)], 'internal supports, exact section and BCH polar gates'),
        ('dim77-84-gamma72-half-root-rephased', [77,78,79,80,81,82,83,84], [('verify.py',)], 'exact half-root phase replacement and append geometry'),
        ('dim79-84-gamma72-half-root-appends', [79,80,81,82,83,84], [('verify.py',)], 'exact rational append gates, pinned half-root source checks'),
        ('dim65-68-complete-hyperplane-atlas', [65,66,67,68], [('verify.py',)], 'all affine hyperplanes, phase compatibility and four-site stock'),
        ('dim36-ct-pocket-trade', [36], [('verify.py',)], 'verify.py: exact root-phase pocket trades and Gram replay'),
        ('dim65-optimal-quadruple-layer', [65], [('verify.py',)], 'verify.py: exact composition with cited quadruple packing theorem'),
        ('dim80-gamma72-partial-fibres', [80], [('verify.py',)], 'verify.py: exact partial-shell clipping in seven charts'),
        ('dim81-82-gamma72-clipped-sidecars', [81,82], [('verify.py',)], 'verify.py: exact A1/A2 sidecar fibres and inherited shell'),
        ('dim82-84-gamma72-full-sidecar', [82,83,84], [('verify.py',)], 'verify.py: exact cross-chart short shells and D4 sidecar'),
        ('dim36-ct-joint-relocation', [36], [('verify.py',)], 'verify.py: exact joint CT trine relocations and Gram replay'),
        ('dim36-ct-multicell-fibres', [36], [('verify.py',)], 'verify.py: exact CT multicell and lifted-fibre reconstruction'),
        ('dim36-ct-whole-cell-response', [36], [('verify.py',)], 'verify.py: exact CT whole-cell and heavy-fibre reconstruction'),
        ('dim62-single-mark-square', [62,63], [('verify.py',)], 'verify.py: exact RM2 parity, shortened Hamming signs and redirected roots'),
        ('dim81-85-gamma72-apn-multipartite', [81,82,83,84,85], [('verify.py',)], 'verify.py: exact APN vertex labels, depth-six and singleton clipping'),
        ('dim62-63-guarded-rephase', [62,63], [('verify.py',)], 'verify.py: exact support overlap and simultaneous affine guard parities'),
        ('dim77-80-gamma72-apn-coupled-tails', [77,78,79,80], [('verify.py',)], 'verify.py: exact full root and B-only tails, coupled singleton contacts'),
        ('dim81-85-gamma72-apn-complete-dm', [81,82,83,84,85], [('verify.py',)], 'verify.py: exact full D-type root and horizontal contact shell replay'),
        ('dim81-84-antipodal-tail-codes', [81,84], [('verify.py',)], 'verify.py: exact antipodal tail Grams and coupled profile replay'),
        ('dim84-85-gamma72-norm4-tail-weave', [84,85], [('verify.py',)], 'verify.py: exact signed Γ72 packet and orthogonal norm-four tail layers'),
        ('dim84-85-all-profiles-append', [84,85], [('verify.py',)], 'verify.py: exact profile intersections and triple component separation'),
        ('dim60-61-rm80-guard-transfer', [60,61], [('verify.py',)], 'verify.py: transferred supports, exact overlap tests and shared Hamming parities'),
        ('dim60-d4-affine-cube-fold', [60], [('verify.py',)], 'verify.py: exact D4 fold, sparse support guards and angular replay'),
        ('dim60-affine-translate-banks', [60], [('verify.py',)], 'verify.py: exact predecessor replay and 16 affine-translate Hamming sign banks'),
        ('dim60-joint-parity-banks', [60], [('verify.py',)], 'verify.py: exact predecessor replay, all support overlaps and joint Hamming phases'),
        ('dim60-61-dg-spike-banks', [60,61], [('verify.py',)], 'verify.py: exact DG spike angles and affine-prefix counts'),
        ('dim61-joint-hamming-transfer', [61], [('verify.py',)], 'verify.py: pinned predecessor, exact 61D sign phases and every new support overlap'),
        ('dim85-gamma72-signed-apron', [85], [('verify.py',)], 'verify.py: exact signed Γ72 and Zinoviev–Ericson tail packets'),
        ('dim85-gamma72-ze99-tail', [85], [('verify.py',)], 'verify.py: exact algebraic tail Gram and full horizontal profile replay'),
        ('dim64-65-dg-split-amplitudes', [64,65], [('verify.py',)], 'verify.py: exact dense replacements and rephased support guards'),
        ('dim65-68-dg-retained-atlas', [65,66,67,68], [('verify.py',)], 'verify.py: atlas compatibility and rephased support guards'),
        ('dim82-83-gamma72-antipodal-tails', [82,83], [('verify.py',)], 'verify.py: exact algebraic tail Gram and all three horizontal profile replays'),
        ('dim82-83-gamma72-signed-apron', [82,83], [('verify.py',)], 'verify.py: exact signed norm-4+8 packet replacement and counts'),
        ('dim82-83-gamma72-signed-packets', [82,83], [('verify.py',)], 'verify.py: exact signed-tail Gram and horizontal packet replay'),
        ('dim65-68-dg-diagonal-triples', [65,66,67,68], [('verify.py',)], 'verify.py: exact tagged-bank parity, atlas refill, and diagonal-profile gates'),
        ('dim68-outer-signed-banks', [68], [('verify.py',)], 'exact outer sparse support and pointwise atlas angles'),
        ('dim67-68-expanded-hyperplane-palette', [67, 68], [('verify.py',)], 'exact angular replay of the enlarged hyperplane atlas and rephased sparse banks'),
        ('dim36-ct-rotation-exchange', [36], [('verify.py',)], 'exact integer Gram products for the Coxeter–Todd rotation delta'),
        ('dim38-joint-sparse-continuation', [38], [('verify.py',)], 'exact octad, star and root layer replay'),
        ('dim66-68-dg-rephased-banks', [66,67,68], [('verify.py',)], 'verify.py: simultaneous sign guards and exact DG tail clearances'),
        ('dim66-68-dg-d4-tail-donors', [66,67,68], [('verify.py',)], 'verify.py: exact cubic, sparse parity and atlas clearance'),
        ('dim65-dg-three-site-donors', [65], [('verify.py',)], 'verify.py: exact three-site donor geometry and inherited rephased support guards'),
        ('dim86-90-qr-pless-phase7906', [86,87,88,90], [('verify.py',)], 'verify.py: all ternary phase pairs, exact mixed-layer gates and pinned counts'),
        ('dim62-dg-three-prefixes', [62], [('verify.py',)], 'verify.py: exact three-prefix angular and parity gates'),
        ('dim62-63-dg-spike-banks', [62,63], [('verify.py',)], 'verify.py: exact cubic-class spike geometry and short-guard bank overlaps'),
        ('dim62-two-mark-diagonals', [62], [('verify.py',)], 'verify.py: exact head geometry and simultaneous parity constraints'),
        ('dim85-shared-phase-refill', [85], [('verify.py',)], 'verify.py: exact shared phase occupancy and separation'),
        ('dim60-61-rm80-puncture', [60,61], [('verify_extra.py',), ('verify.py',), ('verify_independent.py',)], 'verify_extra.py: exact simultaneous rephasing and dense–sparse contact gates'),
        ('dim36-ct-neutral-reheat', [36], [('verify.py',)], 'verify.py: exact Coxeter–Todd whole-cell perturbation and vertex delta'),
        ('dim82-85-bw16-tail-sections', [82,83,85], [('verify.py',)], 'verify.py: exact Barnes–Wall-type tail sections and coupled profile replay'),
        ('dim81-85-gamma72-half-sign', [77,78,79,80,81,82,83,84,85], [('verify77.py',), ('verify.py',)], 'verify.py and verify77.py: exact half-sign and contact-graph replay'),
        ('dim81-85-gamma72-norm4-layer', [81,82,83,84,85], [('verify.py',)], 'verify.py: exact norm-four B-only phases and pure eight-set tails'),
        ('dim77-79-gamma72-clipped-fibres', [77,78,79], [('verify.py',)], 'verify.py: exact D5, E6 and E7 partial-shell clipping'),
        ('dim65-66-grouped-four-site-designs', [65,66], [('verify.py',)], 'Grouped four-site designs, exact predecessor replays'),
        ('dim66-68-nested-affine-face-trades', [66,67,68], [('verify.py',)], 'all signed affine-face trades, exact predecessor replay'),
        ('dim36-ct-double-trine', [36], [('verify.py',)], 'exact direct Gram products and complete trine count'),
        ('dim77-79-gamma72-seven-charts', [77,78,79], [('verify.py',)], 'automorphism transported Γ72 phase vectors over exact tail roots'),
        ('dim63-68-affine-hyperplane-heads', [63,64,65,66,67,68], [('verify.py',)], 'exact affine hyperplanes, 24-cell heads, signed shelves and mixed polar heights'),
        ('dim63-67-signed-overlap', [63,64,65,66,67], [('verify.py',)], 'exact shared-parity sparse supports and polar gates'),
        ('dim66-67-rm2-axial-weight12', [66,67], [('verify.py',)], 'exact shifted weight-12 support overlaps and axial angles'),
        ('dim65-rm2-polar-lift', [65], [('verify.py',)], 'alternating-checksum subcode and exact normalized polar distances'),
        ('dim49-60-p48-signed-refill', [50,51,52,53,54,56,57,58,59], [('verify.py',)],
         'complete signed class geometry, ownership and tails; published P48 minimum and shell population'),
        ('dim49-63-p48-caps', list(range(49, 61)),
         [('verify_october.py',), ('scripts/verify_capdirs.py',)], ''),
        ('dim61-68-95-96-code-layers', [61, 62, 63, 95, 96], [('verify.py',)], ''),
        ('dim64-65-signed-parity', [64, 65], [('verify.py',)], ''),
        ('dim61-68-95-96-code-layers', [66, 67, 68], [('verify.py',)],
         'the default replay reads the saved [73,36,16] distance report; --sota also enumerates all words'),
        ('dim69-gamma72-head-compression', [69], [('rejection_controls.py',)],
         'two exact population/geometry proofs with published Gamma72 premises; favorable orientation exists, no full shell enumeration'),
        ('dim68-69-gamma72-cross-sections', [69],
         [('scripts/verify69.py',), ('scripts/recheck_cert.py',)],
         'geometry replay plus an independent LP-certificate replay; recheck_cert also covers dimensions 68 and 70'),
        ('dim70-71-gamma72-cross-sections', [70, 71], [('derive.py',)], ''),
        ('dim73-88-gamma72-cosets', [73], [('verify73.py',)],
         'completed half-coset minimum, cap surgery, all refilled norm-ten heads in two exact arithmetics and non-lattice witness; published Gamma72 parent facts'),
        ('dim73-88-gamma72-cosets', [77, 78, 79, 82, 83, 84, 85, 87], [('verify_norm10.py',)],
         'exact finite-graph existence proofs; published Gamma72 minimum and all-shell design theorem; no full selected head list'),
        ('dim73-88-gamma72-cosets', [74, 75, 76, 80, 81, 86], [('verify.py',)],
         'seed nearestness inherits 21 completed block-enumeration lists and their completion metadata'),
        ('dim88-96-z8-golay', list(range(88, 97)), [('verify.py',)],
         'published nonlinear parent; complete finite distance proof, both support representations and exact section counts; no full 2^37-word enumeration'),
        ('dim73-95-gamma72-caps', list(range(88, 95)),
         [('scripts/verify_symmetry.py', '--complete')],
         'all retained class geometry and disjointness, directions, partitions, poles and counts; CPU replay'),
    ]
    groups.extend((pkg, dims, [argv], label) for pkg, dims, argv, label in _CERTIFICATE_REPLAYS)
    records = _sota_records()
    # Retained historical routes may share dimensions with newer packages.
    # Coverage follows the current README package, and excludes surpassed rows.
    groups = [(package, [d for d in dimensions
                         if d in records and records[d][1] == package], commands, scope)
              for package, dimensions, commands, scope in groups]
    groups = [group for group in groups if group[1]]
    mapped = {}
    for package, dimensions, commands, scope in groups:
        for dimension in dimensions:
            if dimension in mapped:
                raise ValueError('two verification routes for dimension %d' % dimension)
            mapped[dimension] = package
    if set(records) != set(mapped):
        raise ValueError('SOTA coverage differs from README: missing %r, extra %r' % (
            sorted(set(records) - set(mapped)), sorted(set(mapped) - set(records))))
    if any(package != mapped[d] for d, (_, package) in records.items()):
        raise ValueError('SOTA package differs from its verification route')
    selected = {(os.path.basename(d), tuple(argv)): lab for lab, d, argv, _, _ in jobs}
    if results is not None:
        verdicts = {lab: verdict for verdict, lab, _ in results}
        audit_label = next(lab for lab, d, argv, _, _ in JOBS if d == HERE and argv == ['audit.py'])
        common_label = next(lab for lab, d, argv, _, _ in JOBS if os.path.basename(d) == 'common' and argv == ['capalgebra.py'])
    print('\nVerification scope for %d results labelled SOTA in README.md:' % len(records))
    for package, dimensions, commands, scope in groups:
        states = []
        for command in commands:
            lab = selected.get((package, command))
            if lab is None and command == ('verify.py',):
                lab = selected.get((package, ('verify.py', '--full-codes')))
            states.append('DEFERRED' if lab is None else
                          ('SELECTED' if results is None else verdicts.get(lab, 'DEFERRED')))
        if results is not None:
            states += [verdicts.get(audit_label, 'DEFERRED')]
            if package == 'dim49-63-p48-caps':
                states += [verdicts.get(common_label, 'DEFERRED')]
        state = next((s for s in ('FAIL', 'SKIP', 'DEFERRED', 'SAME') if s in states),
                     'SELECTED' if results is None else 'PASS')
        ds = ','.join(map(str, dimensions))
        print('  %-24s %-8s %s' % (ds, state, package))
        if scope:
            print('      %s' % scope)
    print('PASS covers the replay described above, with published parent lattice/code facts as inputs.')
    print('SAME reuses earlier checks after input hashing. DEFERRED and GAP are not fresh verification.')
    print('This profile does not check whether a later publication has surpassed a README record.')


# Third-party packages a run is allowed to be without.  A job that cannot import one of
# these has not failed, it has not run; anything else that fails to import HAS failed.
# This used to read `'ModuleNotFoundError' in out`, which also swallowed a module this
# repository owns: rename ers_exposure.py, leave an importer behind, and the job reported
# SKIP inside a run that reported 0 FAILED.  Name the module and check it against a list.
#
# sympy is used by paper/formulas.py in the fast set. python-flint is needed only
# by the optional original population replay in the full set. The repository also
# uses ortools, cvxpy, torch and triton,
# but only in scripts nothing here runs: the retired CP-SAT models and the GPU builders.
# Adding a name that no job can raise would read as coverage without being it, so a name
# belongs here when a job that needs it is registered, and not before.
OPTIONAL = ('sympy', 'flint')


def _absent_optional(out):
    """The optional package this output says is missing, or None."""
    for m in re.finditer(r"No module named '([^']+)'", out):
        top = m.group(1).split('.')[0]
        if top in OPTIONAL:
            return top
    return None



# ============================================================================================
# --changed: do not re-run a job whose inputs have not moved since it last passed
# ============================================================================================
# WHAT A JOB DEPENDS ON IS MEASURED, NOT DECLARED.  These scripts read across package
# boundaries -- dim68-69 reads dim73-95's Gram matrix, dim32-44-ers-audit reads RESULTS.md,
# dim49-63 reads a coordinate file from OUTSIDE the repository -- so a hand-written dependency
# list would be wrong the first time someone added a read.  Instead every child is run with
# PYTHONPATH pointing at a sitecustomize that installs sys.addaudithook and logs the path of
# every file the job opens.  That measured set, plus a digest of the job's own package tree
# (which catches files ADDED to it, not only files changed), is the key.
#
# A job with no measured set yet -- because it last passed before this mode existed -- may be
# skipped only when the digest of the WHOLE tree is unchanged.  Uncertainty always means run.

CACHE = os.path.join(HERE, '.run_all_cache.json')
_HOOK = r"""
import os, sys
_log = os.environ.get('RUNALL_OPENLOG')
if _log:
    try:
        _f = open(_log, 'a', buffering=1, encoding='utf-8', errors='replace')

        def _runall_hook(event, args):
            if event == 'open' and args and isinstance(args[0], str):
                try:
                    _f.write(os.path.abspath(args[0]) + '\n')
                except Exception:
                    pass
        sys.addaudithook(_runall_hook)
    except Exception:
        pass
"""
_SKIPDIR = ('__pycache__', '.git')


def _sha(path):
    h = hashlib.sha256()
    try:
        with open(path, 'rb') as fh:
            for blk in iter(lambda: fh.read(1 << 20), b''):
                h.update(blk)
    except OSError:
        return None
    return h.hexdigest()


def _tree_digest(root):
    """one digest over every file under root, names included, caches excluded"""
    h = hashlib.sha256()
    for dp, dn, fn in os.walk(root):
        dn[:] = sorted(d for d in dn if d not in _SKIPDIR)
        for f in sorted(fn):
            if f.endswith('.pyc') or f == os.path.basename(CACHE):
                continue
            p = os.path.join(dp, f)
            h.update(os.path.relpath(p, root).replace(os.sep, '/').encode('utf-8'))
            h.update((_sha(p) or 'gone').encode('ascii'))
    return h.hexdigest()


def _env_fingerprint():
    out = ['py%d.%d.%d' % sys.version_info[:3]]
    for m in ('numpy', 'scipy', 'sympy', 'ortools'):
        try:
            out.append('%s%s' % (m, __import__(m).__version__))
        except Exception:                                          # noqa: BLE001
            out.append('%s-' % m)
    return ' '.join(out)


def _load_cache():
    try:
        with open(CACHE, encoding='utf-8') as fh:
            c = json.load(fh)
        return c if isinstance(c, dict) else {}
    except Exception:                                              # noqa: BLE001
        return {}


def _save_cache(c):
    try:
        with open(CACHE, 'w', encoding='utf-8') as fh:
            json.dump(c, fh, indent=1, sort_keys=True)
    except OSError:
        pass


def _key(d, argv):
    return '%s | %s' % (os.path.relpath(d, HERE).replace(os.sep, '/'), ' '.join(argv))


def _unchanged(ent, d, envfp, gdig, selfcache):
    """(True, note) if this job's inputs have not moved since it passed"""
    if not ent or ent.get('status') != 'PASS':
        return False, ''
    if ent.get('env') != envfp:
        return False, ''
    deps = ent.get('deps')
    if deps is None:
        return (ent.get('tree') == gdig), 'tree'
    if d not in selfcache:
        selfcache[d] = _tree_digest(d)
    if ent.get('self') != selfcache[d]:
        return False, ''
    for rel, dig in deps.items():
        p = rel if os.path.isabs(rel) else os.path.join(HERE, rel)
        if _sha(p) != dig:
            return False, ''
    return True, '%d inputs' % len(deps)


def _hookdir():
    d = tempfile.mkdtemp(prefix='runall-hook-')
    with open(os.path.join(d, 'sitecustomize.py'), 'w', encoding='utf-8') as fh:
        fh.write(_HOOK)
    return d


def _traced_env(hookdir, logfile):
    e = dict(os.environ)
    e['RUNALL_OPENLOG'] = logfile
    pp = e.get('PYTHONPATH')
    e['PYTHONPATH'] = hookdir + (os.pathsep + pp if pp else '')
    return e


_PREFIXES = tuple(os.path.normcase(os.path.abspath(p))
                  for p in (sys.prefix, sys.base_prefix) if p)


def _source_of(p):
    """map <dir>/__pycache__/<mod>.cpython-39.pyc back to <dir>/<mod>.py, else p"""
    d, f = os.path.split(p)
    if os.path.basename(d) != '__pycache__' or not f.endswith('.pyc'):
        return p
    src = os.path.join(os.path.dirname(d), f.split('.')[0] + '.py')
    return src if os.path.isfile(src) else None


def _read_opens(logfile, limit=6000):
    """{path relative to HERE (or absolute if outside): digest}, or None if too many

    An import is recorded as the .pyc it actually read; that is mapped back to the source, so
    editing a module a job imports from ANOTHER package invalidates the entry.  Files under the
    interpreter and site-packages are dropped -- the environment fingerprint covers those, and
    they would swamp the list.
    """
    try:
        with open(logfile, encoding='utf-8', errors='replace') as fh:
            raw = {ln.strip() for ln in fh if ln.strip()}
    except OSError:
        return None
    out = {}
    for p in raw:
        p = _source_of(p)
        if not p or not os.path.isfile(p):
            continue
        ap = os.path.abspath(p)
        nc = os.path.normcase(ap)
        if nc.startswith(_PREFIXES) or 'site-packages' in nc or '__pycache__' in nc:
            continue
        if ap == CACHE or ap == os.path.abspath(logfile):
            continue
        try:
            rel = os.path.relpath(ap, HERE)
        except ValueError:
            rel = ap
        rel = ap if rel.startswith('..') else rel.replace(os.sep, '/')
        dg = _sha(ap)
        if dg:
            out[rel] = dg
        if len(out) > limit:
            return None
    return out


def main():
    full = '--full' in sys.argv
    sota = '--sota' in sys.argv
    quick = '--quick' in sys.argv
    if quick and not sota:
        print('--quick requires --sota; the ordinary suite is unchanged')
        return 2
    changed_only = '--changed' in sys.argv
    only = None
    if '--only' in sys.argv:
        i = sys.argv.index('--only')
        if i + 1 >= len(sys.argv):
            print("--only needs a substring to match against the label or the command")
            return 2
        only = sys.argv[i + 1].lower()
    jobs = _sota_jobs(quick) if sota else [j for j in JOBS if j[4] or full]
    if '--skip-paper' in sys.argv:
        jobs = [j for j in jobs if not j[0].startswith('paper:')]
    if '--repository-only' in sys.argv:
        jobs = [(lab, directory, argv + ['--repository-only'] if argv == ['audit.py'] else argv,
                 minutes, fast) for lab, directory, argv, minutes, fast in jobs]
    if only:
        jobs = [j for j in jobs if only in j[0].lower() or only in ' '.join(j[2]).lower()]
        if not jobs:
            print("--only %r matches no job; --list shows them all" % only)
            return 2
    if '--list' in sys.argv:
        for lab, d, argv, mins, fast in jobs:
            print("  %-58s ~%4.1f min   %s" % (lab, mins, ' '.join(argv)))
        print("")
        print("  %d scripts, about %.0f minutes" % (len(jobs), sum(j[3] for j in jobs)))
        if sota:
            _sota_coverage(jobs)
        return 0

    if sota:
        _sota_coverage(jobs)

    print("running %d scripts, roughly %.0f minutes%s%s"
          % (len(jobs), sum(j[3] for j in jobs), "" if full else "  (--full adds more)",
             "  [--changed: unchanged jobs are not re-run]" if changed_only else ""))
    print("=" * 92)
    results = []
    skipnote = {}
    cache = _load_cache()
    envfp = _env_fingerprint()
    selfcache = {}
    gdig = _tree_digest(HERE) if changed_only else None
    hookdir = _hookdir()
    logfile = os.path.join(hookdir, 'opens.log')
    same = []
    for lab, d, argv, mins, fast in jobs:
        t0 = time.time()
        sys.stdout.write("  %-62s " % lab[:62])
        sys.stdout.flush()
        if not os.path.isdir(d):
            print("%-5s %5s" % ("SKIP", "-"))
            results.append(("SKIP", lab, "directory not present: %s" % d))
            continue
        k = _key(d, argv)
        # Node subprocesses do not install the Python open-file tracing hook.
        if changed_only and not argv[0].endswith(('.cjs', '.mjs')):
            ok, note = _unchanged(cache.get(k), d, envfp, gdig, selfcache)
            if ok:
                print("%-5s %5s" % ("SAME", "-"))
                same.append((lab, cache[k].get('when', '?'), note))
                results.append(("SAME", lab, ""))
                continue
        try:
            if os.path.exists(logfile):
                os.remove(logfile)
        except OSError:
            pass
        try:
            executable = 'node' if argv[0].endswith(('.cjs', '.mjs')) else sys.executable
            p = subprocess.run([executable] + argv, cwd=d, stdout=subprocess.PIPE,
                               stderr=subprocess.STDOUT, env=_traced_env(hookdir, logfile))
            out = p.stdout.decode('utf-8', 'replace')
            rc = p.returncode
        except Exception as e:                                    # noqa: BLE001
            out, rc = str(e), 99
        el = time.time() - t0
        if rc == 0 and 'SKIP --' in out:
            # the script ran, found its input absent and checked nothing
            verdict = "SKIP"
        elif rc == 0:
            verdict = "PASS"
        elif _absent_optional(out):
            verdict = "SKIP"
            skipnote[lab] = "needs %s" % _absent_optional(out)
        else:
            verdict = "FAIL"
        print("%-5s %5.0fs" % (verdict, el))
        results.append((verdict, lab, out))
        if verdict == 'PASS':
            if d not in selfcache:
                selfcache[d] = _tree_digest(d)
            cache[k] = {'status': 'PASS', 'when': time.strftime('%Y-%m-%d %H:%M'),
                        'env': envfp, 'self': selfcache[d], 'deps': _read_opens(logfile),
                        'tree': None, 'seconds': round(el, 1)}
        else:
            cache.pop(k, None)
        # after EVERY job, not at the end: these runs get interrupted, and a run that banks
        # nothing when it is stopped at job 60 of 67 is the thing --changed exists to avoid
        _save_cache(cache)

    print("=" * 92)
    _save_cache(cache)
    bad = [r for r in results if r[0] == 'FAIL']
    skipped = [r for r in results if r[0] == 'SKIP']
    for v, lab, out in bad:
        print("")
        print("FAILED: %s" % lab)
        print("\n".join(out.rstrip().split("\n")[-25:]))
    for v, lab, out in skipped:
        print("skipped: %s%s"
              % (lab, "  -- %s" % skipnote[lab] if lab in skipnote else ""))
    if same:
        print("")
        print("NOT RE-RUN -- inputs unchanged since the run that passed them (--changed):")
        for lab, when, note in same:
            print("   %-62s  passed %s%s"
                  % (lab[:62], when, "  (%s)" % note if note else ""))
    print("")
    print("%d passed, %d unchanged, %d skipped, %d FAILED"
          % (len(results) - len(bad) - len(skipped) - len(same), len(same),
             len(skipped), len(bad)))
    if same and not bad:
        print("   -- that verdict covers %d of %d jobs; the other %d passed earlier and "
              "nothing they read has moved" % (len(results) - len(same), len(results), len(same)))
    if sota:
        _sota_coverage(jobs, results)
    return 1 if bad else 0


if __name__ == '__main__':
    raise SystemExit(main())

