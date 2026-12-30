#!/usr/bin/env python3
"""Consistency audit of every claim in this repository.

    python audit.py
    python audit.py --repository-only   # omit checks of the surrounding workspace

This does NOT re-prove anything -- each package's own script does that. What it does is
check that the claims are mutually consistent, agree with the published state of the art,
and respect the elementary facts that tau is non-decreasing and bounded above by the records
in higher dimensions. A construction can be individually correct and collectively wrong; this
catches the second kind of error, which is the kind that survives a careful reading.

Where a claim is cheap to recompute, it is recomputed here rather than quoted:

  * dimension 71 comes from theta.py, exactly, in a fraction of a second;
  * dimensions 49-63, 73-80 and 81-95 are recomputed from the shipped class-size tables;
  * the rest are quoted, each with the script that establishes it.

CHECKS
  1. every claim strictly exceeds the best previously published value in its dimension,
     with that value taken from common/published.py and never typed by hand;
  2. every claim in a dimension Cohn's table covers cites exactly Cohn's figure;
  3. the claims are monotone in the dimension, and no claim exceeds the best value known in
     ANY higher dimension -- including this repository's own claims;
  4. no claim merely reproduces a published or withdrawn construction, or falls
     short of its floor. A larger new construction in the same dimension is allowed.
     The historical records are ATTAINED, WITHDRAWN,
     SHORT and RECOVERED below, and the run prints their contents rather than this docstring
     repeating them -- which is how "69" stayed here after 69 left SHORT and became a claim;
  4b. every claim exceeds what the FULL Edel-Rains-Sloane chain reaches from published codes,
     via ers_exposure.best_chain, IMPORTED rather than copied.  Level 0 alone is not enough:
     dimensions 62 and 63 were once claimed AT level 0 while the chain (n,15,2) reached more,
     and the sweep knew while this audit did not.  Every chain input is a construction, so the
     floor is a LOWER bound on ERS -- clearing it is necessary, not sufficient, and
     verifications/closed/dim96-ers-takeover/ers_exposure.py reports the remaining room.
     Four claims EQUAL the floor rather than exceed it, and do so by being the chain
     themselves: 39, 62, 63 and 96.
     THIS CHECK WAS HOLLOW BELOW DIMENSION 48 UNTIL 2026-08-26.  ers_exposure.sign0 read
     only tables of LINEAR codes covering 48..96 and returned 1 for anything else, which
     dropped the chain's largest term entirely; best_chain then returned 0.78, 0.81, 0.48
     and 0.29 of the totals ERS themselves published at 32, 36, 40 and 44.  The repository's
     binary code table was never the weak part -- sign0 simply was not consulting it.  It
     now falls back to that table, which also admits NONLINEAR codes, and best_chain returns
     1.255, 1.104, 1.073 and 1.000 at those four dimensions: at or above published ERS,
     which is what an evaluator with better tables must give.  Nothing in 49..96 moved, so
     the paper's section 6.1 margins are unaffected.  closed/dim32-44-ers-audit/ remains the
     dedicated low-range evaluator, with Brouwer's tables including Echols arXiv:2608.13906;
     it is what shows the chain reaching 570 236 at dimension 38 against a claim of 591 612,
     and 756 116 at dimension 39, which IS the claim there;
  4c. no claim exceeds a PROVEN upper bound.  Steps 1-4b ask whether a claim is an
     improvement; this asks whether it is possible at all, against the upper-bound column of
     Cohn's table -- the only place in this repository that column is read;
  5. every package directory named by a claim exists and contains a README;
  1b. no floor falls below an Edel-Rains-Sloane total published at or below that dimension.
     K is monotone, so a published value above our floor would mean the floor is wrong --
     dimension 80 is the one that bites, and three files here once denied it exists;
  4a. where two constructions reach the same dimension, the better one is the one claimed.
     Dimensions 62 and 63 are why: the cap construction reaches them and the ERS chain
     reaches further, and whichever call came second would otherwise have won;

  Then the documentation, checked the way the claims are.  Prose is where every defect of
  the last two days lived, and none of it moved a digit:

  5a. each script is named in its package README or linked in the verification index;
  5b. every package that ships a SHA-256 manifest still matches it;
  5c. the working directory's README accounts for every path beside it;
  5d. verifications/README.md counts the tiers and packages it actually has;
  5e. every path a .gitignore rule names still exists;
  5f. every pointer into an outside document says which document it numbers -- a preprint
     and its journal version need not number their equations alike;
  5g. the README's description of the paper still partitions the claims;
  5h. the root README names every script that reads Cohn's coordinate files;
  5i. update.py's improvement guide lists the right dimensions per status;
  5j. this docstring lists every check this script runs;
  5o. every rotated axis layer lies in the axis space R^k, not in the coordinates
      the direction set happens to be written in
  5p. the layer floor in verify_poles.py's own header matches the shipped layers
  5r. the record axis layers are sealed and match the README table describing them
  5q. the axis-layer figures that live only in prose -- the denominator digit-range
      and what the shell rule cost -- match the shipped layers
  5n. no .py in the tree carries a tau table disagreeing with common/published.py
  5s. the run instructions quote the number of scripts run_all.py has, and the
      root README the number of files and the size the published tree has.  Both
      went stale by a fifth without failing anything: nothing measured them;
  5m. current registry tables agree with claims and earlier proofs retain their own counts. The
      check is relational, because the separator is sometimes U+202F and a grep for the
      old digits misses it;
  5l. check Markdown and TeX for lost LaTeX escapes and scan documentation
      for Cyrillic characters, including the research notes.
  5k. .gitattributes states the line-ending mix the tree actually has, `* -text` is
     still there, and no source or documentation file mixes endings within itself.  The
     scan opens ten extensions and that is the scope of the claim -- one archived HTML
     copy of Cohn's page does mix, deliberately, and .gitattributes says so.  The mix is harmless --
     `* -text` preserves bytes, which is what the SHA-256 manifest needs -- but a
     maintainer who thought the tree uniform might remove `* -text` as redundant;
  5t. the root README's dimension table quotes the registered value of every claim it
     names -- it carried a superseded dimension-30 number while every check passed;
  6. every claim says what would have to change for it to improve, and the claim COUNT
     agrees everywhere it is stated.

Nothing here needs anything outside this directory.  Where a check is about the author's
working folder -- the root README, the paper's PDF -- it says so and stands down in a clone.
"""
import fnmatch
import json
import importlib.util
import io
import hashlib, os
import re
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _project_documentation():
    """Read the linked root documentation without weakening existing prose checks.

    README.md retains the result table; detailed methods and historical scope moved
    to RESEARCH_GUIDE.md and HISTORY.md. All three files are required.
    """
    return '\n\n'.join(
        io.open(os.path.join(HERE, name), encoding='utf-8', errors='replace').read()
        for name in ('README.md', 'RESEARCH_GUIDE.md', 'HISTORY.md')
    )


REPOSITORY_ONLY = '--repository-only' in sys.argv
sys.path.insert(0, os.path.join(HERE, 'common'))
from published import (COHN, floor_for, upper_for,       # noqa: E402
                       ERS_PUBLISHED)
from status import STATUS, LEGEND, status_for, runs             # noqa: E402
from published import TAU as PUBTAU
from published import OCTOBER_2026
from theta import onepoint                                # noqa: E402

IMP = os.path.join(HERE, 'verifications', 'improved')

fail = 0


def bad(msg):
    global fail
    fail += 1
    print("   FAIL: " + msg)


# --------------------------------------------------------------------------- the claims
# (dimension, value, package, how it is established here)
claims = []


SUPERSEDED = []

# The archived 6+6 masks omit valid edges. Never rank their counts as
# constructions, even when a withdrawn number exceeds the current bound.
WITHDRAWN_PACKAGES = {
    'dim81-84-antipodal-tail-codes',
    'dim81-85-gamma72-half-sign',
    'dim81-gamma72-d9-octad',
    'dim82-83-gamma72-antipodal-tails',
    'dim82-83-gamma72-norm4-tail-weave',
    'dim82-83-gamma72-signed-apron',
    'dim82-83-gamma72-signed-packets',
    'dim82-85-bw16-tail-sections',
    'dim84-85-all-profiles-append',
    'dim84-85-gamma72-norm4-tail-weave',
    'dim85-gamma72-signed-apron',
    'dim85-gamma72-ze99-tail',
    'dim85-shared-phase-refill',
}
WITHDRAWN_COUNTS = {}


def add(d, v, pkg, how):
    """record a claim, keeping the BEST construction when two of them reach the same dimension

    Dimensions 62 and 63 are the reason this is not just an append: the P_48 cap construction
    reaches them, but a single Edel-Rains-Sloane sign code reaches further, and whichever call
    happened to come second would otherwise have won.  A displaced claim is remembered so the
    report can say what it was."""
    if pkg in WITHDRAWN_PACKAGES:
        WITHDRAWN_COUNTS[pkg, d] = v
        return
    for t, (d0, v0, pkg0, how0) in enumerate(claims):
        if d0 != d:
            continue
        if v > v0:
            SUPERSEDED.append((d, v0, pkg0, v, pkg))
            claims[t] = (d, v, pkg, how)
        else:
            SUPERSEDED.append((d, v, pkg, v0, pkg0))
        return
    claims.append((d, v, pkg, how))


# --- recomputed exactly, right now, from Venkov's theorem
sol48, ok48, _ = onepoint(48, 6, 52416000, 11)
sol72, ok72, _ = onepoint(72, 8, 6218175600, 11)
if not (ok48 and ok72):
    bad("the one-point surplus equations do not hold")
# P_48's n[0] is NOT a claim of this project: 23766960 is due to Boyvalenkov-
# Cherkashin, Results Math. 80 (2025), no. 1, Paper No. 3, and is equation (3) of the
# preprint arXiv:2312.05121, whose same paragraph observes that those vectors form a
# 47-dimensional kissing configuration.  The equation number belongs to the preprint:
# it is the version this repository read, and two versions need not number alike.
# We recompute it because it is the input to the two-point system and because agreeing
# with a published value to the digit is the strongest check available here.
RECOVERED = {47: 23766960, 46: 12309600}
if int(sol48[0]) != RECOVERED[47]:
    bad("P_48 one-point n[0] = %d, expected the published 23766960" % int(sol48[0]))
add(71, int(sol72[0]), 'dim70-71-gamma72-cross-sections', 'recomputed by theta.py')

# --- recomputed from the shipped class-size tables
TAU = {k: COHN[k] for k in range(1, 24)}
# tau_lat(k), the best known LATTICE kissing number
TAULAT = {1: 2, 2: 6, 3: 12, 4: 24, 5: 40, 6: 72, 7: 126, 8: 240, 9: 272, 10: 336,
          11: 438, 12: 756, 13: 918, 14: 1422, 15: 2340, 16: 4320, 17: 5346, 18: 7398}
ANTIP = TAULAT
# lambda(k): the dimension 49-63 scheme sits at t = 3/4, where a part is an ANTIPODAL PAIR, so
# what it needs is the largest antipodally symmetric 60-degree code -- not tau_lat(k).  Cohn's
# record configurations are antipodally symmetric for k = 9, 10, 11, 13, 14, 15 (verified by
# dim49-63-p48-caps/scripts/verify_capdirs.py), giving lambda(k) = tau(k)/2 there.  k = 12 is
# excluded because tau(12) = 841 is odd.  For k <= 8 the records are the root systems.
SYMK = {9, 10, 11, 13, 14, 15}
LAMBDA = {k: (TAU[k] // 2 if k in SYMK else TAULAT[k] // 2) for k in range(1, 16)}
# root-system triple/pair partitions verified by dim73-95/scripts/triples.py
ROOTPARTS = {1: (0, 1), 2: (2, 0), 3: (4, 0), 4: (8, 0), 5: (12, 2), 6: (24, 0),
             7: (42, 0), 8: (80, 0)}

# ONE family of 1400 pairwise-disjoint P_48 classes, regenerated and verified completely by
# dim49-63-p48-caps/scripts/regenerate.py from three small files and a seed.  It replaced a
# 1170-class family plus a 130-class extension whose base no shipped script reproduces; running
# the same construction out to 1400, with the first 400 images chosen to overlap least, beats
# that pair on all fifteen dimensions.  lambda(15) = 1282, so the family must reach 1282.
S48 = np.sort(np.load(os.path.join(
    IMP, 'dim49-63-p48-caps', 'data', 'class_sizes_p48.npy')).ravel())[::-1].astype(np.int64)
c48 = np.concatenate([[0], np.cumsum(S48)])
_explicit48 = []
for _name48 in ('family_55_61.npz', 'family_refilled.npz'):
    with np.load(os.path.join(IMP, 'dim49-63-p48-caps', 'october', _name48),
                 allow_pickle=False) as _z48:
        _sizes48 = np.sort(_z48['sizes'])[::-1]
        _explicit48.append((_name48, len(_z48['base']), _sizes48,
                            np.concatenate([[0], np.cumsum(_sizes48)])))
for k in range(1, 16):
    lam = LAMBDA[k]
    if lam > len(S48):
        bad('k = %d needs %d classes, the family has %d' % (k, lam, len(S48)))
        continue
    Sk = int(c48[lam])
    add(48 + k, 52416000 + 2 * Sk + TAU[k], 'dim49-63-p48-caps',
        'historical 1400-class family, lambda(%d) = %d, S = %d' % (k, lam, Sk))
    for _name48, _base48, _sizes48, _prefix48 in _explicit48:
        if lam <= len(_sizes48):
            _newsum = int(_prefix48[lam])
            add(48 + k, 52416000 + 2 * _newsum + TAU[k], 'dim49-63-p48-caps',
                '%s: %d explicit images of a %d-line class; lambda(%d) = %d, S = %d; verify_october.py' %
                (_name48, len(_sizes48), _base48, k, lam, _newsum))

Z = np.load(os.path.join(IMP, 'dim73-95-gamma72-caps', 'data', 'disjoint_classes.npz'))
S72 = np.sort(np.array([len(Z[k]) for k in Z.files], dtype=np.int64))[::-1]
c72 = np.concatenate([[0], np.cumsum(S72)])
for k in range(1, 9):
    T, P = ROOTPARTS[k]
    gain = 4 * int(c72[T]) + 2 * int(c72[T + P] - c72[T])
    poles = 2 if k == 1 else 0            # k = 1 sits at t = 3/4, where poles are automatic
    # the axis layer at t = 2/3, rotated where that beats the lattice shell (k >= 5)
    _rf = os.path.join(IMP, 'dim73-95-gamma72-caps', 'data', 'poles_rot_k%d.npz' % k)
    _pf = os.path.join(IMP, 'dim73-95-gamma72-caps', 'data', 'poles_k%d.npy' % k)
    if os.path.exists(_rf):
        poles += int(len(np.load(_rf)['keep']))
    elif os.path.exists(_pf):
        poles += 2 * len(np.load(_pf))
    add(72 + k, 6218175600 + gain + poles, 'dim73-95-gamma72-caps',
        'recomputed from disjoint_classes.npz')

# TWO class families are shipped and each dimension takes whichever gives it more, by the
# rule stated in final81-95.py; they are never mixed, since disjointness ACROSS families is
# not claimed.  The audit has to apply the same rule -- reading only the first of them made
# it recompute dimensions 86-94 several million low while RESULTS.md and the paper carried
# the right values, and audit.py is what writes RESULTS.md.
DATA = os.path.join(IMP, 'dim73-95-gamma72-caps', 'data')
FAMS = []
for _fn in ('class_sizes_32000.npy', 'class_sizes_gpu.npy', 'class_sizes_symmetry.npy'):
    _fp = os.path.join(DATA, _fn)
    if os.path.exists(_fp):
        _s = np.sort(np.load(_fp).ravel())[::-1].astype(np.int64)
        FAMS.append((_fn, _s, np.concatenate([[0], np.cumsum(_s)])))
if not FAMS:
    bad('no Gamma_72 class-size table found')
D80 = [c for c in claims if c[0] == 80][0][1]
# k = 9..23 read their zero-sum triple partitions from the shipped CERTIFICATES, choosing per
# k whichever of the best lattice and the record kissing configuration gives more units; both
# are re-checked exactly by scripts/verify_parts.py.
run = D80
for k in range(9, 24):
    best = None
    cands = [('lattice', 'lambda9_W.npy' if k == 9 else 'lam%d_W.npy' % k, 'parts_%d.npz' % k),
             ('record', 'rec_%d_W.npy' % k, 'rec_%d_parts.npz' % k),
             # since 2026-08-30: the Kappa sections K_12 and K_13, which are larger than
             # Lambda_12 and Lambda_13 and split perfectly into zero-sum triples
             ('kappa', 'kap%d_W.npy' % k, 'kap%d_parts.npz' % k)]
    if k == 11:
        cands.append(('record(Z[sqrt2])', None, 'rec11_parts.npz'))
    for src, wf, pf in cands:
        f = os.path.join(DATA, pf)
        if not os.path.exists(f):
            continue
        z = np.load(f)
        T, P = len(z['triples']), len(z['pairs'])
        if best is None or 2 * T + P > 2 * best[0] + best[1]:
            best = (T, P, src)
    if best is None:
        bad("no cap-direction certificate for k = %d" % k)
        continue
    T, P, src = best
    cands = [4 * int(_c[T]) + 2 * int(_c[T + P] - _c[T])
             for _nm, _s, _c in FAMS if len(_s) >= T + P]
    if not cands:
        bad('no class family has %d classes, needed for k = %d' % (T + P, k))
        continue
    gain = max(cands)
    _class_family = max((4 * int(_c[T]) + 2 * int(_c[T + P] - _c[T]), _nm)
                        for _nm, _s, _c in FAMS if len(_s) >= T + P)[1]
    # The axis layer, in whichever form the package ships for this k.  FOUR are possible and
    # the largest is the one used, which is how final81-95.py chooses:
    #
    #   poles_rec_<k>.npz    a rotated copy of the RECORD configuration of R^k, which is not
    #                        the cap set and is not bounded by |Z| (k = 19, 20, 21);
    #   poles_sqrt2_<k>.npz  the same idea over Z[sqrt2] (k = 11);
    #   poles_rot_<k>.npz    a rotated copy of the cap directions;
    #   poles_<k>.npy        the older lattice-shell rule, antipodal pairs.
    #
    # Reading only the rotated file recomputed dimensions 83, 91, 92 and 93 at their previous
    # values -- and then agreed with a RESULTS.md that was equally stale, which is exactly
    # what this recomputation exists to prevent.  scripts/verify_record.py, scripts/verify11.py
    # and scripts/verify_poles.py check the four kinds exactly.
    # A LAYER BELONGS TO A CAP SET.  Every kind below is indices into W, or a rotation of
    # W, so a layer built on Lambda_k says nothing about K_k -- taking the max over all of
    # them regardless of src would let a retired layer of one configuration be counted for
    # another.  Where the chosen source is the Kappa section, only its own layer counts.
    _lay = []
    if src == 'kappa':
        _names = ('poles_kap_%d.npz' % k, 'poles_kaprec_%d.npz' % k)
    else:
        _names = ('poles_rec_%d.npz' % k, 'poles_sqrt2_%d.npz' % k, 'poles_rot_%d.npz' % k)
    for _nm in _names:
        _p = os.path.join(DATA, _nm)
        if os.path.exists(_p):
            _lay.append(int(len(np.load(_p)['keep'])))
    pf = os.path.join(DATA, 'poles_%d.npy' % k)
    if os.path.exists(pf) and src != 'kappa':
        _lay.append(2 * len(np.load(pf)))
    if _lay:
        gain += max(_lay)
    val = max(6218175600 + gain, run)
    run = val
    add(72 + k, val, 'dim73-95-gamma72-caps',
        'recomputed from the %s partition at k = %d and %s' % (src, k, _class_family))

# --- quoted, each verified by the named script
add(18, 8358, 'dim18-bent-hexagon', 'verify18.py (exact: integers on the R^16 side, a + b sqrt3 '
                                     'on the R^2 side, every sign decided by squaring)')
add(25, 197579, 'dim25-lens-heads', 'verify.py (exact arithmetic; fullcheck.py is the independent net)')
add(26, 199806, 'dim26-27-iota-triangles', 'verify26.py (exact: integers, and sympy for the hexagon)')
add(27, 201566, 'dim26-27-iota-triangles', 'verify27.py (exact: integers, and sympy for the rotated cuboctahedron and the second layer)')
add(28, 204896, 'dim28-norm8-frame-layer', 'verify28.py (exact: integers, and sympy in Q(sqrt2, '
                                           'sqrt3) for the 24-cell, its half-vector axis and the '
                                           'four coordinate directions)')
add(29, 209968, 'dim29-30-frame-layer', 'verify.py 29 (exact: integers on the Leech side, and '
                                        'integer quadruples (a + b sqrt2 + c sqrt3 + d sqrt6)/24 '
                                        'with sympy deciding every sign on the R^5 side)')
add(30, 221012, 'dim29-30-frame-layer', 'verify.py 30 (exact: integers on the Leech side, and '
                                        'integer quadruples (a + b sqrt2 + c sqrt3 + d sqrt6)/24 '
                                        'with sympy deciding every sign on the R^6 side)')
add(31, 238662, 'dim31-frame-layer', 'verify.py 31 (exact: integers on the Leech side, and '
                                     'integer quadruples (a + b sqrt2 + c sqrt3 + d sqrt6)/24 '
                                     'with sympy deciding every sign on the R^7 side)')
add(38, 591612, 'dim38-leech-large-codimension', 'scripts/verify.py')
add(39, 756116, 'dim39-ers-constant-weight', 'scripts/verify.py')

# The current construction checkpoint postdates the manuscript. Recompute its
# supplied totals; historical missing writeup data and 47D/48D comparisons are not claims.
COS_PACKAGE = 'dim36-37-coxeter-todd'
_cos_spec = importlib.util.spec_from_file_location(
    'coxeter_todd_final', os.path.join(IMP, COS_PACKAGE, 'final.py'))
_cos_driver = importlib.util.module_from_spec(_cos_spec)
_cos_spec.loader.exec_module(_cos_driver)
# Preserve the preceding exact phase witness as registered history.
with open(os.path.join(IMP, COS_PACKAGE, 'phase/certificate.json')) as _old_stream:
    import json as _cos_json
    _old_phase = _cos_json.load(_old_stream)
_old36 = 403704 + 3*len(_old_phase['phase_orbits'])
_old37 = _old36 + 18*len(_old_phase['lift_body_cosets'])
assert (_old36, _old37) == (_old_phase['points_36'], _old_phase['points_37'])
for _d, _v in ((36, _old36), (37, _old37)):
    add(_d, _v, COS_PACKAGE, 'phase/verify.py (retained earlier exact phase witness)')

# Preserve the unchanged completion certificate as registered history.
with open(os.path.join(IMP,COS_PACKAGE,'completion/certificate.json')) as _stream:
    _completion=_cos_json.load(_stream)
for _d,_key in ((36,'points_36'),(37,'points_37')):
    add(_d,_completion[_key],COS_PACKAGE,'completion/verify.py (retained exact phase completion)')

for _record in _cos_driver.results():
    add(_record['dimension'], _record['total'], COS_PACKAGE,
        'verify.py (independent three-point base switches and joint equatorial refill; '
        'two exact coordinate proofs; all 37D latitude orbits retained)')

HEAD_PACKAGE = 'dim41-46-p48-heads'
_head_spec = importlib.util.spec_from_file_location(
    'p48_heads_final', os.path.join(IMP, HEAD_PACKAGE, 'final.py'))
_head_driver = importlib.util.module_from_spec(_head_spec)
_head_spec.loader.exec_module(_head_driver)
for _record in _head_driver.results():
    add(_record['dimension'], _record['total'], HEAD_PACKAGE,
        'verify.py (integer angles and exact ranks; inherited population tables, '
        'not a fresh body enumeration)')
# The Edel-Rains-Sloane chain (n, 15, 2).  Level 0 is a single sign code: [62,26,16] and
# [63,27,16] (codetables.de, read 2026-08-23) have d = 16 = ceil(62/4) = ceil(63/4), so their
# 2^26 and 2^27 sign vectors are kissing configurations outright.  Levels 1 and 2 are the rest
# of the construction and are BUILT, not cited: a cyclic [15,6,8]_4 turns into 4096 supports of
# weight 15 by the grid map, each carrying the 1024 sign patterns of a [15,10,4], and level 2 is
# every pair of coordinates with all four signs.  Both totals exceed the CEILING of the P_48 cap
# construction in those dimensions -- 66075240 and 70543480, every class at the maximum 7069 --
# so the cap route cannot reach them with any class family at all.
add(62, (1 << 26) + 4096 * 1024 + 1891 * 4, 'dim62-63-ers-chain',
    'scripts/verify_chain.py (chain (62,15,2): 2^26 + 4096*1024 + 1891*4)')
add(63, (1 << 27) + 4096 * 1024 + 1953 * 4, 'dim62-63-ers-chain',
    'scripts/verify_chain.py (chain (63,15,2): 2^27 + 4096*1024 + 1953*4)')
add(70, 1360986112, 'dim70-71-gamma72-cross-sections', 'affine70/verify.py (independent exact cells, dual and geometry)')
add(69, 689452922, 'dim68-69-gamma72-cross-sections',
    'weyl_averaged/verify.py 3 (integral orientations, exact averaged dual and geometry)')
add(68, 471884288, 'dim68-69-gamma72-cross-sections',
    'weyl_averaged/verify.py 4 (integral orientations, exact averaged dual and geometry)')
# Dimension 96, the Edel-Rains-Sloane chain (96,24,6,1), on exactly the footing of 62 and 63:
# their construction evaluated at a length they never evaluated.  Their section 3 gives seven
# worked examples -- 32, 36, 40, 44, 64, 80, 128 -- and 96 is not among them (arXiv:math/
# 0207291, read 2026-08-26), while Cohn's table stops at 48 and 72 and the Nebe-Sloane table it
# replaced listed 1-40, 42, 44, 48, 64, 72, 80, 128.  Substituting current code tables into
# their formula is sanctioned by their own Remark (1).  The four levels are
#     A(96,24) >= 2^33          [96,33,24] on codetables.de       8 589 934 592
#     A(96,24,24) >= 4^9        grid map, [24,9,12]_4             x A(24,6) = 16384
#     A(96,6,6)  >= 16^4        grid map, RS[6,4,3]_16, BUILT     x A(6,2)  = 32
#     A(96,1,1)  =  96          singletons                        x A(1,1)  = 2
# This was the FLOOR here until 2026-08-26, which hid it: a baseline set to one's own new
# result turns the claim into a non-result.  See common/published.py's floor_for docstring.
add(96, (1 << 33) + 4 ** 9 * 16384 + 16 ** 4 * 32 + 96 * 2, 'dim96-ers-takeover',
    'ers96.py (chain (96,24,6,1): 2^33 + 4^9*16384 + 16^4*32 + 96*2)')

# October code and nearest-coset constructions supersede earlier packages;
# add() preserves every displaced claim in SUPERSEDED for the history audit.
for _package in ('dim32-35-signed-layers', 'dim25-collective-deformation', 'dim25-point-split', 'dim25-critical-cluster', 'dim31-dual-centres', 'dim38-joint-latitudes', 'dim39-deformed-orbits', 'dim40-affine-shells', 'dim29-30-midpoint-replacements', 'dim38-latitude-extension', 'dim39-root-replacements', 'dim26-27-midpoint-replacements', 'dim28-joint-leech-layers', 'dim61-68-95-96-code-layers', 'dim64-65-signed-parity', 'dim73-88-gamma72-cosets', 'dim26-31-residual-completions', 'dim88-96-z8-golay', 'dim26-30-asymmetric-exchanges', 'dim27-quadratic-normal-module', 'dim31-normal-module-exchange', 'dim27-31-joint-refills', 'dim27-31-algebraic-completion', 'dim31-latitude-contact-exchange', 'dim60-antipodal840-lift', 'dim54-59-p48-coverage', 'dim49-60-p48-pointwise-refill', 'dim28-29-november-sextets', 'dim69-gamma72-head-compression', 'dim49-60-p48-signed-refill', 'dim36-37-orbit-exchange', 'dim61-67-compatible-sign-families', 'dim68-69-gamma72-extended-moments'):
    if _package == 'dim32-35-signed-layers':
        for _dimension, _family in ((32, 'classic'), (33, 'classic'), (34, 'classic'), (35, 'multi35')):
            with io.open(os.path.join(IMP, _package, 'source', _family,
                                     'certificate%d.json' % _dimension), encoding='utf-8') as _old_stream:
                _old_total = json.load(_old_stream)['points']
            add(_dimension, _old_total, _package, 'source/%s/verify.py: retained historical certificate' % _family)
    if _package == 'dim32-35-signed-layers':
        add(33, 370376, _package, 'root_trades/verify.py: retained 28 October root-star certificate')
        add(34, 390990, _package, 'root_trades/verify.py: retained 28 October root-star certificate')
        add(32, 352832, _package, 'exceptional32/replay.py: retained 7 November antipodal certificate')
    if _package == 'dim39-deformed-orbits':
        add(39, 769180, _package, 'source/verify.py: retained historical 256-element orbit certificate')
    if _package == 'dim38-joint-latitudes':
        add(38, 610394, _package, 'source/verify.py: retained historical joint-latitude certificate')
        add(38, 611522, _package, 'refill/verify.py: retained historical Fano-grid/cube certificate')
    _spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
        os.path.join(IMP, _package, 'final.py'))
    _driver = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_driver)
    for _row in _driver.results():
        add(_row['dimension'], _row['total'], _package,
            'verify.py: isolated replay of supplied codes, integer geometry and exact certificate checks')

# Exact 13 November module replacements, including the retained BW14 checkpoint.
for _package in ('dim26-27-radical-orbits', 'dim30-bw14-module', 'dim30-leech-sloane-section',
                 'dim29-30-frame-exchanges', 'dim31-mixed-heads', 'dim29-30-native-partial-design', 'dim31-leech-sloane-module', 'dim31-joint-design', 'dim31-annealed-design', 'dim61-62-66-affine-reconstruction', 'dim63-65-affine-reconstruction', 'dim30-certificate-unions', 'dim28-takhanov-root-exchange', 'dim30-31-midpoint-exchanges', 'dim30-contact-sum-exchanges', 'dim29-takhanov-auxiliary-exchange', 'dim30-reflected-certificate-unions', 'dim30-row-midpoint-packing', 'dim35-shared-root-heads', 'dim29-even-grid-exchange', 'dim38-triangle-hamming', 'dim36-37-ct-cell-rebuild', 'dim37-38-qr-merge', 'dim36-ct-nonlocal', 'dim38-qr-free-offsets', 'dim37-qr-shared-stars', 'dim37-qr-radical-families', 'dim38-qr-star-trades'):
    _spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
        os.path.join(IMP, _package, 'final.py'))
    _driver = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_driver)
    for _row in _driver.results():
        add(_row['dimension'], _row['total'], _package,
            'verify.py: complete exact coordinates and independent direct-integer module exchange')

# Quaternary frames reconstructed directly from the Golay code.
_package = 'dim28-31-quaternary-frames'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py rebuilds the coordinates and verifies all pairs in the quadratic field')

# 4 December: neutral signed-tail recombination and opposite-code matching.
_package = 'dim29-31-antipodal-recombination'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: full exact pair geometry and direct signed-integer exchange checks')

# 20 November: shortened QR kernel and several three-coordinate head locations.
_package = 'dim39-qr-three-coordinate-heads'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: exact quotient distances and projected sparse signs')

# 20 November: shortened QR kernel and five rational head locations.
_package = 'dim39-qr-pentapolar'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package, 'verify.py: exact quotient distances and rational sparse/dense geometry')

# 12 December: eight dense-pair splits and three re-signed head quartets in 35D.
_package = 'dim35-dense-pair-splits'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: exact pinned Carder reconstruction and joint signed-layer exchange')

# 5 December: ambient motion of the 26D chamber and exterior Leech guards.
_package = 'dim26-ambient-guard-rebuild'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: exact ray exchange with optional complete source-pair replay')

# 20 November: a 27D section rebuilt using rational kernel points.
_package = 'dim26-section-rational-kernel'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: exact section and rational kernel, optional full exterior pair check')

# 22 November: joint signed-octad, star and root refill in dimension 33.
_package = 'dim33-joint-signed-refill'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: complete signed geometry for 370,528 directions with optional all-pairs replay')

# 20 November: 33D octad switches with retained non-antipodal exceptions.
_package = 'dim33-octad-switches'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py and audit.py: exact support switches and independent signed coordinate replay')

# 20 November: 34D coordinated octad switches.
_package = 'dim34-octad-switches'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py and audit.py: exact octad switches, signed-star groups and rational heads')

# 20 November: 35D octad switches and a signed-star exchange.
_package = 'dim35-octad-switches'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py: integer code distances, signed geometry and complete root ledger')

# 20 November: coordinated 38D octad and star/root switches.
_package = 'dim38-qr-octad-switches'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package,
        'verify.py and audit.py: exact dense fibres, octad overlaps, and signed star/root interactions')

# 17 November: independently checked mixed-shell and ternary-code constructions.
_package = 'dim68-91-lattice-code-continuation'
_spec = importlib.util.spec_from_file_location('continuation_20261117', os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package, 'verify.py: exact slice/head geometry, code ranks, design moments and sparse counts; published source minima retained')

_package='dim90-92-hexagonal-phase-layers'
_spec=importlib.util.spec_from_file_location('phase90_92',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: all nonlinear phase pairs, outer membership, exact hexagonal geometry and orthogonal complement; published parent minima')

_package='dim91-92-direct-latitude-layers'
_spec=importlib.util.spec_from_file_location('latitude91_92',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: exact parent membership, linear phase enumeration and latitude geometry; inherited published parent minima')

_package='dim93-96-three-crosspolytope-alphabets'
_spec=importlib.util.spec_from_file_location('three_basis93_96',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: all alphabet/root-head pairs, exact ring fibers and full inherited parent minimum replay')

_package='dim93-96-e7-rs-root-augmentation'
_spec=importlib.util.spec_from_file_location('e7_rs93_96',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: complete E7 head Grams, finite-field evaluation and exact root/sparse cross bounds with full parent replay')

_package='dim94-95-e6-e7-head-exchange'
_spec=importlib.util.spec_from_file_location('e6e7_9495',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: exact E6 and mixed E7 head tables, coordinate isometries and unchanged audited RS/root layers')

_package='dim92-two-alphabet-fibers'
_spec=importlib.util.spec_from_file_location('ring2_92',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: two-alphabet ring fibers, independently enumerated sparse codes and exact cross-layer geometry')

_package='dim87-89-hexagonal-phase-unions'
_spec=importlib.util.spec_from_file_location('hex8789',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: audited ternary heads, all nonlinear phase pairs and exact independent union geometry')

_package='dim92-four-row-partition-heads'
_spec=importlib.util.spec_from_file_location('fourrow92',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: four-row prefix fibers, complete partition-head Grams and independently checked RS/root geometry')

_package='dim70-gamma72-d4-planar-heads'
_spec=importlib.util.spec_from_file_location('planar70',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: exact same/cross-fiber geometry and fresh source-bound population replay')

_package='dim79-86-norm10-triangle-layers'
_spec=importlib.util.spec_from_file_location('triangles8085',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: exact shell moments, repaired local triangle duals, rational independence recurrence and complete kissing geometry')

_package='dim88-89-z8-prefix-anticode'
_spec=importlib.util.spec_from_file_location('prefix_anticode88',os.path.join(IMP,_package,'final.py'))
_driver=importlib.util.module_from_spec(_spec);_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'],_row['total'],_package,'verify.py: complete inherited parent minimum replay, exact fiber populations and all punctured/mixed-latitude pair types and normalization')

# 21 November: the two-color latitude and shifted outer-list continuations.
for _fresh, _how in (
        ('dim89-two-color-latitudes', 'verify.py: exact individual-radius and sparse-layer checks'),
        ('dim92-96-shifted-dodecacode-outer-extension', 'verify.js and verify_shifted.py: all shifted outer pairs and quotient cosets')):
    with io.open(os.path.join(IMP, _fresh, 'claims.json'), encoding='utf-8') as _file:
        for _row in json.load(_file):
            add(_row['dimension'], _row['lower_bound'], _fresh, _how)

# 21 November: variable-puncture Golay supports.
with io.open(os.path.join(IMP, 'dim88-89-golay-variable-punctures', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim88-89-golay-variable-punctures', 'verify.py: variable-puncture Golay supports')

# 21 November: flat Reed–Solomon layers.
with io.open(os.path.join(IMP, 'dim92-96-flat-rs-layers', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim92-96-flat-rs-layers', 'verify_flat.py: flat Reed–Solomon layers')

# 21 November: nine-support signed affine caps in 61–66 dimensions.
with io.open(os.path.join(IMP, 'dim61-66-nonary-affine-caps', 'verification.json'), encoding='utf-8') as _file:
    for _dimension, _row in json.load(_file).items():
        add(int(_dimension), _row['total'], 'dim61-66-nonary-affine-caps', 'verify.py: exact nine-support geometry and inherited layer checks')

# 21 November: additional Gram-dominated E7 heads.
with io.open(os.path.join(IMP, 'dim95-e7-108-heads', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim95-e7-108-heads', 'verify.py: exact head Gram and sparse geometry')

# 21 November: individually normalized Z8 fibers in 92D.
with io.open(os.path.join(IMP, 'dim92-z8-variable-radius-heads', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim92-z8-variable-radius-heads', 'verify_flat.py: exact variable-radius, sparse and hexacode geometry')

# 21 November: individually normalized Z8 fibers in 93D.
with io.open(os.path.join(IMP, 'dim93-z8-variable-radius-heads', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim93-z8-variable-radius-heads', 'verify_flat.py: exact variable-radius, sparse and hexacode geometry')

# 21 November: expanded variable-radius 92D construction.
with io.open(os.path.join(IMP, 'dim92-z8-variable-radius-heads-continuation', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim92-z8-variable-radius-heads-continuation', 'verify_flat.py: enlarged variable-radius and hexacode certificate')

# 21 November: expanded variable-radius 93D construction.
with io.open(os.path.join(IMP, 'dim93-z8-variable-radius-heads-continuation', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim93-z8-variable-radius-heads-continuation', 'verify_flat.py: enlarged variable-radius and hexacode certificate')

# 21 November: asymmetric signed-diagonal doubling in 91D.
with io.open(os.path.join(IMP, 'dim91-z8-asymmetric-planes', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim91-z8-asymmetric-planes', 'verify_flat.py: 24 exact Z8 fibers plus sparse layers')

# 21 November: QR48 chord sections, Pless phases and E8 poles.
with io.open(os.path.join(IMP, 'dim86-87-ternary-chord-sections', 'verification.json'), encoding='utf-8') as _file:
    for _dimension, _row in json.load(_file).items():
        add(int(_dimension), _row['total'], 'dim86-87-ternary-chord-sections', 'verify.py: QR48 chord sections, Pless phases and E8 poles')

# 21 November: flat six-/seven-row parity layers.
with io.open(os.path.join(IMP, 'dim91-93-flat-parity-extensions', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim91-93-flat-parity-extensions', 'verify.py: flat six-/seven-row parity layers')

# 21 November: BCH flat syndrome gluing.
with io.open(os.path.join(IMP, 'dim94-96-bch-flat-phase', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim94-96-bch-flat-phase', 'verify.py: BCH flat syndrome gluing')

# 21 November: paired-group BCH append.
with io.open(os.path.join(IMP, 'dim94-96-bch-paired-group-append', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim94-96-bch-paired-group-append', 'verify.py: exact paired-group BCH support and syndrome checks')

# 21 November: axial Pless sparse orbits with re-marked ternary chord sections.
with io.open(os.path.join(IMP, 'dim86-87-axial-pless', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim86-87-axial-pless', 'verify.py: marked QR48 projection, Pless orbit and phase replay')

# 21 November: 88D axial Pless and induced square design.
with io.open(os.path.join(IMP, 'dim88-axial-pless', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim88-axial-pless', 'verify.py: shortened QR48 and Pless, square and D88 layers')

# 21 November: Marked caps and nine-support refill.
with io.open(os.path.join(IMP, 'dim61-62-marked-caps', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim61-62-marked-caps', 'verify.py: exact marked capsule phases and pinned support exchange')

# 21 November: Shaped Gamma72 norm-ten latitudes.
with io.open(os.path.join(IMP, 'dim76-85-mixed-shape-norm10', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim76-85-mixed-shape-norm10', 'verify.py: exact shell moments and shaped latitude graph duals')

# 21 November: Re-marked axial Pless and Steiner squares.
with io.open(os.path.join(IMP, 'dim86-87-remarked-square', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim86-87-remarked-square', 'verify.py: exact marked projection and Steiner square and root layers')

# 21 November: Oriented polyhedral norm-ten latitude.
with io.open(os.path.join(IMP, 'dim75-76-oriented-norm10-latitudes', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim75-76-oriented-norm10-latitudes', 'verify.py: exact polyhedral angles and oriented shell triangle duals')

# 21 November: third shell marginal.
with io.open(os.path.join(IMP, 'dim77-85-delta-marginal', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim77-85-delta-marginal', 'verify.py: difference-coordinate marginal and rational graph certificate')

with io.open(os.path.join(IMP, 'dim74-85-gamma72-harmonic-latitudes', 'results.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim74-85-gamma72-harmonic-latitudes', 'verify.py: harmonic theta and exact latitude graph certificate')

with io.open(os.path.join(IMP, 'dim74-85-gamma72-rooted-exchange', 'results.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim74-85-gamma72-rooted-exchange', 'verify.py: exact rooted shell profile exchange and rational graph certificate')

with io.open(os.path.join(IMP, 'dim62-partial-nonary-refill', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim62-partial-nonary-refill', 'verify.py: exact partial signs, 1914 inserts and 971 removals')

with io.open(os.path.join(IMP, 'dim71-gamma72-single-block-refill', 'pattern.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim71-gamma72-single-block-refill', 'verify.py: single-Leech-block replacement of 4600 with 81952')

with io.open(os.path.join(IMP, 'dim79-84-gamma72-half-root-appends', 'claims.json'), encoding='utf-8') as _file:
    for _d, _row in json.load(_file).items():
        add(int(_d), int(_row['lower_bound']), 'dim79-84-gamma72-half-root-appends', 'verify.py: exact rational half-root shell append')

with io.open(os.path.join(IMP, 'dim77-84-gamma72-half-root-rephased', 'phase_claims.json'), encoding='utf-8') as _file:
    for _d, _row in json.load(_file).items():
        add(int(_d), int(_row['lower_bound']), 'dim77-84-gamma72-half-root-rephased', 'verify.py: exact rational half-root rephasing and appends')

with io.open(os.path.join(IMP, 'dim77-84-gamma72-half-root-shells', 'comparisons.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim77-84-gamma72-half-root-shells', 'verify.py: half-root lattice and exact convolved shortest shell')

with io.open(os.path.join(IMP, 'dim73-82-gamma72-depth6-lattice', 'comparisons.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim73-82-gamma72-depth6-lattice', 'verify.py: explicit depth-six lattice and exact shortest shell')

with io.open(os.path.join(IMP, 'dim74-85-gamma72-fine-recurrence', 'results.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim74-85-gamma72-fine-recurrence', 'verify.py: finer exact rooted graph recurrence')

# 21 November: A2 normal fibers in 70D.
with io.open(os.path.join(IMP, 'dim70-gamma72-a2-fibers', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim70-gamma72-a2-fibers', 'verify.py: direct exact A2 normal-fiber counts and projected geometry')

with io.open(os.path.join(IMP, 'dim70-gamma72-alternate-a2-normals', 'claims.json'), encoding='utf-8') as _file:
    _alternate70 = json.load(_file)
add(_alternate70['dimension'], _alternate70['lower_bound'], 'dim70-gamma72-alternate-a2-normals', 'verify.py: alternate A2 normal embedding')

with io.open(os.path.join(IMP, 'dim70-gamma72-mixed-a2-normals', 'results.json'), encoding='utf-8') as _file:
    _mixed70 = json.load(_file)
add(_mixed70['dimension'], _mixed70['lower_bound'], 'dim70-gamma72-mixed-a2-normals', 'verify.py: exact mixed A2 link and harmonic population counts')

# 22 November: partial signed nine-support layers.
for _package in ('dim64-65-partial-nonary-signs', 'dim67-signed-nine-refill'):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        for _row in json.load(_file)['dimensions']:
            add(_row['dimension'], _row['lower_bound'], _package, 'verify.py: exact signed support and phase checks')

# 22 November: Balanced signed nine-support refill.
with io.open(os.path.join(IMP, 'dim63-balanced-nine-refill', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)['dimensions'][0]
    add(_row['dimension'], _row['lower_bound'], 'dim63-balanced-nine-refill', 'verify.py: exact balanced signed nine-support refill')

# 22 November: Delsarte–Goethals dense owners.
with io.open(os.path.join(IMP, 'dim65-dg-dense-owners', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim65-dg-dense-owners', 'verify.py: exact delsarte–goethals dense owners')

# 22 November: Signed tail-support Netto exchange.
with io.open(os.path.join(IMP, 'dim66-tail-signed-nine-refill', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)['dimensions'][0]
    add(_row['dimension'], _row['lower_bound'], 'dim66-tail-signed-nine-refill', 'verify.py: exact signed tail-support netto exchange')

# 22 November: Kerdock-axis owner lifts.
with io.open(os.path.join(IMP, 'dim66-67-kerdock-axis-owners', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim66-67-kerdock-axis-owners', 'verify.py: exact construction replay')

# 22 November: Complementary parity six-row packings.
with io.open(os.path.join(IMP, 'dim94-96-hexary-parity-packing', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim94-96-hexary-parity-packing', 'verify.py: exact construction replay')

with io.open(os.path.join(IMP, 'dim36-ct-double-trine', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-double-trine', 'verify.py: exact trine swap against retained root and base stock')

_package = 'dim36-ct-triangle-refill'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package, 'verify.py and verify_expanded.py: exact triangle switches and changed-point geometry')

add(37, 544666, 'dim37-qr-flat-repack', 'verify.py: exact local signed pairs and inherited interfaces')

_package = 'dim40-affine-centre-refill'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package, 'verify.py and verify_expanded.py: exact gluing and fresh affine-core enumeration')

for _package, _description in (
        ('dim41-43-affine-sections', 'verify.py (fresh affine shell counts, exact ranks and integer angle checks)'),
        ('dim44-d4-section', 'verify.py (exact parent minimum, spherical moments and projected class distances)'),
        ('dim45-p48m-d4-heads', 'verify.py (exact projected shell populations, rational heads and class distances)'),
        ('dim45-p48n-d4-heads', 'verify.py (exact P48n projected shell populations, rational heads and class distances)'),
        ('dim49-joint-signed-exchange', 'final.py: exact complete signed class geometry'),
        ('dim50-59-p48-joint-transport', 'verify.py: exact changed pairs and signed ownership'),
        ('dim50-60-p48-global-owner-refill', 'verify.py: exact owner migration, refill and tail geometry'),
        ('dim54-60-p48-tail-antipodes', 'verify.py: exact tail geometry, point counts and signed ownership')):
    _spec = importlib.util.spec_from_file_location(_package.replace('-', '_'), os.path.join(IMP, _package, 'final.py'))
    _driver = importlib.util.module_from_spec(_spec)
    _spec.loader.exec_module(_driver)
    for _row in _driver.results():
        add(_row['dimension'], _row['total'], _package, _description)

with io.open(os.path.join(IMP, 'dim40-qr-central-split', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim40-qr-central-split', 'verify.py: QR48 reconstruction, exact layer inequalities and pinned Smart support replay')

_package = 'dim40-p48q-affine-refill'
_spec = importlib.util.spec_from_file_location(_package.replace('-', '_'),
    os.path.join(IMP, _package, 'final.py'))
_driver = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_driver)
for _row in _driver.results():
    add(_row['dimension'], _row['total'], _package, 'verify.py: fresh lattice and core enumeration with exact cross-layer pairs')

with io.open(os.path.join(IMP, 'dim65-rm2-polar-lift', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim65-rm2-polar-lift', 'verify.py: exact polar code, distances and norm checks')

with io.open(os.path.join(IMP, 'dim36-ct-pocket-trade', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-pocket-trade', 'verify.py: exact root-phase pocket trades and Gram replay')
with io.open(os.path.join(IMP, 'dim65-optimal-quadruple-layer', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-optimal-quadruple-layer', 'verify.py: exact composition with cited quadruple packing theorem')
with io.open(os.path.join(IMP, 'dim80-gamma72-partial-fibres', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim80-gamma72-partial-fibres', 'verify.py: exact partial-shell clipping in seven charts')
with io.open(os.path.join(IMP, 'dim82-84-gamma72-full-sidecar', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim82-84-gamma72-full-sidecar', 'verify.py: exact cross-chart short shells and D4 sidecar')
with io.open(os.path.join(IMP, 'dim81-82-gamma72-clipped-sidecars', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-82-gamma72-clipped-sidecars', 'verify.py: exact A1/A2 sidecar fibres and inherited shell')
with io.open(os.path.join(IMP, 'dim62-single-mark-square', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-single-mark-square', 'verify.py: exact RM2 parity, shortened Hamming signs and redirected roots')
with io.open(os.path.join(IMP, 'dim62-63-guarded-rephase', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-63-guarded-rephase', 'verify.py: exact support overlap and simultaneous affine guard parities')
with io.open(os.path.join(IMP, 'dim77-80-gamma72-apn-coupled-tails', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim77-80-gamma72-apn-coupled-tails', 'verify.py: exact full root and B-only tails, coupled singleton contacts')
with io.open(os.path.join(IMP, 'dim81-85-gamma72-apn-complete-dm', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-85-gamma72-apn-complete-dm', 'verify.py: exact full D-type root and horizontal contact shell replay')
with io.open(os.path.join(IMP, 'dim81-84-antipodal-tail-codes', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-84-antipodal-tail-codes', 'verify.py: exact antipodal tail Grams and coupled profile replay')
with io.open(os.path.join(IMP, 'dim84-85-gamma72-norm4-tail-weave', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim84-85-gamma72-norm4-tail-weave', 'verify.py: exact signed Γ72 packet and orthogonal norm-four tail layers')
with io.open(os.path.join(IMP, 'dim84-85-all-profiles-append', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim84-85-all-profiles-append', 'verify.py: exact profile intersections and triple component separation')
with io.open(os.path.join(IMP, 'dim60-61-rm80-guard-transfer', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim60-61-rm80-guard-transfer', 'verify.py: transferred supports, exact overlap tests and shared Hamming parities')
with io.open(os.path.join(IMP, 'dim60-d4-affine-cube-fold', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim60-d4-affine-cube-fold', 'verify.py: exact D4 fold, sparse support guards and angular replay')
with io.open(os.path.join(IMP, 'dim60-61-dg-spike-banks', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim60-61-dg-spike-banks', 'verify.py: exact DG spike angles and affine-prefix counts')
with io.open(os.path.join(IMP, 'dim85-gamma72-signed-apron', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim85-gamma72-signed-apron', 'verify.py: exact signed Γ72 and Zinoviev–Ericson tail packets')
with io.open(os.path.join(IMP, 'dim85-gamma72-ze99-tail', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim85-gamma72-ze99-tail', 'verify.py: exact algebraic tail Gram and full horizontal profile replay')
with io.open(os.path.join(IMP, 'dim64-65-dg-split-amplitudes', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim64-65-dg-split-amplitudes', 'verify.py: exact dense replacements and rephased support guards')
with io.open(os.path.join(IMP, 'dim65-68-dg-retained-atlas', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-68-dg-retained-atlas', 'verify.py: atlas compatibility and rephased support guards')
with io.open(os.path.join(IMP, 'dim82-83-gamma72-signed-apron', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim82-83-gamma72-signed-apron', 'verify.py: exact signed norm-4+8 packet replacement and counts')
with io.open(os.path.join(IMP, 'dim82-83-gamma72-signed-packets', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim82-83-gamma72-signed-packets', 'verify.py: exact signed-tail Gram and horizontal packet replay')
with io.open(os.path.join(IMP, 'dim82-83-gamma72-antipodal-tails', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim82-83-gamma72-antipodal-tails', 'verify.py: exact algebraic tail Gram and all three horizontal profile replays')
_package = 'dim68-outer-signed-banks'
with io.open(os.path.join(IMP, _package, 'verification.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
add(68, _row['lower_bound'], _package, 'verify.py: exact outer sparse banks and pointwise atlas refill')

# Reconcile the current certificate packages with the historical registry.
# These ledgers are count checks. run_all.py replays the corresponding geometry.
for _package, _script in (
        ('dim59-p48-signed103', 'verify.py'),
        ('dim60-joint-parity-banks', 'verify.py'),
        ('dim61-joint-hamming-transfer', 'verify.py'),
        ('dim62-dg-fourth-kerdock', 'verify.py'),
        ('dim81-gamma72-d9-octad', 'verify.py'),
        ('dim82-83-gamma72-norm4-tail-weave', 'verify.py'),
        ('dim90-qr16-constant-rails', 'verify.py'),
        ('dim94-95-concentrated-six-coordinate-supports', 'verify.cjs'),
        ('dim96-concentrated-six-coordinate-supports', 'verify.cjs')):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        _record = json.load(_file)
    _values = (_record['lower_bounds'] if 'lower_bounds' in _record
               else {_record['dimension']: _record['lower_bound']})
    for _d, _n in _values.items():
        add(int(_d), _n, _package, _script + ': exact incremental certificate replay')

for _package, _script, _fields in (
        ('dim33-recentered-dense-split', 'verify.py', {33: 'verified_count'}),
        ('dim34-dense-pair-split', 'verify.py', {34: 'verified_count'}),
        ('dim39-binary-orthoplex-cosets-834460', 'verify.cjs', {39: 'total'}),
        ('dim40-joint-octad-star-rebuild', 'verify.py', {40: 'total'}),
        ('dim64-rank32-outer-banks', 'verify.cjs', {64: 'lower_bound'}),
        ('dim65-66-tag3-hybrid', 'verify.cjs', {65: '65', 66: '66'}),
        ('dim67-balanced-chart-restoration', 'verify.py', {67: 'lower_bound'})):
    with io.open(os.path.join(IMP, _package, 'verification.json'), encoding='utf-8') as _file:
        _record = json.load(_file)
    _values = _record.get('lower_bounds', _record.get('counts', _record))
    for _d, _field in _fields.items():
        add(_d, _values[_field], _package, _script + ': exact layer and angle checks')

# Check the construction ledgers against their respective comparators.
_p48_previous = {}
_p48_exchanges = {}
_p48_pr6 = {51: 52514772, 52: 52613431, 53: 52744740,
            54: 53006672, 55: 53445925, 56: 54362027}
for _package, _dimensions in (
        ('dim49-59-p48-reassignment', range(49, 60)),
        ('dim49-59-p48-exchanges', range(49, 60)),
        ('dim89-96-heads-and-rows', range(89, 97))):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        _records = json.load(_file)
    if [r['dimension'] for r in _records] != list(_dimensions):
        bad(_package + ': missing or repeated dimensions')
    for _r in _records:
        _d = _r['dimension']
        if _package == 'dim49-59-p48-exchanges':
            _p48_exchanges[_d] = _r
        if _d <= 59:
            _size = 52416000 + _r['retained'] + _r['refill'] + _r['pure'] + _r['exceptional'] - _r['retired']
            if _package == 'dim49-59-p48-reassignment':
                _p48_previous[_d] = _size
            elif (_r['previous'] != _p48_previous[_d] or _r['local'] != 16500
                  or _r['comparison'] != _p48_pr6.get(_d, _p48_previous[_d])):
                bad(_package + ': incorrect P48p class size or comparator for %dD' % _d)
        else:
            _size = _r['base'] + _r['added'] - _r['removed']
        if _size != _r['lower_bound'] or _size - _r['comparison'] != _r['gain'] or _r['gain'] <= 0:
            bad(_package + ': inconsistent ledger for %dD' % _d)
        add(_d, _size, _package, 'verify.py: changed layers and exact population ledger')

# The new assignments edit the previous local indices before each isometry.
_package = 'dim49-59-p48-shell'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != list(range(49, 60)):
    bad(_package + ': missing or repeated dimensions')
for _r in _entries:
    _d = _r['dimension']
    _old = _p48_exchanges[_d]
    _size = 52416000 + _r['assigned'] + _r['pure'] + _r['exceptional'] - _r['retired']
    if (any(_r[k] != _old[k] for k in ('classes', 'pure', 'exceptional', 'retired'))
            or _r['comparison'] != _old['lower_bound'] or _r['lower_bound'] != _size
            or not 0 <= _r['removed'] <= _old['retained'] + _old['refill']
            or _r['gain'] != _r['inserted'] - _r['removed']
            or _size - _r['comparison'] != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: all signed assignments, isometries and tail constraints')

# The sign constraints and pairwise distances are checked by the package.
_package = 'dim59-68-binary-projections'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != list(range(59, 69)):
    bad(_package + ': missing or repeated dimensions')
for _r, _old in zip(_entries, [57314009, 86423592, 122604210, 173733268, 234222852, 423994112, 429784834, 437862150, 454699272, 487243034]):
    _d = _r['dimension']
    _size = sum(_r[k] for k in ('dense', 'extra', 'sparse', 'attached', 'four', 'pure'))
    if (_r['comparison'] != _old or _size != _r['lower_bound'] or
            _size - _old != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: binary distances, support intersections, affine checks and mixed products')

# New inner codes replace full 4096 x 256 mode populations.
_package = 'dim94-96-dodecacode-parity'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != [94, 95, 96]:
    bad(_package + ': missing or repeated dimensions')
for _r, _old in zip(_entries, [74152918264, 117102591600, 209304070176]):
    _d = _r['dimension']
    _size = _old + 128 * 32 * _r['changed']
    if (_r['comparison'] != _old or _size != _r['lower_bound'] or _r['per_mode'] != 4096
            or sum(_r['rotations']) != _r['changed'] or _r['changed'] != _r['eligible']
            or _size - _old != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: signed dodecacode, projected distances and changed interfaces')

# The two replacements are disjoint by weight.
_package = 'dim89-93-julin-projections'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != [89, 91, 92, 93]:
    bad(_package + ': missing or repeated dimensions')
for _r, _old in zip(_entries, [15185911314, 25923534172, 34513590376, 49546830840]):
    _d = _r['dimension']
    _size = _old + _r['ten'] + _r['eleven']
    if (_r['comparison'] != _old or _size != _r['lower_bound']
            or _r['ten'] != 11 * 768 * 72 or _r['eleven'] != 982 * 256 * 2
            or _size - _old != _r['gain']):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: punctured axes and missing Julin projections')

# Compare each replacement to its own registered parent, even when another
# package has since overtaken that parent in a different dimension.
def _improved_claims(name):
    with io.open(os.path.join(IMP, name, 'claims.json'), encoding='utf-8') as f:
        return json.load(f)


_package = 'dim59-68-sign-exchanges'
_entries = _improved_claims(_package)
_parents = _improved_claims('dim59-68-binary-projections')
if [r['dimension'] for r in _entries] != list(range(59, 69)):
    bad(_package + ': missing or repeated dimensions')
for _r, _parent in zip(_entries, _parents):
    _d = _r['dimension']
    _old = _parent['lower_bound']
    _size = sum(_r[k] for k in ('dense', 'extra', 'sparse', 'attached', 'four', 'pure', 'weight12'))
    if (_d != _parent['dimension'] or _r['comparison'] != _old or _r['lower_bound'] != _size
            or any(_r[k] != _parent[k] for k in ('dense', 'extra', 'four', 'pure'))
            or _r['weight12'] != {67: 480*128*6, 68: 480*2048}.get(_d, 0)
            or _r['gain'] != _size - _old or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: support pairs, affine signs, translation orbits and 12-site layers')

_package = 'dim86-90-ternary-phases'
_entries = _improved_claims(_package)
if [r['dimension'] for r in _entries] != [86, 87, 88, 90]:
    bad(_package + ': missing or repeated dimensions')
_stock = _improved_claims('dim86-90-qr-pless-phase7906')['lower_bounds']
_hist = _improved_claims('dim86-87-remarked-square') + [_improved_claims('dim88-full-pless-chord-marks')]
for _r, _parent in zip(_entries, _hist):
    _d = _r['dimension']
    _old = _stock[str(_d)]
    _n15, _n12 = _parent['histogram'][0], _parent['histogram'][3]
    _size = _old + _n15*(10206 - 7906) + _n12*(756 - 729)
    if (_d != _parent['dimension'] or (_r['outer15'], _r['outer12']) != (_n15, _n12)
            or _r['comparison'] != _old or _r['lower_bound'] != _size
            or not _r['inherited'] or _r['gain'] != _size - _old):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: ternary phase distances and inherited Pless counts')
_r = _entries[-1]
_old, = [r['lower_bound'] for r in _improved_claims('dim89-96-heads-and-rows') if r['dimension'] == 90]
_size = 2*3**21 + 130944*10206 + _r['small'] + 2*1793
if (_r['comparison'] != _old or _r['core'] != 2*3**21 + 130944*10206
        or _r['qr16'] != 2*1793 or _old != 2*3**21 + 130944*7906 + _r['small'] + 9320
        or _r['lower_bound'] != _size or _r['gain'] != _size - _old):
    bad(_package + ': inconsistent ledger for 90D')
add(90, _size, _package, 'verify.py: shortened QR48, small layers and surviving QR16 phases')

_package = 'dim94-e6-transversal'
_r = _improved_claims(_package)
_old, = [r['lower_bound'] for r in _improved_claims('dim94-96-dodecacode-parity') if r['dimension'] == 94]
_size = _old + (72 - 68)*8**10
if (_r['dimension'] != 94 or _r['comparison'] != _old or _r['dense'] != 72*8**10
        or _r['sparse_including_shifted'] != _old - 68*8**10 or _r['shifted'] != 1064*4096*256
        or _r['with_shifted'] != _r['dense'] + _r['shifted']
        or _r['lower_bound'] != _size or _r['gain'] != _size - _old):
    bad(_package + ': inconsistent ledger for 94D')
add(94, _size, _package, 'verify.py: Z8 source, 72 E6 heads and sparse transfer')

# Check the seven Leech variants against both the preceding registry and the public inputs.
_package = 'dim25-31-leech-recombinations'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
if [r['dimension'] for r in _changes] != list(range(25, 32)):
    bad(_package + ': missing or repeated dimensions')
for _r, _base, _target in zip(_changes, [197586, 201214, 209884, 224656, 232515, 249336, 251942],
                             [197600, 201236, 210108, 225072, 232932, 249856, 255152]):
    _d = _r['dimension']
    _size = 196560 - _r['omitted'] + _r['lifts'] + _r['rays']
    if (_r['equator'] != 196560 - _r['omitted'] or _r['comparison'] != _base
            or not (_r['lower_bound'] == _size == _r['published'] == _target)
            or _size - _base != _r['gain'] or _r['gain'] <= 0
            or _r['initial_unpaired'] == _r['final_unpaired']):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: all pairs, height intervals and antipodal components')

# The new 38D arrangement matches the preceding count. In 39D the same
# construction also admits a double circulant on twenty of the body sites.
_package = 'dim38-39-linked-qr48'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != [38, 39]:
    bad(_package + ': missing or repeated dimension')
for _r, _d, _oct, _base in zip(_entries, (38, 39), (3477, 4332), (775548, 1016212)):
    _dense = (16*(_d-36) + 8)*8192
    _roots = 2*_d*(_d-1)
    _extra = 2**10 if _d == 39 else 0
    _n = _dense + 128*_oct + _roots + _extra
    if ((_r['dense'], _r['octads'], _r['roots'], _r['added']) != (_dense, _oct, _roots, _extra)
            or (_r['comparison'], _r['lower_bound'], _r['gain']) != (_base, _n, _n-_base)
            or _r['pairs'] != _n*(_n-1)//2 or not re.fullmatch('[0-9a-f]{64}', _r['raw_int8_sha256'])):
        bad(_package + ': inconsistent layer counts in %dD' % _d)
    add(_d, _n, _package, 'verify.py checks centered QR48 translates, all sparse layers and the 39D extension')

# Shortening QR48 on a weight-twelve word leaves 13 free binary signs.
_package = 'dim38-39-dodecad'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_expected = []
for _d, _oct, _prev in [(38, 3477, 711036), (39, 4332, 951700)]:
    _translates = 16*(_d-36) + 8
    _dense = _translates * 8192
    _roots = 2*_d*(_d-1)
    _n = _dense + 128*_oct + _roots
    _expected.append(dict(dimension=_d, translates=_translates, dense=_dense, octads=_oct,
                          roots=_roots, comparison=_prev, lower_bound=_n, gain=_n-_prev))
if _changes != _expected:
    bad(_package + ': inconsistent QR48 translate counts')
else:
    for _row in _changes:
        add(_row['dimension'], _row['lower_bound'], _package,
            'verify.py: shortened code, all translate differences, signed octads and roots')

# Check each signed construction against its own dated or preceding repository count.
for _package, _dimensions, _comparisons in (
        ('dim37-orthogonal-tails', [37], [601356]),
        ('dim37-two-octad-extension', [37], [601108]),
        ('dim38-projected-line', [38], [710652]),
        ('dim38-five-sign-cosets', [38], [710524]),
        ('dim38-40-projective-sign-layers', [38, 39, 40], [710012, 950676, 1351600]),
        ('dim35-reciprocal-star-exchange', [35], [456468]),
        ('dim38-40-two-projective-lines', [38, 39, 40], [695800, 885964, 1270640]),
        ('dim34-38-signed-support-extensions', [34, 35, 37, 38], [404280, 456460, 599636, 685644]),
        ('dim32-antipodal-orbits', [32], [352992]),
        ('dim33-38-joint-sign-exchanges', [33, 34, 38], [375736, 404216, 685512]),
        ('dim35-37-octad-rebuild', [35, 36, 37], [456344, 537496, 594440]),
        ('dim39-signed-octad-exchanges', [39], [840980]),
        ('dim39-40-five-block-orbits', [39, 40], [840980, 1212400])):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        _changes = json.load(_file)
    if [r['dimension'] for r in _changes] != _dimensions:
        bad(_package + ': missing or repeated dimensions')
    for _r, _base in zip(_changes, _comparisons):
        _d = _r['dimension']
        _size = (_r['dense'] + 128 * _r['full_supports'] + _r['partial_points']
                 + 16 * _r['star_banks'] + 4 * _r['root_edges'])
        if _package == 'dim37-orthogonal-tails':
            with io.open(os.path.join(IMP, _package, 'supports.txt'), encoding='ascii') as _file:
                _octads = [int(x) for x in _file]
            if (_octads != sorted(set(_octads)) or any(not 0 < t < 2**37 or bin(t).count('1') != 8 for t in _octads)
                    or len(_octads) != 2570 or _r['full_supports'] != len(_octads)
                    or _r['dense'] != 2**17 + 34*4096 or _r['partial_points'] != 3*64
                    or _r['star_banks'] != 15 or _r['root_edges'] != 37*36//2-50
                    or _r['pairs'] != _size*(_size-1)//2 or 2*_r['antipodes'] != _size
                    or not re.fullmatch('[0-9a-f]{64}', _r['raw_int8_sha256'])):
                bad(_package + ': inconsistent dense, octad, star or root counts')
        if _package == 'dim38-projected-line':
            if _r['line_points'] != 1024 or _size + 640 != _base:
                bad(_package + ': inconsistent projected line count')
            _size += _r['line_points']
        if _package == 'dim38-five-sign-cosets':
            if _r['line_points'] != 640 or _size + 512 != _base:
                bad(_package + ': inconsistent 38D coset count')
            _size += _r['line_points']
        if _package == 'dim38-40-projective-sign-layers':
            if _r['line_points'] != {38: 512, 39: 1024, 40: 4096}[_d] or _size != _base:
                bad(_package + ': inconsistent projective layers for %dD' % _d)
            _size += _r['line_points']
        if _d == 32 and (_size != _r['published'] or _size != 353024 or 2 * _r['antipodal_pairs'] != _size):
            bad(_package + ': inconsistent 32D antipodal comparison')
        if (_r['comparison'] != _base or _r['lower_bound'] != _size
                or _size - _base != _r['gain'] or _r['gain'] <= 0):
            bad(_package + ': inconsistent ledger for %dD' % _d)
        _checks = ('dense differences, signed octads, roots and the projected line code'
                   if _package == 'dim38-projected-line'
                   else 'all dense differences, signed supports, stars and roots')
        add(_d, _size, _package, 'verify.py: ' + _checks)

# Count full products of the four E8 block alphabets and the two extensions.
_package = 'dim32-34-four-e8-blocks'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_core = 4*240 + 90*16**2 + 5520*16*2**2 + 2*1352*2**4
if [r['dimension'] for r in _changes] != [32, 33, 34]:
    bad(_package + ': missing or repeated dimensions')
for _r, _base, _words, _poles in zip(_changes, [353024, 375804, 404284], [0, 156, 344], [0, 2, 6]):
    _size = _core + 16*_words + _poles
    if (_r['comparison'] != _base or _r['lower_bound'] != _size or _r['gain'] != _size - _base
            or _r['tail_words'] != _words or _r['poles'] != _poles):
        bad(_package + ': inconsistent four-block population ledger')
    add(_r['dimension'], _size, _package, 'verify.py: all E8 lift distances, product pairs and extra coordinates')

# Refit short bodies from 18 families in the 42D affine section.
_package = 'dim42-eighteen-families'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_n = 1991475 - 44851 + 47795
if _changes != [dict(dimension=42, parent=1991475, removed=44851, inserted=47795,
                     comparison=1992777, lower_bound=_n, gain=_n-1992777)]:
    bad(_package + ': inconsistent 42D exchange counts')
else:
    add(42, _n, _package, 'verify.py: joint fit of 18 short-body families and their neighbors')

# Two larger exchanges from the projected and unprojected 42D families.
_package = 'dim41-42-neighbor-exchanges'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_expected = []
for _d, _base, _parent, _rm, _ins in [
        (41, 1460103, 1460064, 2923, 3031),
        (42, 1991475, 1991475, 21009, 22311)]:
    _n = _parent - _rm + _ins
    _expected.append(dict(dimension=_d, parent=_parent, removed=_rm, inserted=_ins,
                          comparison=_base, lower_bound=_n, gain=_n-_base))
if _changes != _expected:
    bad(_package + ': inconsistent 41D or 42D exchange counts')
else:
    for _row in _changes:
        add(_row['dimension'], _row['lower_bound'], _package,
            'verify.py: exact exchanges on the 42D section and its projection')

# Add three groups of 1,161 points to the 45D section.
_package = 'dim45-nine-movable-groups'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_fixed = 6656040 + 1161 + 3*9072 + 256 + 216 + 3*6318
_refitted = 3*(133272+188568)
_added = 3*1161
_total = _fixed+_refitted+_added
if _changes != [dict(dimension=45, comparison=7669363, fixed=_fixed, refitted=_refitted,
                     inserted=_added, removed=0, gain=_added, lower_bound=_total)]:
    bad(_package + ': inconsistent 45D group counts')
else:
    add(45, _total, _package, 'verify.py: joint fit, angular bounds and integral contact tests')

# Insert both signs on eleven orthogonal lines, retaining all original positions.
_package = 'dim45-eleven-lines'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_fixed = 6656040 + 1161 + 3*9072 + 256 + 216 + 3*6318
_refitted = 3*(133272+188568+1161)
_parent = _fixed+_refitted
_total = _parent+2*11
if _changes != [dict(dimension=45, parent=_parent, fixed=_fixed, refitted=_refitted,
                     inserted=22, removed=0, comparison=7672849, gain=_total-7672849,
                     lower_bound=_total)]:
    bad(_package + ': inconsistent 45D line counts')
else:
    add(45, _total, _package, 'verify.py: orthogonal lines, angular bounds and integral pair tests')

# Start from the 41D projection, before the earlier polar exchange.
_package = 'dim41-short-body-exchange'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_total = 1460064 - (42+72) + (54+72+27)
if _changes != [dict(dimension=41, projected=1460064, removed=114, inserted=153,
                     comparison=1460076, lower_bound=_total, gain=_total-1460076)]:
    bad(_package + ': inconsistent 41D exchange counts')
else:
    add(41, _total, _package, 'verify.py: projection cutoffs, deletions and exact ray tests')

# The 43D exchange uses the preceding 438 families as its starting code.
_package = 'dim43-coupled-displacements'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_inserted = 10*495 + 104
_removed = 495 + 542
if _changes != [dict(dimension=43, comparison=2943213, added=_inserted, removed=_removed,
                     movable=36*9180+27*495+684, lower_bound=2943213+_inserted-_removed,
                     gain=_inserted-_removed)]:
    bad(_package + ': inconsistent displacement and exchange counts')
else:
    add(43, _changes[0]['lower_bound'], _package,
        'verify.py: joint displacement bounds and integral contact tests')

# New affine sections in 43D and 45D, each with a separate exact replay.
_package = 'dim43-45-rebuilt-sections'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_expected_sections = [
    dict(dimension=43, fixed=1084590+1389900+45*9180+103*495+4638, adjusted=0,
         lower_bound=2943213, comparison=2921672, gain=21541),
    dict(dimension=45, fixed=6656040+1161+3*9072+256+216+3*188568+3*6318,
         adjusted=3*133272, lower_bound=7669363, comparison=7668879, gain=484)]
if _changes != _expected_sections:
    bad(_package + ': inconsistent section populations')
else:
    for _r in _changes:
        _dim = _r['dimension']
        if (_r['fixed'] + _r['adjusted'] != _r['lower_bound'] or
                _r['comparison'] + _r['gain'] != _r['lower_bound']):
            bad(_package + ': section population sum mismatch')
        add(_dim, _r['lower_bound'], _package,
            'verify43.py: 438 complete affine families' if _dim == 43 else
            'verify45.py: 16 groups and exact displacement and contact checks')

# Recount the 31D construction from its three octad assignments.
_package = 'dim31-three-octads'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _r = json.load(_file)
with io.open(os.path.join(IMP, _package, 'design.txt'), encoding='ascii') as _file:
    _plan = [line.split() for line in _file if line.strip()]
def _octad_counts(kind):
    return [sum(line[:2] == [kind, str(j)] for line in _plan) for j in range(3)]
_groups = _octad_counts('group')
_edges = _octad_counts('edge')
_size = 196560 + 1024*sum(_groups) + 64*sum(_edges) + 3*63*32 + 84
if (_groups != _r['groups'] or _edges != _r['edges'] or _r['dimension'] != 31 or
        _r['comparison'] != 255152 or _r['lower_bound'] != _size or
        _r['gain'] != _size - 255152 or _r['pairs'] != _size*(_size-1)//2):
    bad(_package + ': inconsistent three-octad count')
add(31, _size, _package, 'verify.py and check_pairs.cpp check all signed pairs of the integer construction')

# Recount the 31D products in three full blocks and a section.
_package = 'dim31-e7-hexagons'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _r = json.load(_file)
with io.open(os.path.join(IMP, _package, 'four.txt'), encoding='ascii') as _file:
    _words = [line.strip() for line in _file]
_size = 3*240 + 126 + 45*256 + 21*192 + 3194*64 + 644*48 + 16*len(_words)
if (len(_words) != len(set(_words)) or len(_words) != _r['four'] or
        not all(re.fullmatch(r'[0-9a-f]{8}', w) for w in _words) or
        _r['dimension'] != 31 or _r['comparison'] != 256516 or _r['lower_bound'] != _size or
        _r['gain'] != _size - 256516 or _r['pairs'] != _size*(_size-1)//2):
    bad(_package + ': inconsistent E7 section count')
add(31, _size, _package, 'verify.py checks all products and shell saturation, check_pairs.cpp checks all coordinate pairs')

# Two successive 31D lists use the same local matching rules.
for _package, _base, _script in (
        ('dim31-e7-line-matchings', 275726, 'verify.py'),
        ('dim31-sevenfold-rematching', 277078, 'verify_orbits.py')):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        _r = json.load(_file)
    with io.open(os.path.join(IMP, _package, 'four.txt'), encoding='ascii') as _file:
        _words = _file.read().splitlines()
    _lost = sum(int(k)*v for k, v in _r['losses'].items())
    _edges = 29424 - _lost
    _size = 3*240 + 126 + 45*256 + 21*192 + 8*_edges + 16*len(_words)
    if (len(_words) != len(set(_words)) or len(_words) != _r['four'] or
            not all(re.fullmatch(r'[0-9a-f]{8}', w) for w in _words) or
            sum(_r['losses'].values()) != 14472 or _r['edges'] != _edges or
            _r['dimension'] != 31 or _r['comparison'] != _base or _r['lower_bound'] != _size or
            _r['gain'] != _size - _base or _r['gain'] <= 0 or _r['pairs'] != _size*(_size-1)//2):
        bad(_package + ': inconsistent heavy-line count')
    add(31, _size, _package, _script + ' checks line matchings and shell saturation, check_pairs.cpp checks all coordinate pairs')

_package = 'dim25-orbit-replacement'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _r = json.load(_file)
_size = _r['shell'] + _r['circles'] + _r['split'] + _r['extra']
if (_r['dimension'] != 25 or _r['comparison'] != 197600 or _r['gain'] != 1
        or _r['shell'] != 196560 or _r['circles'] != 971 or _r['split'] != 66 or _r['extra'] != 4
        or _r['unchanged'] + _r['displaced'] + 2*_r['circles'] + _r['split'] != _r['shell']
        or _r['lower_bound'] != _size or _size != _r['comparison'] + _r['gain']
        or _r['pairs'] != _size*(_size-1)//2 or _r['contacts'] != 435574658):
    bad(_package + ': inconsistent 25D orbit replacement')
add(25, _size, _package, 'verify.py checks all integer directions and check_pairs.cpp verifies all pairs independently')

_package = 'dim29-sign-orbits'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _r = json.load(_file)
_size = 232932 - _r['removed'] + _r['added']
if (_r['dimension'] != 29 or _r['comparison'] != 232932 or _r['gain'] != _size - 232932 or
        _size != _r['lower_bound'] or _size != 232936 or _r['pairs'] != _size*(_size-1)//2 or
        2*_r['antipodal_pairs'] != _size or _r['contacts'] != 395142688 or _r['family_size'] < 2**411):
    bad(_package + ': inconsistent 29D exchange')
add(29, _size, _package, 'verify.py --family checks the section, every pair and the independent choices, check_pairs.cpp verifies the antipodal example')

_package = 'dim30-antipodal-exchange'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _r = json.load(_file)
_size = 249856 - _r['removed'] + _r['added']
if (_r['dimension'] != 30 or _r['comparison'] != 249856 or _r['gain'] != _size - 249856 or
        _size != _r['lower_bound'] or _size != 249860 or _r['pairs'] != _size*(_size-1)//2 or
        2*_r['antipodal_pairs'] != _size or _r['contacts'] != 381002944):
    bad(_package + ': inconsistent 30D exchange')
add(30, _size, _package, 'verify.py reconstructs the exchanges and verifies all pairs, check_pairs.cpp checks the coordinates independently')

# New triangle orientations and 1,600 pairs of four-root products.
_package = 'dim32-34-e8-tournaments'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_core = 4*240 + 90*256 + 4*(3*420+120)*64 + 2*1600*16
if [r['dimension'] for r in _changes] != [32, 33, 34]:
    bad(_package + ': missing or repeated dimensions')
for _r, _base in zip(_changes, [420544, 423042, 426054]):
    _d = _r['dimension']
    _extra = (_d-32)*(2 + 4*8*32*2) + (4*16*4 if _d == 34 else 0)
    _size = _core + _extra
    if (_r['comparison'] != _base or _r['lower_bound'] != _size or
            _r['gain'] != _size - _base or _r['extra'] != _extra):
        bad(_package + ': inconsistent tournament population ledger')
    add(_d, _size, _package, 'verify.py: all lift sets, product pairs, orthogonal extensions and 32D shell saturation')

# A common section with three-root packets on one, three or six lines.
_package = 'dim33-35-e8-packets'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
_expected_packets = []
for _d, _base, _lines in [(33, 430530, 1), (34, 432836, 3), (35, 456472, 6)]:
    with io.open(os.path.join(IMP, _package, 'd%d.json' % _d), encoding='utf-8') as _file:
        _counts = [len(_line) for _line in json.load(_file)]
    if len(_counts) != _lines:
        bad(_package + ': wrong number of packet lists')
    _size = 428480 + 128*sum(_counts) + 2*_lines
    _expected_packets.append(dict(dimension=_d, comparison=_base, lower_bound=_size,
                                  gain=_size-_base, packets=_counts, poles=2*_lines))
if _changes != _expected_packets:
    bad(_package + ': inconsistent packet population ledger')
else:
    for _r in _changes:
        add(_r['dimension'], _r['lower_bound'], _package,
            'verify.py: all four-block lift products, packets and poles')

# Count the selected antipodal pairs in each root word. The verifier regenerates
# the occupancy of every signed edge from these words.
_package = 'dim31-35-e8-signed-cycles'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != [31, 34, 35]:
    bad(_package + ': missing or repeated dimension')
for _r, _base, _m, _extras in zip(_entries, (277606, 457340, 486980), (0, 3, 6), (0, 132, 396)):
    _d = _r['dimension']
    _fixed = 16398 if _d == 31 else 24000
    with io.open(os.path.join(IMP, _package, 'd%d.txt' % _d), encoding='ascii') as _file:
        _words = _file.read().splitlines()
    if (not _words or _words != sorted(set(_words)) or
            len(set(w[:10] for w in _words)) != len(_words) or
            any(not re.fullmatch('[0-9a-f]{12}', w) for w in _words)):
        bad(_package + ': word list in %dD' % _d)
    _counts = [0]*(_m+1)
    _partial = 0
    for _word in _words:
        _row = bytes.fromhex(_word)
        _line, _mask = _row[4:]
        if (not _mask or _line > _m or _row[:5].count(0) != 1 or
                any(v and bin((v >> 4) & v).count('1') % 2 != 1 for v in _row[:4])):
            bad(_package + ': invalid root word in %dD' % _d)
        _counts[_line] += 2*bin(_mask).count('1')
        _partial += _mask != 255
    _edges = _r['edges']
    _size = _fixed + _edges + sum(_counts) + _extras
    if (_counts != _r['root_layers'] or _r['partial_words'] != _partial or
            (_fixed, _extras) != (_r['fixed'], _r['poles_and_long']) or
            _edges % 2 or not 0 <= 2*_r['partial_edges'] <= _edges <= (235392 if _d == 31 else 353280) or
            _size != _r['lower_bound'] or _r['comparison'] != _base or _size <= _base or
            _r['gain'] != _size - _base or _r['pairs'] != _size*(_size-1)//2 or
            not re.fullmatch('[0-9a-f]{64}', _r['sha256'])):
        bad(_package + ': inconsistent population in %dD' % _d)
    add(_d, _size, _package, 'verify.py refills signed cycles and checks every pair of lift products')

# The entire four-root layer is explicit. Both kinds of triangle can lose edges.
for _package, _comparisons, _dimensions in (
        ('dim34-35-e8-tail-exchange', (457070, 486836), [34, 35]),
        ('dim33-35-e8-joint-exchanges', (442754, 457038, 486564), [33, 34, 35]),
        ('dim33-35-e8-flexible-triangles', (442594, 456590, 482228), [33, 34, 35])):
    with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
        _entries = json.load(_file)
    if [r['dimension'] for r in _entries] != _dimensions:
        bad(_package + ': missing or repeated dimension')
    for _r, _base in zip(_entries, _comparisons):
        _d = _r['dimension']
        _m = {33: 1, 34: 3, 35: 6}[_d]
        _poles, _long = 2*_m, 384*(_d == 35)
        if _package == 'dim34-35-e8-tail-exchange':
            if _d == 34:
                _poles, _long = 4, 128
            if (_r['poles'], _r['long_layer']) != (_poles, _long):
                bad(_package + ': invalid tail population in %dD' % _d)
        with io.open(os.path.join(IMP, _package, 'd%d.txt' % _d), encoding='ascii') as _file:
            _parts = [part.splitlines() for part in _file.read().strip().split('\n\n')]
        if (len(_parts) != 1 + _m or any(not part or part != sorted(set(part)) or
                any(not re.fullmatch('[0-9a-f]{8}', w) for w in part) for part in _parts)):
            bad(_package + ': word list in %dD' % _d)
        _counts = list(map(len, _parts))
        _size = 377280 + 16*sum(_counts) + _poles + _long - 8*(_r['equal_loss'] + _r['distinct_loss'])
        if (_counts != [_r['four']] + _r['lines'] or _size != _r['lower_bound'] or
                not 0 <= _r['reversed_pairs'] <= _r['distinct_loss'] <= 1680*8*3 or
                not 0 <= _r['equal_loss'] <= 480*8 or not 0 <= _r['moved'] <= 480*8 - _r['equal_loss'] or
                _r['comparison'] != _base or _r['gain'] != _size - _base or _size <= _base or
                _r['pairs'] != _size*(_size-1)//2 or not re.fullmatch('[0-9a-f]{64}', _r['sha256'])):
            bad(_package + ': inconsistent population in %dD' % _d)
        add(_d, _size, _package, 'verify.py moves equal roots independently and checks every pair of lift products')

# Count each truncated eight-point edge separately from the 16-point root words.
_package = 'dim33-35-e8-partial-triangles'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != [33, 34, 35]:
    bad(_package + ': missing or repeated dimension')
for _r, _base, _m in zip(_entries, (442530, 456534, 482140), (1, 3, 6)):
    _d = _r['dimension']
    with io.open(os.path.join(IMP, _package, 'd%d.txt' % _d), encoding='ascii') as _file:
        _parts = [part.splitlines() for part in _file.read().strip().split('\n\n')]
    if (len(_parts) != 1 + _m or any(not part or part != sorted(set(part)) or
            any(not re.fullmatch('[0-9a-f]{8}', w) for w in part) for part in _parts)):
        bad(_package + ': word list in %dD' % _d)
    _counts = list(map(len, _parts))
    _size = 423360 + 16*sum(_counts) + 2*_m + 384*(_d == 35) - 8*_r['missing_edges']
    if (_counts != [_r['extras']] + _r['lines'] or _size != _r['lower_bound'] or
            not 0 <= _r['reversed_pairs'] <= _r['missing_edges'] <= 1680*8 or
            _r['comparison'] != _base or _r['gain'] != _size - _base or _size <= _base or
            _r['pairs'] != _size*(_size-1)//2 or not re.fullmatch('[0-9a-f]{64}', _r['sha256'])):
        bad(_package + ': inconsistent population in %dD' % _d)
    add(_d, _size, _package, 'verify.py reconstructs the surviving edges and checks all lift products')

# Keep two edges on the one heavy line that loses both complete orientations.
_package = 'dim32-e8-trimmed-triangle'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='ascii') as _file:
    _r = json.load(_file)
with io.open(os.path.join(IMP, _package, 'extra.txt'), encoding='ascii') as _file:
    _words = _file.read().splitlines()
_size = 4*240 + 90*256 + 480*64 + (1680*8*3 - 1)*8 + (2880 + len(_words))*16
_products = 4 + 90 + 480 + 3*(1680 + 265) + 2880 + len(_words)
if (_words != sorted(set(_words)) or any(not re.fullmatch('[0-9a-f]{8}', w) for w in _words)
        or len(_words) != 531 or not re.fullmatch('[0-9a-f]{64}', _r['sha256'])
        or _r != dict(dimension=32, comparison=431840, frame=2880, extras=len(_words),
                      split=265, removed=8, products=_products, lower_bound=_size,
                      gain=_size-431840, pairs=_size*(_size-1)//2, sha256=_r['sha256'])):
    bad(_package + ': inconsistent 32D word list or population')
add(32, _size, _package, 'verify.py checks all lift products and the coordinate digest')

# Count the 36D products on the twelve D4 lines.
_package = 'dim36-e8-reoriented-triangles'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
with io.open(os.path.join(IMP, _package, 'd36.json'), encoding='utf-8') as _file:
    _section36 = json.load(_file)
_counts = [0]*12
if len(_section36['seed']) != 12 or len(_section36['templates']) != 2:
    bad(_package + ': wrong number of seed or template lists')
_partners36 = (0, 1, 4, 5, 2, 3, 8, 9, 6, 7, 10, 11)
for _j, _line in enumerate(_section36['seed']):
    for _code in _line:
        _x = bytes.fromhex(_code)[1] % 16
        _twin = _x ^ ((_x >> 2) & 1) ^ (_x >> 3)
        if _x not in (2, 13, 15):
            _counts[_j] += 8
        if _twin not in (2, 13, 15):
            _counts[_partners36[_j]] += 8
for _j, _line in enumerate(_section36['templates']):
    for _start in (2, 4, 6, 8):
        _counts[_start+_j] += len(_line)
_trim36 = _section36['trim']
if (len(_section36['add']) != 12 or sum(map(len, _section36['add'])) != 16 or
        len(_trim36) != 4 or any(len(set(v)) != 8 or len(v) != 8 for v in _trim36.values())):
    bad(_package + ': inconsistent partial triangle exchange')
for _j, _line in enumerate(_section36['add']):
    _counts[_j] += len(_line)
_lost36 = sum((16 - len(v))*4 for v in _trim36.values())
_size = 4*240 + 90*256 + 5520*64 - _lost36 + 2960*16 + sum(_counts)*16 + 24 + 24*4*16
_products = 4 + 90 + 5520 + 2960 + 2*sum(_counts) + 24 + 24*4
if (len(_counts) != 12 or len(set(bytes.fromhex(_section36['flip']))) != 60 or
        _size <= 538136 or _entries != [dict(dimension=36, comparison=538136,
                                            lower_bound=_size, gain=_size-538136,
                                            triples=_counts, products=_products)]):
    bad(_package + ': inconsistent 36D population')
add(36, _size, _package, 'verify.py checks all lift products and check_pairs.cpp checks all coordinate pairs')

# Each triangle in the expanded table has a single heavy line. Its three
# signs give eight points. The signs in Q and Y each give sixteen points.
_package = 'dim36-e8-line-exchange'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
with np.load(os.path.join(IMP, _package, 'best.npz'), allow_pickle=False) as _data:
    _tri, _four, _three = (len(_data[k]) for k in ('T', 'Q', 'Y'))
    _by_line = np.bincount(_data['UM'], minlength=12).tolist()
_size = 24000 + 24 + 24*64 + 8*_tri + 16*(_four+_three)
if (len(_entries) != 1 or (_tri, _four, _three) != (44128, 2971, 7600)
        or _by_line != [512]*2 + [694]*8 + [512]*2 or _entries[0]['triples'] != _by_line
        or _entries[0]['four_root_products'] != _four or _entries[0]['dimension'] != 36
        or _entries[0]['comparison'] != 547416 or _entries[0]['gain'] != _size-547416
        or _entries[0]['lower_bound'] != _size or _entries[0]['pairs'] != _size*(_size-1)//2
        or 2*_entries[0]['antipodes'] != _size
        or not re.fullmatch('[0-9a-f]{64}', _entries[0]['raw_int8_sha256'])):
    bad(_package + ': inconsistent 36D product counts')
add(36, _size, _package, 'verify.py rebuilds the exchange and checks every pair of products')

# Count the 31D matchings and the 32–35D root products in the new certificates.
_package = 'dim31-35-e8-exchanges'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _entries = json.load(_file)
if [r['dimension'] for r in _entries] != list(range(31, 36)):
    bad(_package + ': missing or repeated dimension')
for _r, _base in zip(_entries, (277598, 431840, 442370, 456454, 481996)):
    _d = _r['dimension']
    with io.open(os.path.join(IMP, _package, 'd%d.txt' % _d), encoding='ascii') as _file:
        _words = _file.read().splitlines()
    _lines = []
    if _d > 32:
        with io.open(os.path.join(IMP, _package, 'lines%d.txt' % _d), encoding='ascii') as _file:
            _lines = [part.splitlines() for part in _file.read().strip().split('\n\n')]
    if (len(_lines) != {31: 0, 32: 0, 33: 1, 34: 3, 35: 6}[_d] or
            any(not block or block != sorted(set(block)) or
                any(not re.fullmatch('[0-9a-f]{8}', w) for w in block)
                for block in [_words] + _lines)):
        bad(_package + ': malformed word list in %dD' % _d)
    if _d == 31:
        _size = 16398 + 8*_r['edges'] + 16*len(_words)
        _ok = len(_words) == _r['four'] and 0 <= _r['edges'] <= 29424
    else:
        _counts = list(map(len, _lines))
        _size = 423360 + 16*(len(_words) + sum(_counts)) + 2*len(_lines) + 384*(_d == 35)
        _ok = len(_words) == _r['extras'] and _r['lines'] == _counts and 0 <= _r['split'] <= 1680
    if (not _ok or _size != _r['lower_bound'] or _r['pairs'] != _size*(_size-1)//2 or
            _r['comparison'] != _base or _r['gain'] != _size - _base or
            _size < _base or (_size == _base and _d != 32) or
            not re.fullmatch('[0-9a-f]{64}', _r['sha256'])):
        bad(_package + ': inconsistent population in %dD' % _d)
    add(_d, _size, _package, 'verify.py checks all lift products and check_pairs.cpp checks all coordinate pairs')

# Orient the triangles independently for the eight pairs of each heavy label.
_package = 'dim32-e8-split-triangles'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _claim = json.load(_file)
with io.open(os.path.join(IMP, _package, 'extra.txt'), encoding='ascii') as _file:
    _extras = _file.read().splitlines()
_size = 4*240 + 90*256 + 480*64 + 1680*8*3*8 + (2880 + len(_extras))*16
if (len(_extras) != 529 or len(set(_extras)) != 529 or
        any(not re.fullmatch('[0-9a-f]{8}', s) for s in _extras) or
        _claim != dict(dimension=32, comparison=430848, frame=2880, removed=0,
                       extras=529, split=256, lower_bound=_size, gain=_size-430848)):
    bad(_package + ': inconsistent 32D split triangle ledger')
else:
    add(32, _size, _package, 'verify.py: all antipodal pairs, products and 32D shell saturation')

# A 32D frame from two alternating forms and a separate orientation per heavy position.
_package = 'dim32-e8-alternating-forms'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _claim = json.load(_file)
with io.open(os.path.join(IMP, _package, 'extra.txt'), encoding='ascii') as _file:
    _extras = _file.read().splitlines()
_size = 4*240 + 90*256 + 4*(3*420+120)*64 + (2*(480+60*16) + len(_extras))*16
if (len(_extras) != 468 or len(set(_extras)) != 468 or
        _claim != dict(dimension=32, comparison=428480, equal_pairs=480, cycles=60,
                       extras=468, lower_bound=_size, gain=_size-428480)):
    bad(_package + ': inconsistent 32D word counts or population ledger')
else:
    add(32, _size, _package, 'verify.py: all lift sets, products and 32D shell saturation')

# Replace the individual additions in the preceding 45D code with three full shells.
_package = 'dim45-three-new-shells'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
if _changes != [dict(dimension=45, fixed=7400091, adjusted=3*89596, lower_bound=7668879,
                     comparison=7656159, gain=12720)]:
    bad(_package + ': inconsistent 45D population ledger')
else:
    _r = _changes[0]
    if (_r['fixed'] + _r['adjusted'] != _r['lower_bound'] or
            _r['comparison'] + _r['gain'] != _r['lower_bound']):
        bad(_package + ': 45D sum mismatch')
    add(45, _r['lower_bound'], _package, 'verify.py: three additional shells and exact checks of individual displacements')

# The 43D exchange uses the preceding configuration. The other two
# constructions rebuild the 44D rotation and the 45D exchange from earlier bases.
_package = 'dim43-45-wider-exchanges'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
if [r['dimension'] for r in _changes] != [43, 44, 45]:
    bad(_package + ': missing or repeated dimensions')
for _r, _base, _keep, _extra in zip(_changes, [2921660, 4940969, 7656143],
                                     [2921660-104, 4940961, 7656010-1897],
                                     [116, 19, 2046]):
    _d = _r['dimension']
    _size = _keep + _extra
    if (_r['comparison'] != _base or _r['retained'] != _keep or _r['added'] != _extra
            or _r['lower_bound'] != _size or _size - _base != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: local exchanges and a common rotation with exact displacement bounds')

# The new 41D section and the simultaneous changes in 43D, 44D and 45D.
_package = 'dim41-45-coupled-exchanges'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
if [r['dimension'] for r in _changes] != [41, 43, 44, 45]:
    bad(_package + ': missing or repeated dimensions')
for _r, _base, _keep, _extra in zip(_changes, [1460074, 2921627, 4940965, 7656010],
                                     [1460064-42, 2921627-1, 4940961, 7656010-942],
                                     [54, 34, 8, 1075]):
    _d = _r['dimension']
    _size = _keep + _extra
    if (_r['comparison'] != _base or _r['retained'] != _keep or _r['added'] != _extra
            or _r['lower_bound'] != _size or _size - _base != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: projection, coupled exchanges and exact rotation on inherited sections')

# Check the changes against the published December 17 witnesses.
_package = 'dim41-45-tilted-exchanges'
with io.open(os.path.join(IMP, _package, 'claims.json'), encoding='utf-8') as _file:
    _changes = json.load(_file)
if [r['dimension'] for r in _changes] != [41, 43, 44, 45]:
    bad(_package + ': missing or repeated dimensions')
for _r, _base, _deleted in zip(_changes, [1460070, 2921612, 4940964, 7656005], [58, 0, 0, 30]):
    _d = _r['dimension']
    _size = _r['retained'] + _r['added']
    if (_r['comparison'] != _base or _r['retained'] != _base - _deleted
            or _r['lower_bound'] != _size or _size - _base != _r['gain'] or _r['gain'] <= 0):
        bad(_package + ': inconsistent ledger for %dD' % _d)
    add(_d, _size, _package, 'verify.py: exact exchanges and relative rotation with inherited section data')

# The earlier 45D result needs a partial-family comparison in addition to shell counts.
_package = 'dim45-p48m-partial-section'
with io.open(os.path.join(IMP, _package, 'witness.json'), encoding='utf-8') as _file:
    _partial = json.load(_file)
with io.open(os.path.join(IMP, _package, 'verification.json'), encoding='utf-8') as _file:
    _proof45 = json.load(_file)
if (_proof45['status'] != 'PASS' or _proof45['dimension'] != 45
        or _proof45['points'] != _partial['count']
        or _proof45['complete_families'] != len(_partial['families'])
        or _proof45['individual_points'] != len(_partial['tilted'])
        or _proof45['pure_heads'] != _partial['pure_head']):
    bad('45D partial section and verification record disagree')
add(45, _partial['count'], _package, 'verify.py: lattice minimum, affine moments, tilted directions and exact comparison shells')

# 5 December: the enlarged atlas and two signed/rotated coordinate exchanges.
for _d in (67, 68):
    _package = 'dim67-68-expanded-hyperplane-palette'
    with io.open(os.path.join(IMP, _package, 'verification%d.json' % _d), encoding='utf-8') as _file:
        _row = json.load(_file)
    add(_d, _row['lower_bound'], _package, 'verify.py: full angular replay of the enlarged atlas and recovered sparse signs')
for _d, _package, _field in ((36, 'dim36-ct-rotation-exchange', 'lower_bound'),
                            (38, 'dim38-joint-sparse-continuation', 'points')):
    with io.open(os.path.join(IMP, _package, 'verification.json'), encoding='utf-8') as _file:
        _row = json.load(_file)
    add(_d, _row[_field], _package, 'verify.py: exact changed-layer geometry and population')

with io.open(os.path.join(IMP, 'dim66-68-dg-rephased-banks', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim66-68-dg-rephased-banks', 'verify.py: simultaneous sign guards and exact DG tail clearances')
with io.open(os.path.join(IMP, 'dim66-68-dg-d4-tail-donors', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim66-68-dg-d4-tail-donors', 'verify.py: exact cubic, sparse parity and atlas clearance')
with io.open(os.path.join(IMP, 'dim65-pair-triple-rails', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-pair-triple-rails', 'verify.mjs: exact grouped angular and retained atlas checks')
with io.open(os.path.join(IMP, 'dim65-68-dg-diagonal-triples', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-68-dg-diagonal-triples', 'verify.py: exact tagged-bank parity, atlas refill, and diagonal-profile gates')
with io.open(os.path.join(IMP, 'dim65-dg-three-site-donors', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-dg-three-site-donors', 'verify.py: exact three-site donor geometry and inherited rephased support guards')
with io.open(os.path.join(IMP, 'dim86-90-qr-pless-phase7906', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim86-90-qr-pless-phase7906', 'verify.py: all ternary phase pairs, exact mixed-layer gates and pinned counts')
with io.open(os.path.join(IMP, 'dim62-dg-three-prefixes', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-dg-three-prefixes', 'verify.py: exact three-prefix angular and parity gates')
with io.open(os.path.join(IMP, 'dim62-63-dg-spike-banks', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-63-dg-spike-banks', 'verify.py: exact cubic-class spike geometry and short-guard bank overlaps')
with io.open(os.path.join(IMP, 'dim63-doubled-spike-quotient', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim63-doubled-spike-quotient', 'verify.mjs: exact contracted conflict graph and 62 linear selectors')
with io.open(os.path.join(IMP, 'dim62-two-mark-diagonals', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-two-mark-diagonals', 'verify.py: exact head geometry and simultaneous parity constraints')
with io.open(os.path.join(IMP, 'dim85-shared-phase-refill', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim85-shared-phase-refill', 'verify.py: exact shared phase occupancy and separation')
with io.open(os.path.join(IMP, 'dim60-61-rm80-puncture', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim60-61-rm80-puncture', 'verify_extra.py: exact simultaneous rephasing and dense–sparse contact gates')
with io.open(os.path.join(IMP, 'dim36-ct-neutral-reheat', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-neutral-reheat', 'verify.py: exact Coxeter–Todd whole-cell perturbation and vertex delta')
with io.open(os.path.join(IMP, 'dim82-85-bw16-tail-sections', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim82-85-bw16-tail-sections', 'verify.py: exact Barnes–Wall-type tail sections and coupled profile replay')
with io.open(os.path.join(IMP, 'dim81-85-gamma72-half-sign', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-85-gamma72-half-sign', 'verify.py and verify77.py: exact half-sign and contact-graph replay')
with io.open(os.path.join(IMP, 'dim81-85-gamma72-norm4-layer', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-85-gamma72-norm4-layer', 'verify.py: exact norm-four B-only phases and pure eight-set tails')
with io.open(os.path.join(IMP, 'dim81-85-gamma72-apn-multipartite', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim81-85-gamma72-apn-multipartite', 'verify.py: exact APN vertex labels, depth-six and singleton clipping')
with io.open(os.path.join(IMP, 'dim36-ct-multicell-fibres', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-multicell-fibres', 'verify.py: exact CT multicell and lifted-fibre reconstruction')
with io.open(os.path.join(IMP, 'dim36-ct-whole-cell-response', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-whole-cell-response', 'verify.py: exact CT whole-cell and heavy-fibre reconstruction')
with io.open(os.path.join(IMP, 'dim36-ct-joint-relocation', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim36-ct-joint-relocation', 'verify.py: exact joint CT trine relocations and Gram replay')
with io.open(os.path.join(IMP, 'dim77-79-gamma72-clipped-fibres', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim77-79-gamma72-clipped-fibres', 'verify.py: exact D5, E6 and E7 partial-shell clipping')
with io.open(os.path.join(IMP, 'dim65-66-grouped-four-site-designs', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-66-grouped-four-site-designs', 'verify.py: grouped four-site designs and exact predecessor replay')
with io.open(os.path.join(IMP, 'dim66-68-nested-affine-face-trades', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim66-68-nested-affine-face-trades', 'verify.py: exact affine face trades and complete predecessor replay')

with io.open(os.path.join(IMP, 'dim65-68-complete-hyperplane-atlas', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim65-68-complete-hyperplane-atlas', 'verify.py: complete affine hyperplanes and four-site XOR matching')

with io.open(os.path.join(IMP, 'dim77-79-gamma72-seven-charts', 'claims.json'), encoding='utf-8') as _file:
    for _d, _row in json.load(_file).items():
        add(int(_d), int(_row['lower_bound']), 'dim77-79-gamma72-seven-charts', 'verify.py: exact seven-chart half-phase transport and root-tail fibres')

with io.open(os.path.join(IMP, 'dim63-68-affine-hyperplane-heads', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim63-68-affine-hyperplane-heads', 'verify.py: signed shelves, affine hyperplane heads, and mixed polar heights')

with io.open(os.path.join(IMP, 'dim63-67-signed-overlap', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim63-67-signed-overlap', 'verify.py: exact shared-parity overlaps, section and polar separation')

with io.open(os.path.join(IMP, 'dim59-p48-signed101', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim59-p48-signed101', 'verify.py: exact signed pure-tail separation and inherited interfaces')
with io.open(os.path.join(IMP, 'dim59-p48-pure94', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim59-p48-pure94', 'verify.py: exact normalized pure-tail separation')

with io.open(os.path.join(IMP, 'dim63-66-internal-tags-bch', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim63-66-internal-tags-bch', 'verify.py: exact internal tags, section and BCH polar distances')

with io.open(os.path.join(IMP, 'dim59-p48-frame-cube', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim59-p48-frame-cube', 'verify.py: exact Pless head checks and variable-radius tails')

with io.open(os.path.join(IMP, 'dim66-67-rm2-axial-weight12', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim66-67-rm2-axial-weight12', 'verify.py: exact shifted body overlaps and axial signs')

with io.open(os.path.join(IMP, 'dim62-67-rm2-selfsparse', 'claims.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-67-rm2-selfsparse', 'verify.py: exact code reconstruction and shifted sparse shells')

with io.open(os.path.join(IMP, 'dim62-67-rm2-cubic-cosets', 'transfer.json'), encoding='utf-8') as _file:
    for _d, _n in json.load(_file)['lower_bounds'].items():
        add(int(_d), int(_n), 'dim62-67-rm2-cubic-cosets', 'verify.py: exact cubic coset distance and inherited sparse-layer geometry')

with io.open(os.path.join(IMP, 'dim60-p48-frame48-tail', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim60-p48-frame48-tail', 'verify.py and audit_angles.py: frame, exact tail geometry and signed retirement')

with io.open(os.path.join(IMP, 'dim60-p48-n12-blockers', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim60-p48-n12-blockers', 'verify.py and audit_angles.py: exact paired latitude and conservative blocker union')

with io.open(os.path.join(IMP, 'dim65-67-bch-exterior-caps', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim65-67-bch-exterior-caps', 'verify.py: exact extended BCH geometry')

with io.open(os.path.join(IMP, 'dim88-89-signed-row-designs', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file):
        add(_row['dimension'], _row['lower_bound'], 'dim88-89-signed-row-designs', 'verify.py: exact signed planes and row codes')

with io.open(os.path.join(IMP, 'dim88-full-pless-chord-marks', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim88-full-pless-chord-marks', 'verify.py: full Pless census and QR chord rank')

with io.open(os.path.join(IMP, 'dim89-mixed-matching-rows', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim89-mixed-matching-rows', 'verify.py: exact mixed row codes')

with io.open(os.path.join(IMP, 'dim66-67-netto-signed-trades', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim66-67-netto-signed-trades', 'verify.py: exact signed Netto trades')

with io.open(os.path.join(IMP, 'dim63-67-gf8-norm-poles', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim63-67-gf8-norm-poles', 'verify.py: exact field norm spikes and section')

with io.open(os.path.join(IMP, 'dim86-87-90-rotated-plane-trades', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim86-87-90-rotated-plane-trades', 'verify.py: exact rotated plane and Steiner triple replay')

with io.open(os.path.join(IMP, 'dim91-93-triality-matching-transfer', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['claims']:
        add(_row['dimension'], _row['lower_bound'], 'dim91-93-triality-matching-transfer', 'verify.py: exact triality and matching-row transfer')

with io.open(os.path.join(IMP, 'dim94-95-matching-row-append', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['claims']:
        add(_row['dimension'], _row['lower_bound'], 'dim94-95-matching-row-append', 'verify.py: exact matching-row append')

with io.open(os.path.join(IMP, 'dim63-64-dense-owner-clones', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim63-64-dense-owner-clones', 'verify.py: exact cloned dense owners')

with io.open(os.path.join(IMP, 'dim96-mixed-triality-six-rows', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
    add(_row['dimension'], _row['lower_bound'], 'dim96-mixed-triality-six-rows', 'verify.py: exact mixed triality append')

with io.open(os.path.join(IMP, 'dim61-62-omitted-fibre-spikes', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['dimensions']:
        add(_row['dimension'], _row['lower_bound'], 'dim61-62-omitted-fibre-spikes', 'verify.py: exact omitted-fibre weighted spikes')

with io.open(os.path.join(IMP, 'dim94-95-mixed-triality', 'claims.json'), encoding='utf-8') as _file:
    for _row in json.load(_file)['claims']:
        add(_row['dimension'], _row['lower_bound'], 'dim94-95-mixed-triality', 'verify.py: exact mixed triality wrap')

with io.open(os.path.join(IMP, 'dim96-affine-phase-projections', 'claims.json'), encoding='utf-8') as _file:
    _phase96 = json.load(_file)
add(_phase96['dimension'], _phase96['lower_bound'], 'dim96-affine-phase-projections', 'verify.py: exact affine projection append')

with io.open(os.path.join(IMP, 'dim96-partial-triality-fibres', 'claims.json'), encoding='utf-8') as _file:
    _partial96 = json.load(_file)
add(_partial96['dimension'], _partial96['lower_bound'], 'dim96-partial-triality-fibres', 'verify.py: exact partial axis fibre append')

with io.open(os.path.join(IMP, 'dim62-coordinate-weighted-distance', 'claims.json'), encoding='utf-8') as _file:
    _weighted62 = json.load(_file)
add(_weighted62['dimension'], _weighted62['lower_bound'], 'dim62-coordinate-weighted-distance', 'verify.py: exact rank-16 coordinate-weighted distances')

with io.open(os.path.join(IMP, 'dim89-96-rs-axis-code-repack', 'claims.json'), encoding='utf-8') as _file:
    _axis_repack = json.load(_file)
for _row in _axis_repack['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim89-96-rs-axis-code-repack', 'verify.py: exact 164-word axis-code repack')

with io.open(os.path.join(IMP, 'dim94-96-post-rs-partial-fibres', 'claims.json'), encoding='utf-8') as _file:
    _post_rs = json.load(_file)
for _row in _post_rs['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim94-96-post-rs-partial-fibres', 'verify.py: exact post-RS partial-fibre packings')

with io.open(os.path.join(IMP, 'dim96-joint-dodecad-fibres', 'claims.json'), encoding='utf-8') as _file:
    _joint96 = json.load(_file)
add(_joint96['dimension'], _joint96['lower_bound'], 'dim96-joint-dodecad-fibres', 'verify.py: joint dodecad axis and sign projections')

with io.open(os.path.join(IMP, 'dim63-64-mixed-depth-clones', 'claims.json'), encoding='utf-8') as _file:
    _mixed_depth = json.load(_file)
for _row in _mixed_depth['dimensions']:
    add(_row['dimension'], _row['lower_bound'], 'dim63-64-mixed-depth-clones', 'verify.py: exact mixed-depth dense-owner clones')

with io.open(os.path.join(IMP, 'dim96-adapted-dodecad-fibres', 'claims.json'), encoding='utf-8') as _file:
    _adapted96 = json.load(_file)
add(_adapted96['dimension'], _adapted96['lower_bound'], 'dim96-adapted-dodecad-fibres', 'verify.py: adapted dodecad sign kernels')

with io.open(os.path.join(IMP, 'dim96-mixed-tetrad-axis-sign-fibres', 'claims.json'), encoding='utf-8') as _file:
    _mixedTetrad96 = json.load(_file)
add(_mixedTetrad96['dimension'], _mixedTetrad96['lower_bound'], 'dim96-mixed-tetrad-axis-sign-fibres', 'verify.py: exact mixed-tetrad axis and sign fibres')

with io.open(os.path.join(IMP, 'dim96-mixed-tetrad-row-alphabet-repack', 'claims.json'), encoding='utf-8') as _file:
    _repackedTetrad96 = json.load(_file)
add(_repackedTetrad96['dimension'], _repackedTetrad96['lower_bound'], 'dim96-mixed-tetrad-row-alphabet-repack', 'verify.py: exact mixed-tetrad row-alphabet repack')

with io.open(os.path.join(IMP, 'dim65-mixed-depth-transfer', 'claims.json'), encoding='utf-8') as _file:
    _mixed65 = json.load(_file)
add(_mixed65['dimension'], _mixed65['lower_bound'], 'dim65-mixed-depth-transfer', 'verify.py: mixed-depth BCH clone transfer')

with io.open(os.path.join(IMP, 'dim94-95-adapted-dodecad-fibres', 'claims.json'), encoding='utf-8') as _file:
    _adapted9495 = json.load(_file)
for _row in _adapted9495['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim94-95-adapted-dodecad-fibres', 'verify.py: adapted joint dodecad append')

with io.open(os.path.join(IMP, 'dim94-95-coordinate-aligned-dodecad-fibres', 'claims.json'), encoding='utf-8') as _file:
    _adapted9495 = json.load(_file)
for _row in _adapted9495['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim94-95-coordinate-aligned-dodecad-fibres', 'verify.py: coordinate-aligned dodecad append')

with io.open(os.path.join(IMP, 'dim94-95-mixed-tetrad-axis-sign-fibres', 'claims.json'), encoding='utf-8') as _file:
    _adapted9495 = json.load(_file)
for _row in _adapted9495['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim94-95-mixed-tetrad-axis-sign-fibres', 'verify.py: mixed-tetrad axis and sign fibres')

with io.open(os.path.join(IMP, 'dim91-93-complementary-parity-steiner-append', 'claims.json'), encoding='utf-8') as _file:
    _adapted9495 = json.load(_file)
for _row in _adapted9495['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim91-93-complementary-parity-steiner-append', 'verify.py: complementary parity Steiner append')

with io.open(os.path.join(IMP, 'dim91-92-anisotropic-three-row', 'claims.json'), encoding='utf-8') as _file:
    _anisotropic9192 = json.load(_file)
for _row in _anisotropic9192['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim91-92-anisotropic-three-row', 'verify.py: anisotropic three-row triality')

with io.open(os.path.join(IMP, 'dim91-93-nonsteiner-triality-append', 'claims.json'), encoding='utf-8') as _file:
    _adapted9495 = json.load(_file)
for _row in _adapted9495['claims']:
    add(_row['dimension'], _row['lower_bound'], 'dim91-93-nonsteiner-triality-append', 'verify.py: non-Steiner triality append')

with io.open(os.path.join(IMP, 'dim93-z8-split-d5-heads', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
add(_row['dimension'], _row['lower_bound'], 'dim93-z8-split-d5-heads', 'verify.py: 46 full Z8 fibres and head/body roots')

with io.open(os.path.join(IMP, 'dim93-anisotropic-three-row-transfer', 'claims.json'), encoding='utf-8') as _file:
    _anisotropic93 = json.load(_file)
add(_anisotropic93['dimension'], _anisotropic93['lower_bound'], 'dim93-anisotropic-three-row-transfer', 'verify.py: anisotropic three-row transfer')

with io.open(os.path.join(IMP, 'dim93-z8-long-radius-shell', 'claims.json'), encoding='utf-8') as _file:
    _row = json.load(_file)
add(_row['dimension'], _row['lower_bound'], 'dim93-z8-long-radius-shell', 'verify.py: exact long radius and correlated Z8 cosets')

with io.open(os.path.join(IMP, 'dim66-67-mixed-depth-transfer', 'claims.json'), encoding='utf-8') as _file:
    _mixed_66_67 = json.load(_file)
for _row in _mixed_66_67['dimensions']:
    add(_row['dimension'], _row['lower_bound'], 'dim66-67-mixed-depth-transfer', 'verify.py: exact mixed-depth BCH clone transfer')

# Reconcile the replacement ledger against the unaffected registry, before
# inserting any replacement. The geometric replay lives in the package.
_rebuilt = 'dim77-85-gamma72-rebuilt'
_before = {d: v for d, v, _, _ in claims}
with io.open(os.path.join(IMP, _rebuilt, 'claims.json'), encoding='utf-8') as _file:
    _layers = json.load(_file)
if {p for p, d in WITHDRAWN_COUNTS} != WITHDRAWN_PACKAGES:
    bad("missing historical Gamma72 ledger")
if [r['dimension'] for r in _layers] != list(range(77, 86)):
    bad("expected all nine rebuilt Gamma72 dimensions")
for _r in _layers:
    _d, _v = _r['dimension'], _r['lower_bound']
    _invalid = max(v for (p, d), v in WITHDRAWN_COUNTS.items() if d == _d)
    _parts = [_r[k] for k in ('triple', 'six_six', 'four_eight', 'extra', 'pure')]
    if (_r['comparison'] != _before[_d] or _r['withdrawn'] != _invalid
            or _r['gain'] != _v - _before[_d] or _r['gain'] <= 0
            or min(_parts) <= 0 or _v != 6218175600 + sum(_parts)
            or _r['triple'] % 8 or _r['four_eight'] % 2 or _r['extra'] % 144
            or _r['pure'] != (40, 72, 126, 240, 306, 510, 604, 840, 1154)[_d-77]):
        bad("rebuilt Gamma72 ledger mismatch in %dD (previous %d, withdrawn %d)" %
            (_d, _before[_d], _invalid))
    add(_d, _v, _rebuilt, 'verify.py: signed Leech distances and cross-color root products')

# The subsequent mixed triples are counted separately from the retained
# profiles. The 82D selection uses a different vertical code and masks.
_more = 'dim77-84-gamma72-extra-triples'
with io.open(os.path.join(IMP, _more, 'claims.json'), encoding='utf-8') as _file:
    _extensions = json.load(_file)
if [r['dimension'] for r in _extensions] != list(range(77, 85)):
    bad("expected all eight extensions of the signed Gamma72 lifts")
for _r, _base in zip(_extensions, _layers):
    _d, _v = _r['dimension'], _r['lower_bound']
    _profile = ('triple', 'six_six', 'four_eight', 'pure')
    _parts = [_r[k] for k in _profile] + [_r['added']]
    if (_r['previous'] != _base['lower_bound'] or _r['withdrawn'] != _base['withdrawn']
            or _r['gain'] != _v - _r['previous'] or _v <= max(_r['previous'], _r['withdrawn'])
            or min(_parts) <= 0 or _v != 6218175600 + sum(_parts)
            or _r['triple'] % 8 or _r['four_eight'] % 2 or _r['added'] % 8
            or (_d == 82 and _r['pure'] != 500)
            or (_d != 82 and any(_r[k] != _base[k] for k in _profile))):
        bad("extra Gamma72 triple ledger mismatch in %dD" % _d)
    add(_d, _v, _more, 'verify.py and check.cpp: all signed triple products and retained layers')

claims.sort()
# The manuscript remains the earlier snapshot until it is separately updated.
# Its documented partition and claim counts must be checked against that scope.
import json
with io.open(os.path.join(HERE, 'paper', 'registry_snapshot.json'), encoding='utf-8') as _snapshot:
    _paper_dims = {r['dimension'] for r in json.load(_snapshot)['rows']}
paper_claims = [claim for claim in claims if claim[0] in _paper_dims]
print(__doc__)
print("=" * 92)
print("%d claims, dimensions %d..%d" % (len(claims), claims[0][0], claims[-1][0]))
print("=" * 92)
print("  dim   previously published        this work            factor   package")
for d, v, pkg, how in claims:
    prev, _ = floor_for(d)
    print("  %3d   %-24s    %-20s %6.2f   %s" % (d, "{:,}".format(prev),
                                                 "{:,}".format(v), v / prev, pkg))

print()
print("1. every claim strictly exceeds the best previously published value")
for d, v, pkg, how in claims:
    prev, why = floor_for(d)
    if v <= prev:
        bad("dim %d: %d does not exceed %d (%s)" % (d, v, prev, why))
print("   %d claims checked against common/published.py" % len(claims))

print()
print("1b. no floor falls below a published Edel-Rains-Sloane total")
# K is monotone, so a floor in dimension d must be at least every ERS total published at or
# below d.  This is the check that was missing when three files claimed nobody had published
# ERS in 73-95: dimension 80 is in that range.  A published value ABOVE our floor would mean
# the improvement is measured against the wrong baseline and overstated.
_ers_worst = 0
for _d, _v, _pkg, _how in claims:
    _prev, _ = floor_for(_d)
    _pub = [(_m, _w) for _m, _w in ERS_PUBLISHED.items() if _m <= _d]
    if not _pub:
        continue
    _m, _w = max(_pub, key=lambda mw: mw[1])
    if _prev < _w:
        bad("dim %d: floor %d is below ERS's published dimension-%d total %d"
            % (_d, _prev, _m, _w))
    else:
        _ers_worst = max(_ers_worst, _w / _prev)
print("   every floor clears it; the tightest is %.3f of its floor" % _ers_worst)

print('2. historical comparison floors and current Cohn bounds')
n = sum(1 for d, v, p, h in claims if d in COHN)
for d, v, pkg, how in claims:
    _limit = upper_for(d)
    if _limit and v > _limit[0]:
        bad("dim %d: claim %d exceeds upper bound %d" % (d, v, _limit[0]))
    if d in COHN and floor_for(d)[0] != OCTOBER_2026.get(d, COHN[d]):
        bad("dim %d: floor_for gives %d, Cohn's table says %d"
            % (d, floor_for(d)[0], OCTOBER_2026.get(d, COHN[d])))
if '--write-results' not in sys.argv:
    from check_cohn import check as check_cohn_snapshot
    try:
        check_cohn_snapshot()
    except (OSError, ValueError, KeyError) as err:
        bad("Cohn comparison: %s" % err)
print("   %d of %d claims use the historical Cohn comparison (%s)"
      % (n, len(claims), runs(sorted(COHN))))

print()
print("3. monotonicity, and no claim exceeding a known record above it")
prev_d, prev_v = None, 0
for d, v, pkg, how in claims:
    if v < prev_v:
        bad("dim %d: %d is below dimension %d's %d (tau is non-decreasing)"
            % (d, v, prev_d, prev_v))
    prev_d, prev_v = d, v
mine = {d: v for d, v, p, h in claims}
OTHER = {64: 331737984,
         96: 12886999232,      # Edel-Rains-Sloane, closed/dim96-ers-takeover/
         128: 218044170240}
best_above = {}
for kd in sorted(set(list(COHN) + list(OTHER) + list(mine) + list(RECOVERED))):
    best_above[kd] = max(COHN.get(kd, 0), OTHER.get(kd, 0), mine.get(kd, 0),
                         RECOVERED.get(kd, 0))
for d, v, pkg, how in claims:
    for kd, kv in best_above.items():
        if kd > d and kv and v > kv:
            bad("dim %d: %d exceeds the best known %d in dimension %d" % (d, v, kv, kd))
print("   monotone across all %d claims; every claim respects every record above it"
      % len(claims))

print()
print("4. no claim merely repeats an attained, withdrawn or recovered value, or falls short")
ATTAINED = set()                      # dimensions the cap model reproduces exactly and this
                                      # project does not beat.  Emptied on 2026-09-15: 26 went
                                      # on 2026-09-08 to dim26-27-iota-triangles, 30 and 31 on
                                      # 2026-09-14, 29 and finally 28 on 2026-09-15, the last
                                      # by the norm-8 frame layer of dim28-norm8-frame-layer.
                                      # Every one of 25-31 is now claimed.
WITHDRAWN = {44, 45}                  # the old cross-sections, beaten by Sun-Wang;
                                      # larger family/head constructions are separate
SHORT = set()                         # 69 was here until its Gram was exhibited (see the
                                      # dim68-69 package); nothing is short of its floor now
for d, v, pkg, how in claims:
    if d in ATTAINED:
        bad("dim %d is already attained by the published construction" % d)
    if d in WITHDRAWN and pkg == 'dim44-45-p48-cross-sections':
        bad("dim %d was withdrawn; see verifications/superseded/" % d)
    if d in SHORT:
        bad("dim %d does not reach its floor; see verifications/closed/" % d)
    if d in RECOVERED and v <= RECOVERED[d]:
        bad("dim %d was already in the literature; see verifications/recovered/" % d)
# Printed from the sets above, not typed out beside them: the hand-written form of this
# line is exactly where "69" survived in the docstring after 69 stopped being short.
print("   %s absent (attained); %s absent (withdrawn)"
      % (runs(sorted(ATTAINED)), runs(sorted(WITHDRAWN - set(mine)))))
print("   %s absent (already in the literature -- recovered, not claimed)"
      % runs(sorted(set(RECOVERED) - set(mine))))
print('   legacy 44D/45D cross-sections remain withdrawn; the larger new head '
      'constructions are separate. Recovered 46D = %d remains historical.' % RECOVERED[46])
if SHORT:
    print("   %s absent (short of the floor)" % runs(sorted(SHORT)))

print()
print("4a. where two constructions reach the same dimension, the better one is claimed")
if SUPERSEDED:
    for d, vlo, plo, vhi, phi in sorted(SUPERSEDED):
        print("   dim %d: %s reaches %d, superseded by %s at %d (+%d)"
              % (d, plo, vlo, phi, vhi, vhi - vlo))
else:
    print("   no dimension is reached by more than one construction")

print()
print("4b. every claim beats what the FULL Edel-Rains-Sloane chain reaches")
# Level 0, a single sign code, is only the first term.  Gating on it is not enough: dimensions
# 62 and 63 were once claimed AT level 0 while the chain (n,15,2) reached 6% and 3% more.  The
# floor here is ers_exposure.best_chain, IMPORTED rather than copied -- a second copy of the
# code tables is what had drifted elsewhere, and a floor disagreeing with the sweep would be
# worse than none.  DIRECTION: every chain input is a construction, so this is a LOWER bound on
# ERS.  Below it a claim is definitely not an improvement; above it a claim is not thereby safe.
# n_0 -> largest k with d >= ceil(n_0/4) among best known binary linear codes,
# codetables.de, read 2026-08-23.  Kept only as a CROSS-CHECK on the chain: level 0 is
# one term of the chain, so best_chain must never come out below it.
ERS0 = {48: 24, 52: 21, 56: 23, 60: 25, 61: 25, 62: 26, 63: 27, 64: 28, 68: 25,
        72: 28, 76: 26, 79: 29, 80: 30, 84: 27, 88: 28, 92: 30, 93: 31, 94: 31, 95: 32}
_ers = os.path.join(HERE, 'verifications', 'closed', 'dim96-ers-takeover')
sys.path.insert(0, _ers)
try:
    from ers_exposure import best_chain          # noqa: E402
except Exception as _e:                          # pragma: no cover - reported, never silent
    best_chain = None
    bad("cannot import ers_exposure.best_chain (%s); the ERS floor is NOT being checked" % _e)


if best_chain is not None:
    beaten, at_floor = [], []
    for d, v, pkg, how in claims:
        floor = int(best_chain(d)[0])
        lvl0 = max([1 << k for n0, k in ERS0.items() if n0 <= d] or [0])
        if floor < lvl0:                         # the chain contains level 0, so this cannot be
            bad("dim %d: the chain floor %d is below the level-0 floor %d -- the two "
                "computations disagree" % (d, floor, lvl0))
        if floor > v:
            beaten.append((d, v, floor))
        elif floor == v:
            at_floor.append(d)
    for d, v, floor in beaten:
        bad("dim %d: claimed %d but the ERS chain already reaches %d from published codes "
            "-- NOT an improvement" % (d, v, floor))
    if not beaten:
        print("   all %d claims exceed it, or equal it by BEING it" % len(claims))
        if at_floor:
            print("   %s equal it: %s"
                  % (runs(at_floor), ', '.join(sorted({p for d, _v, p, _h in claims
                                                       if d in at_floor}))))
        print("   this is a LOWER bound on ERS, so clearing it is necessary, not sufficient;")
        print("   ers_exposure.py reports the current exposure ranking")

print()
print("5. every package exists and is documented")
for d, v, pkg, how in claims:
    # Usually improved/, but dim96-ers-takeover sits under closed/: it was written to settle
    # dimension 96 AGAINST the cap construction, and it still does that -- the claim there is
    # Edel-Rains-Sloane's, not this paper's.  Look in both rather than move it.
    p = os.path.join(IMP, pkg)
    if not os.path.isdir(p):
        p = os.path.join(HERE, 'verifications', 'closed', pkg)
    if not os.path.isdir(p):
        bad("dim %d: package %s does not exist" % (d, pkg))
    elif not os.path.exists(os.path.join(p, 'README.md')):
        bad("dim %d: package %s has no README.md" % (d, pkg))

# The tiers are whatever verifications/ holds -- closed, improved, recovered, superseded
# today.  Naming them here instead cost check 5a and 5b the superseded tier entirely.
_VDIR = os.path.join(HERE, 'verifications')
_TIERS = sorted(_t for _t in os.listdir(_VDIR)
                if os.path.isdir(os.path.join(_VDIR, _t))
                and not _t.startswith(('.', '__')))

def _named(fname, prose):
    """Is fname mentioned in prose in its own right?

    A plain `fname in prose` counts capdirs.py as documented when only verify_capdirs.py is
    mentioned, k4.py when only scan_k4.py is, triples.py when only lamtriples.py is -- and
    the second of those was hiding a real gap.  Require the character before the name not to
    be one that could continue a filename.
    """
    return re.search(r'(?<![A-Za-z0-9_])' + re.escape(fname), prose) is not None

print()
print("5a. each script is named in its package README or linked in the verification index")
# A reviewer reads one README and then lists the directory.  Anything in the listing the
# README never mentions is code with no stated role -- and the two jobs run_all.py reports
# as skipped were exactly that, so the run said "skipped: ... (needs scripts/classes)" and
# the README named neither the script nor what would let it run.
# Some historical proof READMEs are hash-pinned. Require an exact, package-specific
# link for each supplementary script in the index, including its subdirectory.
with io.open(os.path.join(_VDIR, 'README.md'), encoding='utf-8') as _index:
    _indexed_scripts = set(re.findall(r'\]\(([^()\s]+\.py)\)', _index.read()))
_undoc = []
for _tier in _TIERS:
    _tdir = os.path.join(HERE, 'verifications', _tier)
    for _pkg in sorted(os.listdir(_tdir)):
        _pdir = os.path.join(_tdir, _pkg)
        _rd = os.path.join(_pdir, 'README.md')
        if not os.path.isdir(_pdir) or not os.path.exists(_rd):
            continue
        _prose = io.open(_rd, encoding='utf-8', errors='replace').read()
        for _dp, _dn, _fn in os.walk(_pdir):
            _dn[:] = [_x for _x in _dn if _x != '__pycache__']
            for _f in sorted(_fn):
                if _f.endswith('.py') and not _named(_f, _prose):
                    _rel = os.path.relpath(os.path.join(_dp, _f), _VDIR).replace(os.sep, '/')
                    if _rel in _indexed_scripts:
                        continue
                    _undoc.append('%s/%s: %s'
                                  % (_tier, _pkg,
                                     os.path.relpath(os.path.join(_dp, _f), _pdir)
                                     .replace(os.sep, '/')))
# The top-level scripts too.  update.py -- the maintainer's entry point, which runs every
# driver, the audit, the table generators, the paper's checkers and the whole suite -- was
# named in no markdown file at all, because this check looked only inside packages.
_rtext = _project_documentation()
for _f in sorted(_f for _f in os.listdir(HERE) if _f.endswith('.py')):
    if not _named(_f, _rtext):
        _undoc.append('(top level): %s' % _f)

if _undoc:
    for _u in _undoc[:12]:
        bad("no README names this script: %s" % _u)
    if len(_undoc) > 12:
        bad("... and %d more" % (len(_undoc) - 12))
else:
    print("   every .py in every package, and beside them, is named in a README")

print()
print("5b. every package that ships a SHA-256 manifest still matches it")
# A documentation edit is enough to break one: adding verify_manifest.py to dim27's README
# did it, and audit.py passed, because only run_all.py runs the package's own checker.
_manifests = _manbad = 0
for _tier in _TIERS:
    _tdir = os.path.join(HERE, 'verifications', _tier)
    for _pkg in sorted(os.listdir(_tdir)):
        _man = os.path.join(_tdir, _pkg, 'data', 'SHA256SUMS.txt')
        if not os.path.exists(_man):
            continue
        _manifests += 1
        _root = os.path.join(_tdir, _pkg)
        for _line in io.open(_man, encoding='utf-8').read().split('\n'):
            if not _line.strip():
                continue
            _want, _name = _line.split('  ', 1)
            _f = os.path.join(_root, _name)
            if not os.path.exists(_f):
                _manbad += 1
                bad("%s: manifest names a file that is gone: %s" % (_pkg, _name))
            elif hashlib.sha256(io.open(_f, 'rb').read()).hexdigest() != _want:
                _manbad += 1
                bad("%s: %s no longer matches the manifest" % (_pkg, _name))
if not _manbad:
    print("   %d manifest%s, every entry matching"
          % (_manifests, '' if _manifests == 1 else 's'))

print()
print("5c. the working directory's README accounts for every path beside it")
# It named five and there were seven: colab/ and gpu/ had appeared since it was written,
# and were missing from .gitignore too.  Skipped when this package travels on its own.
_root = os.path.normpath(os.path.join(HERE, os.pardir))
_rootmd = os.path.join(_root, 'README.md')
if REPOSITORY_ONLY or not os.path.exists(_rootmd):
    print("   (surrounding workspace omitted by --repository-only)" if REPOSITORY_ONLY else
          "   (no working directory beside this package; nothing to check)")
else:
    _rtext = io.open(_rootmd, encoding='utf-8', errors='replace').read()
    _unnamed = [_e for _e in sorted(os.listdir(_root))
                if not _e.startswith('.') and _e != 'README.md' and _e not in _rtext]
    if _unnamed:
        for _e in _unnamed:
            bad("%s is beside this package and its README never names it" % _e)
    else:
        print("   every path beside this package is named in its README")

print()
print("5d. verifications/README.md counts the tiers and packages it actually has")
# It said five tiers, seven packages in improved/, eight in closed/, and 75 sections of
# KNOWLEDGE.md, against four, nine, ten and 96 on disk -- and its improved/ table had no row
# for dim62-63-ers-chain or dim68-69-gamma72-cross-sections at all.  Each of those numbers
# counts something, so each can be read back and compared.
_WORDS = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7,
          'eight': 8, 'nine': 9, 'ten': 10, 'eleven': 11, 'twelve': 12,
          'thirteen': 13, 'fourteen': 14, 'fifteen': 15, 'sixteen': 16,
          'seventeen': 17, 'eighteen': 18, 'nineteen': 19, 'twenty': 20}
_vr = os.path.join(_VDIR, 'README.md')
if not os.path.exists(_vr):
    bad("verifications/README.md is missing")
else:
    _vt = io.open(_vr, encoding='utf-8', errors='replace').read()
    _vrbad = 0
    _flat = ' '.join(_vt.split())

    def _stated(pat):
        """The number the README states in a phrase like 'Nine packages', word or digit."""
        _m = re.search(pat, _flat, re.I)
        if not _m:
            return None
        _tok = _m.group(1)
        return int(_tok) if _tok.isdigit() else _WORDS.get(_tok.lower())

    for _pat, _have, _what in (
            (r'([A-Za-z]+|\d+) tiers', len(_TIERS), 'tiers'),
            (r'\(improved/\)[^|]*?\n?.{0,80}?([A-Za-z]+|\d+) packages',
             len(os.listdir(os.path.join(_VDIR, 'improved'))), 'packages in improved/'),
            (r'## \[`closed/`\]\(closed/\) [^|]{0,120}?([A-Za-z]+|\d+) packages',
             len(os.listdir(os.path.join(_VDIR, 'closed'))), 'packages in closed/'),
            (r'## \[`recovered/`\]\(recovered/\) [^|]{0,120}?([A-Za-z]+|\d+) packages',
             len(os.listdir(os.path.join(_VDIR, 'recovered'))), 'packages in recovered/'),
            # superseded/ said "Three packages" while it held six, and recovered/ was never
            # counted at all.  Both are tiers like the other two and both go stale the same way.
            (r'\(superseded/\)[^|]*?\n?.{0,120}?([A-Za-z]+|\d+) packages',
             len(os.listdir(os.path.join(_VDIR, 'superseded'))), 'packages in superseded/')):
        _said = _stated(_pat)
        if _said is None:
            _vrbad += 1
            bad("verifications/README.md no longer states a count of %s" % _what)
        elif _said != _have:
            _vrbad += 1
            bad("verifications/README.md says %d %s; there are %d" % (_said, _what, _have))

    # The ROOT README states the same two counts in its improved/ heading, and went stale
    # there on 2026-09-15 while this check was watching verifications/README.md only: it read
    # "eleven ideas, 48 dimensions" against twelve and 50.  Both are counted, so both are read
    # back.  The sentence under the heading used to spell out two more counts; it no longer
    # names any, which is why nothing below looks for them.
    _rmt = _project_documentation()
    _impath = os.path.join(_VDIR, 'improved')
    _idirs = [_d for _d in os.listdir(_impath) if os.path.isdir(os.path.join(_impath, _d))]
    # An EMPTY directory is not a package: git does not track one, a clone will not have it,
    # and on Windows a directory some process holds open cannot be removed.  Skip it, but name
    # it, so that a package whose contents went missing is not quietly uncounted.
    _husks = [_d for _d in _idirs if not os.listdir(os.path.join(_impath, _d))]
    for _d in _husks:
        print("   (improved/%s is an empty directory, not a package -- not counted)" % _d)
    _im = len(_idirs) - len(_husks)
    _imd = len(set(_d for _d, _v, _p, _h in claims
                   if os.path.isdir(os.path.join(_VDIR, 'improved', _p))))
    _mh = re.search(r'`verifications/improved/`\s*[—-]\s*([A-Za-z]+|\d+) (?:ideas|packages),\s*'
                    r'([A-Za-z]+|\d+) dimensions', ' '.join(_rmt.split()))
    if not _mh:
        _vrbad += 1
        bad("README.md no longer states 'N ideas, M dimensions' for verifications/improved/")
    else:
        _si, _sd = [int(_x) if _x.isdigit() else _WORDS.get(_x.lower())
                    for _x in (_mh.group(1), _mh.group(2))]
        if _si != _im or _sd != _imd:
            _vrbad += 1
            bad("README.md's improved/ heading says %s ideas, %s dimensions; there are %d and %d"
                % (_mh.group(1), _mh.group(2), _im, _imd))
        else:
            print("   README.md's improved/ heading is the %d packages and %d dimensions on disk"
                  % (_im, _imd))

    # every package directory must have a row in that file
    _norow = []
    for _tier in _TIERS:
        for _pkg in sorted(os.listdir(os.path.join(_VDIR, _tier))):
            if os.path.isdir(os.path.join(_VDIR, _tier, _pkg)) and ('(%s/%s/)' % (_tier, _pkg)) not in _vt:
                _norow.append('%s/%s' % (_tier, _pkg))
    if _norow:
        _vrbad += len(_norow)
        for _n in _norow:
            bad("verifications/README.md has no row for %s" % _n)

    # and the KNOWLEDGE.md section count it quotes
    _kp = os.path.join(HERE, 'KNOWLEDGE.md')
    _ksaid = re.search(r'KNOWLEDGE\.md\) . (\d+) sections', _flat)
    if os.path.exists(_kp) and _ksaid:
        _khave = len(re.findall(r'^## ', io.open(_kp, encoding='utf-8',
                                                 errors='replace').read(), re.M))
        if int(_ksaid.group(1)) != _khave:
            _vrbad += 1
            bad("verifications/README.md says KNOWLEDGE.md has %s sections; it has %d"
                % (_ksaid.group(1), _khave))
    # The ROOT README.md quotes the same number twice and nothing was checking it either:
    # it stood at "75 sections" while the file held 137, for as long as the file had been
    # growing.  A count is stale in every file that repeats it, not only in the two that were
    # guarded.
    _rootp = os.path.join(HERE, 'README.md')
    if os.path.exists(_kp) and os.path.exists(_rootp):
        _khave = len(re.findall(r'^## ', io.open(_kp, encoding='utf-8',
                                                 errors='replace').read(), re.M))
        for _m in re.finditer(r'KNOWLEDGE\.md.{0,40}?(\d+) sections',
                              _project_documentation()):
            if int(_m.group(1)) != _khave:
                _vrbad += 1
                bad("README.md says KNOWLEDGE.md has %s sections; it has %d"
                    % (_m.group(1), _khave))
    # KNOWLEDGE.md's OWN first paragraph counts itself, and nothing was checking that one:
    # it said 75 sections and about 4200 lines while the file stood at 96 and 5799.  A number
    # in a file's own opening sentence is the kind no other file has a reason to look at.
    if os.path.exists(_kp):
        _ktext = io.open(_kp, encoding='utf-8', errors='replace').read()
        _khave = len(re.findall(r'^## ', _ktext, re.M))
        _klines = len(_ktext.rstrip(chr(10)).split(chr(10)))
        _kself = re.search(r'\*\*(\d+) sections, about (\d+) lines\*\*', _ktext)
        if not _kself:
            _vrbad += 1
            bad("KNOWLEDGE.md no longer states its own size in the form the audit checks")
        else:
            if int(_kself.group(1)) != _khave:
                _vrbad += 1
                bad("KNOWLEDGE.md says it has %s sections; it has %d"
                    % (_kself.group(1), _khave))
            if abs(int(_kself.group(2)) - _klines) > 100:
                _vrbad += 1
                bad("KNOWLEDGE.md says about %s lines; it has %d"
                    % (_kself.group(2), _klines))
    if not _vrbad:
        print("   tiers, package counts, every package row, and KNOWLEDGE.md all agree")
        print("   (KNOWLEDGE.md's own header counts itself correctly too)")

print()
print("5e. every path a .gitignore rule names still exists")
# verifications/open/dim17-layered-family/... survived the package's move to closed/, so the
# cache it excluded was shipping again.  A rule that matches nothing is indistinguishable
# from a rule with nothing to match, which is why this is checked rather than noticed.
_gi = os.path.join(HERE, '.gitignore')
_gone = []
if os.path.exists(_gi):
    for _rule in io.open(_gi, encoding='utf-8'):
        _rule = _rule.strip()
        if not _rule or _rule.startswith(('#', '!')) or '/' not in _rule.rstrip('/'):
            continue                      # a bare pattern names no directory
        _dirpart = _rule.rstrip('/').rsplit('/', 1)[0]
        if any(_c in _dirpart for _c in '*?['):
            continue                      # wildcards in the directory part: not a fixed path
        if not os.path.exists(os.path.join(HERE, _dirpart)):
            _gone.append((_rule, _dirpart))
if _gone:
    for _r, _d in _gone:
        bad(".gitignore rule %r names %s, which does not exist" % (_r, _d))
else:
    print("   every rooted rule points at a directory that is there")

# Files outside this directory that state the claim count, named one at a time.  Not the
# whole repository root: research/ and notes/ are deliberately historical and the root
# README says as much, so sweeping them would fail on text that is correct as history.
def _paper_dir():
    """the paper's directory, inside this package or beside it -- whichever holds it

    It shipped INSIDE on 2026-08-30 so that its checkers run in a clone; before that it was
    a sibling.  Assuming one layout is how this file broke a clone twice, so both are tried
    and neither is required."""
    for _c in (os.path.join(HERE, 'paper'), os.path.join(HERE, os.pardir, 'paper')):
        if os.path.exists(os.path.join(_c, 'kissing46.tex')):
            return _c
    return None


_PAPERDIR = _paper_dir()
_ALSO = ([] if REPOSITORY_ONLY else [os.path.join(HERE, os.pardir, 'README.md')]) + (
    [os.path.join(_PAPERDIR, 'kissing46.tex')] if _PAPERDIR else [])
_walked = [(os.path.dirname(_q), [], [os.path.basename(_q)])
           for _q in _ALSO if os.path.exists(_q)]

# The text sweeps of 5l, 5m and 5n used to walk os.path.dirname(HERE) -- the PARENT of this
# package.  In the author's working folder that is right, because paper/ is there.  In a
# CLONE it is whatever directory the clone was made in, so the audit swept the reviewer's
# unrelated files: a scratch script holding a set literal named TAU crashed 5n outright, on
# the first command the README gives.  Scan this package, and the paper beside it only when
# that paper is THIS one.  Checks 5f and 6 above already had it right.
_ROOTS = [HERE] if _PAPERDIR is None or _PAPERDIR.startswith(HERE) else [HERE, _PAPERDIR]


def _sweep():
    """os.walk over this package and, when it is beside it, the paper -- and nothing else"""
    for _r in _ROOTS:
        for _tup in os.walk(_r):
            yield _tup

print()
print("5f. every pointer into an outside document says which document")
# "Equation (3)" of tau(47) = 23766960 was the preprint's in two files and the journal
# version's in four.  Both were plausible, neither was checked, and two versions need not
# number alike -- so a referee following the manuscript could land somewhere else.  Nothing
# numeric can catch it: the value is recomputed here and agrees either way.  What is
# checkable is that a numbered pointer names its document in the same passage.
_POINTERS = (
    # (phrase, the identifiers that fix which document its numbering belongs to)
    ("equation (3)", ("2312.05121",)),
    ("Table 3 of Sun", ("2607.20359",)),
)
_loose = []
for _dp, _dn, _fn in list(os.walk(HERE)) + _walked:
    _dn[:] = [d for d in _dn if d not in ('__pycache__', '.git', 'classes', 'state')]
    for _f in _fn:
        if not _f.endswith(('.md', '.py', '.tex')) or _f == 'audit.py':
            continue                       # audit.py quotes the phrases it looks for
        _q = os.path.join(_dp, _f)
        try:
            _t = io.open(_q, encoding='utf-8').read()
        except (IOError, UnicodeDecodeError):
            continue
        # LaTeX writes equation~(3) with a tie, and prose wraps mid-phrase, so the
        # tie and every run of whitespace collapse to one space before matching.
        # Without this the check could not fire on the manuscript at all.
        _flat = re.sub(r'[~\s]+', ' ', _t)
        _low = _flat.lower()
        for _phrase, _ids in _POINTERS:
            _i = _low.find(_phrase.lower())
            while _i >= 0:
                _win = _flat[max(0, _i - 300):_i + 300]
                if not any(_id in _win for _id in _ids):
                    _loose.append((os.path.relpath(_q, HERE), _phrase))
                _i = _low.find(_phrase.lower(), _i + 1)
if _loose:
    for _q, _ph in sorted(set(_loose)):
        bad("%s says %r without naming the document it numbers" % (_q, _ph))
else:
    print("   every numbered pointer into an outside work names its document")

print()
print("5g. the README's description of the paper partitions its earlier snapshot")
# Three stale facts in one sentence -- a page count, and two method-to-dimension lists that
# had not followed 62, 63, 68 and 69 when they moved.  Each was true when written.
# The page count in the same sentence is checked by paper/factcheck.py, over both READMEs
# that state it, so the PDF is opened in one place only.  This check needs no PDF -- it used
# to branch on one, and so skipped itself in exactly the clean checkout where it matters.
_rm = os.path.join(HERE, 'README.md')
_wr = _project_documentation()
_m = re.search(r'is a (\d+)-page account of(.{0,600}?)\n\n', _wr, re.S)
_current_paper = re.search(r'The\s+main table reports (?:all )?(\d+)(?: of the (\d+))? registered claims', _wr)
_paper_scope_file = os.path.join(HERE, 'common', 'manuscript_scope.json')
if os.path.exists(_paper_scope_file):
    import hashlib as _scope_hashlib
    with io.open(_paper_scope_file, encoding='utf-8') as _scope_stream:
        _paper_scope = json.load(_scope_stream)
    _paper_rows = {r['dimension']: r['total'] for r in _paper_scope['registered_rows']}
    _registry_rows = {d: v for d, v, pkg, how in claims}
    _pending = sorted(set(_registry_rows) - set(_paper_rows))
    _pending_improvements = [dict(dimension=d, manuscript_total=v, repository_total=_registry_rows[d])
                             for d, v in sorted(_paper_rows.items())
                             if _registry_rows.get(d, 0) > v]
    _table_source = io.open(os.path.join(HERE, 'paper', 'current_table.tex'), encoding='utf-8').read()
    _table_dims = list(map(int, re.findall(r'^\$(\d+)\$ &', _table_source, re.M)))
    _values_source = io.open(os.path.join(HERE, 'paper', 'current_values.tex'), encoding='utf-8').read()
    _table_values = {int(d): int(re.sub(r'[^0-9]', '', v)) for d, v in
                     re.findall(r'KissCurrent(\d+)' + re.escape(chr(92)+'endcsname') + r'\{([^}]+)\}', _values_source)}
    for _scope_name, _scope_digest in _paper_scope['files'].items():
        _scope_path = os.path.abspath(os.path.join(HERE, _scope_name))
        if (os.path.commonpath([_scope_path, os.path.join(HERE, 'paper')]) != os.path.join(HERE, 'paper')
                or _scope_hashlib.sha256(open(_scope_path, 'rb').read()).hexdigest() != _scope_digest):
            bad('deferred manuscript file changed: %s' % _scope_name)
    if (_paper_scope['status'] != 'deferred' or _pending != _paper_scope['pending_dimensions']
            or _pending_improvements != _paper_scope.get('pending_improvements', [])
            or len(_table_dims) != len(_paper_rows) or set(_table_dims) != set(_paper_rows)
            or any(_table_values.get(d) != v or _registry_rows.get(d, 0) < v for d, v in _paper_rows.items())):
        bad('deferred manuscript scope disagrees with its source tables or repository registry')
    elif (not _current_paper or tuple(map(int, _current_paper.groups())) != (len(_paper_rows), len(claims))
          or not re.search(r'%d-row arithmetic' % len(paper_claims), _wr)):
        bad('README.md does not state the deferred manuscript and historical scopes correctly')
    else:
        print('   deferred manuscript: %d results; pending dimensions %s; improved values %s; every paper file unchanged'
              % (len(_paper_rows), _pending, [r['dimension'] for r in _pending_improvements]))
elif _current_paper:
    _sota_rows = sum('**SOTA**' in line for line in _wr.splitlines() if line.startswith('|'))
    if tuple(int(x) if x is not None else int(_current_paper.group(1)) for x in _current_paper.groups()) != (_sota_rows, len(claims)):
        bad("README.md's current manuscript scope disagrees with its SOTA table and registry")
    elif not re.search(r'%d-row arithmetic' % len(paper_claims), _wr):
        bad("README.md's historical manuscript snapshot count disagrees with registry_snapshot.json")
    else:
        print('   current scope %d/%d and historical snapshot %d agree with the registries'
              % (_sota_rows, len(claims), len(paper_claims)))
elif not _m:
    bad("README.md has no 'is a N-page account of' sentence to check")
else:
    # every dimension the sentence names, once each, minus the two it calls recovered
    _body = re.sub(u'\u00a7\\d+(\\.\\d+)?', ' ', _m.group(2))     # drop section numbers
    _seen, _dupe = [], []
    for _a, _b, _c in re.findall(r'(\\d+)\\s*[-\u2013]\\s*(\\d+)|(\\d+)', _body):
        _seen.extend([int(_c)] if _c else list(range(int(_a), int(_b) + 1)))
    _dupe = sorted(set(d for d in _seen if _seen.count(d) > 1))
    _named = set(_seen) - {46, 47}
    _claimed = set(d for d, v, pkg, how in paper_claims)
    if _dupe:
        bad("README.md's description lists %s under more than one method" % _dupe)
    elif _named != _claimed:
        bad("README.md's description names %s and omits %s"
            % (sorted(_named - _claimed) or 'nothing extra',
               sorted(_claimed - _named) or 'nothing'))
    else:
        print("   its dimension lists partition the %d manuscript-snapshot claims; "
              "%s postdates that snapshot" % (len(_claimed), HEAD_PACKAGE))

print()
print("5g2. the README's comparison scope names every registered dimension")
# A second hand-written dimension list, three paragraphs above the one 5g checks, and it went
# stale in the same way (it read "25-27, 30, 31, ..." after 29 was claimed).  Every current claim is compared against its recorded baseline, including the new
# doubled-support construction at 96. Later supersession retains the construction.
# Require the prose list to match the complete current registry.
_an = re.search(r'\*\*Registered comparison scope\.\*\* Dimensions ([^.]+)\.', _wr)
if not _an:
    bad("README.md no longer states its original comparison dimension list")
else:
    _seen = []
    for _a, _b, _c in re.findall(r'(\d+)\s*[-–]\s*(\d+)|(\d+)', _an.group(1)):
        _seen.extend([int(_c)] if _c else list(range(int(_a), int(_b) + 1)))
    _want = set(d for d, v, pkg, how in claims)
    if set(_seen) != _want:
        bad("README.md's original comparison scope names %s and omits %s"
            % (sorted(set(_seen) - _want) or 'nothing extra', sorted(_want - set(_seen)) or 'nothing'))
    else:
        print("   it names all %d registered dimensions" % len(claims))

print()
print("5h. the root README names every script that reads Cohn's coordinate files")
# It named two.  Four read them, and one of the omitted two is frame17.py, which run_all.py
# itself labels "needs Cohn's data set".  A mention in a comment is not a read, so the scan
# requires the name AND a path resolution beside it.
_ROOT = os.path.join(HERE, os.pardir)
_SETS = ('dimensions1-24.txt', 'dimensions25-31.txt', 'dimensions32-47.txt')
_readers = set()
for _dp, _dn, _fn in os.walk(HERE):
    _dn[:] = [d for d in _dn if d not in ('__pycache__', '.git', 'classes', 'state')]
    for _f in _fn:
        if not _f.endswith('.py') or _f == 'audit.py':
            continue                       # audit.py quotes the names this check looks for
        _q = os.path.join(_dp, _f)
        try:
            _t = io.open(_q, encoding='utf-8').read()
        except (IOError, UnicodeDecodeError):
            continue
        if not any(_s in _t for _s in _SETS):
            continue
        # a reader resolves a path: argv, an environment variable, or os.path.join to one
        if re.search(r"(sys\.)?argv|environ|os\.path\.join\([^)]*dimensions", _t):
            # the PACKAGE, not the file: two of them are read through a shared extract.py
            # behind a registered entry point, and it is packages the README names.
            _rel = os.path.relpath(_q, os.path.join(HERE, 'verifications'))
            _readers.add(_rel.replace(chr(92), '/').split('/')[1])
_rrp = os.path.join(_ROOT, 'README.md')
if REPOSITORY_ONLY or not os.path.exists(_rrp):
    # A clone of this directory alone: the outer working folder is not part of the
    # deliverable, so there is no root README to check against.  Say so rather than
    # crash, which is what this did -- and audit.py is the FIRST job of run_all.py, so
    # the crash was the first thing a reviewer of a clean checkout would have seen.
    print("   surrounding workspace omitted by --repository-only; %d reader(s) found"
          % len(_readers) if REPOSITORY_ONLY else
          "   the outer working folder is not here, so there is no root README to check; "
          "%d reader(s) found" % len(_readers))
    _rr, _readers = None, set()
else:
    _rr = io.open(_rrp, encoding='utf-8').read()
_missing = sorted(f for f in _readers if _rr is not None and f not in _rr)
if _rr is None:
    pass                               # no root README here; already reported above
elif _missing:
    bad("the root README does not name the package(s) %s, which read Cohn's "
        "data sets" % ', '.join(_missing))
else:
    print("   all %d of them are named there" % len(_readers))
_said = re.search(r'(\w+) scripts in the deliverable read them', _rr) if _rr else None
if _rr is None:
    pass                               # no root README here; already reported above
elif not _said:
    bad("the root README no longer states how many scripts read the data sets")
else:
    _WORDS = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7}
    if _WORDS.get(_said.group(1).lower()) != len(_readers):
        bad("the root README says %s scripts read Cohn's data sets; %d packages do"
            % (_said.group(1), len(_readers)))
    else:
        print("   and the count it states, %s, is the number found" % _said.group(1))

print()
print("5i. update.py's improvement guide lists the right dimensions per status")
# It named 39, 62 and 63 as `external` and omitted 96, which has been external since
# 2026-08-26 and is the largest claim here.  status.py decides the groups; read the guide
# against it.  Only the clause after the word "dimensions" is parsed -- the `classes` entry
# runs on for eight more lines of unrelated numbers.
_up = os.path.join(HERE, 'update.py')
if not os.path.exists(_up):
    bad("update.py is missing")
else:
    _ut = io.open(_up, encoding='utf-8').read()
    _groups = {}
    for _d, _v, _pkg, _how in claims:
        _groups.setdefault(status_for(_d)[0], set()).add(_d)
    _gbad = 0
    for _st in sorted(_groups):
        _m = re.search(re.escape(_st) + r'\s+[^\n]*?dimensions? ([-0-9,\s]+(?:and [-0-9]+)?)\.',
                       _ut)
        if not _m:
            bad("update.py's guide does not list the dimensions of `%s`" % _st)
            _gbad += 1
            continue
        _got = set()
        for _a, _b, _c in re.findall(r'(\d+)\s*-\s*(\d+)|(\d+)', _m.group(1)):
            _got |= set(range(int(_a), int(_b) + 1)) if _a else {int(_c)}
        if _got != _groups[_st]:
            bad("update.py's guide gives `%s` as %s; the claims give %s"
                % (_st, runs(sorted(_got)), runs(sorted(_groups[_st]))))
            _gbad += 1
    if not _gbad:
        print("   all %d status groups match the claim table" % len(_groups))

print()
print("5j. this script's docstring lists every check this script runs")
# The docstring stopped at check 5 while 5a-5i and 6 also ran, so a reader starting at the
# top was told about less than half of it.  Every heading printed below is now required to
# appear in __doc__ -- headings are what a reader navigates by.
_printed = set(re.findall(r'^print\("(\d+[a-z]?)\.', io.open(__file__, encoding='utf-8').read(),
                          re.M))
_undoc = sorted(_h for _h in _printed
                if not re.search(r'^\s*%s[.-]' % re.escape(_h), __doc__ or '', re.M)
                and not re.search(r'%s' % re.escape(_h), __doc__ or ''))
if _undoc:
    bad("the docstring does not mention check(s) %s" % ', '.join(_undoc))
else:
    print("   all %d printed headings are in the docstring" % len(_printed))

print()
# Both 5k and 5s walk the tree, and both want only the files git actually stores: a
# pdflatex run leaves paper/kissing46.out, which is ignored and whose extension 5k opens, so
# without this the line-ending census answered differently here and in a clone of the commit.
_IGNPATS = [_l.split('#')[0].strip().rstrip('/')
            for _l in io.open(os.path.join(HERE, '.gitignore'), encoding='utf-8')
            if _l.split('#')[0].strip()]
# Ask Git for both tracked files and new, nonignored candidates. This honors
# nested .gitignore files, including the research campaigns' large runs/ trees.
# Source archives have no Git metadata, so retain the root-rule fallback there.
try:
    _git_files = subprocess.run(
        ['git', 'ls-files', '--cached', '--others', '--exclude-standard', '-z', '--', '.'],
        cwd=HERE, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
    _PUBLISHED_PATHS = set(os.fsdecode(_git_files.stdout).split('\0'))
except (OSError, subprocess.CalledProcessError):
    _PUBLISHED_PATHS = None


def _ignored(path):
    """Does .gitignore exclude this path?  `path` is absolute, inside HERE."""
    _rel = os.path.relpath(path, HERE).replace(chr(92), '/')
    if _PUBLISHED_PATHS is not None:
        return _rel not in _PUBLISHED_PATHS
    _f = os.path.basename(path)
    return any(fnmatch.fnmatch(_rel, _pt) or fnmatch.fnmatch(_rel, '*/' + _pt)
               or fnmatch.fnmatch(_f, _pt) for _pt in _IGNPATS)


print("5k. .gitattributes states the line-ending mix it actually has")
# It claimed the tree was uniformly LF and that an earlier mix had been normalised.  It had
# not been.  Nothing rests on uniformity -- `* -text` preserves bytes, which is what the
# dimension-27 manifest needs -- but a maintainer who believed it might drop `* -text`.
_ga = os.path.join(HERE, '.gitattributes')
_CR, _LF = chr(13) + chr(10), chr(10)
_TEXT = ('.py', '.md', '.txt', '.cff', '.json', '.tex', '.bib', '.yml', '.cfg', '.out')
_nlf = _ncrlf = 0
_mix = []
for _dp, _dn, _fn in os.walk(HERE):
    _dn[:] = [_d for _d in _dn if _d not in ('__pycache__', '.git')]
    for _f in _fn:
        if not _f.endswith(_TEXT) or _ignored(os.path.join(_dp, _f)):
            continue
        try:
            _t = io.open(os.path.join(_dp, _f), encoding='utf-8', newline='').read()
        except (IOError, UnicodeDecodeError):
            continue
        _c = _t.count(_CR)
        if _c and _t.count(_LF) - _c:
            _mix.append(os.path.relpath(os.path.join(_dp, _f), HERE))
        elif _c:
            _ncrlf += 1
        else:
            _nlf += 1
if _mix:
    bad("these files mix line endings within themselves: %s" % ', '.join(sorted(_mix)))
if not os.path.exists(_ga):
    bad(".gitattributes is missing; checkout would rewrite line endings")
else:
    _gt = io.open(_ga, encoding='utf-8').read()
    if not re.search(r'^\*\s+-text\s*$', _gt, re.M):
        bad(".gitattributes no longer disables end-of-line conversion (`* -text`)")
    _said = re.search(r'(\d+) text files use LF and (\d+) use CRLF', _gt)
    if not _said:
        bad(".gitattributes no longer states the line-ending mix")
    elif (int(_said.group(1)), int(_said.group(2))) != (_nlf, _ncrlf):
        bad(".gitattributes says %s LF and %s CRLF; the tree has %d and %d"
            % (_said.group(1), _said.group(2), _nlf, _ncrlf))
    else:
        print("   %d LF, %d CRLF, none of those mixed, over the %d extensions this "
              "scans; `* -text` preserves every byte" % (_nlf, _ncrlf, len(_TEXT)))

# ---- 5l. LaTeX escapes that were halved into control characters ------------------------
# "\tau" written through a non-raw Python string is TAB + "au", "\frac" is FF + "rac".
# The tex is scanned for this by gpu/propagate.py; the markdown was not, and three files
# carried it -- both "\tau"s in the dimension-38 README, one in the dimension-39 README,
# and the sentence in paper/README.md that describes the fault.  The signature is narrow
# on purpose: a control character immediately followed by two or more letters.
print()
print("5l. check documentation for Cyrillic text and lost LaTeX escapes")
# A Cyrillic Ghe (U+0413) once appeared in place of Greek Gamma. Check
# whole words as well as look-alikes, including the research notes.
_CYR = re.compile('[' + chr(0x0400) + '-' + chr(0x052F) + ']')
_CTRL = {chr(7): 'a', chr(8): 'b', chr(9): 't', chr(11): 'v', chr(12): 'f'}
_text_issues = []
for _dp, _dn, _fn in _sweep():
    _dn[:] = [_d for _d in _dn if _d not in ('__pycache__', '.git')]
    for _f in _fn:
        if not _f.lower().endswith(('.md', '.tex', '.txt', '.rst', '.bib', '.cff')):
            continue
        _p = os.path.join(_dp, _f)
        if os.path.commonpath([HERE, _p]) == HERE and _ignored(_p):
            continue
        _rel = os.path.relpath(_p, os.path.dirname(HERE))
        try:
            _t = io.open(_p, encoding='utf-8').read()
        except (IOError, UnicodeDecodeError) as _err:
            _text_issues.append('%s could not be read as UTF-8 (%s)' % (_rel, _err))
            continue
        _m = _CYR.search(_t)
        if _m:
            _text_issues.append('%s:%d contains Cyrillic U+%04X' %
                                (_rel, _t.count(chr(10), 0, _m.start()) + 1, ord(_m.group())))
        if not _f.lower().endswith(('.md', '.tex')):
            continue
        for _i, _L in enumerate(_t.split(chr(10)), 1):
            for _c, _n in _CTRL.items():
                for _m in re.finditer(re.escape(_c) + '[A-Za-z]{2,}', _L):
                    _text_issues.append('%s:%d looks like a lost backslash before %s%s'
                                        % (_rel, _i, _n, _m.group(0)[1:]))
if _text_issues:
    for _h in _text_issues[:8]:
        bad(_h)
else:
    print("   documentation and research notes passed the text checks")

# ---- 5m. no table anywhere quotes a superseded value of a claim ------------------------
# A textual search for the old number is not enough: the package README separates thousands
# with U+202F, so grepping "361 275 383" missed it while it was on the page.  This is
# relational instead -- any row naming a claimed dimension and quoting a number within 3%
# of that claim must quote the claim exactly.  A floor or an ERS total is never that close.
print()
print("5m. check current registry columns and retained proof tables")
# In --write-results mode the claims are about to change and the documents have not been
# brought along yet, so this is a regeneration step, not a defect: run it only in the
# checking pass.  Otherwise a claim could never be raised -- the write would be blocked by
# documents that cannot be fixed until the write has happened.
if '--write-results' in sys.argv:
    print("   skipped: this run REGENERATES the claims the documents are compared against")
    _stale = []
else:
    _SEPS = (chr(0x202f), chr(0xa0), chr(0x2009), ',', chr(92) + ',')


    def _cell(_x):
        _x = _x.strip().replace('**', '').replace('`', '')
        for _sep in _SEPS:
            _x = _x.replace(_sep, ' ')
        _x = _x.replace(' ', '')
        # not .isdigit(): that is True for superscripts like 2³⁹, which int() then rejects
        return int(_x) if re.match(r'^[0-9]+$', _x) else None


    _canon = dict((_d, _v) for _d, _v, _p, _h in claims)
    _stale = []
    # These proof documents carry frozen coordinate-package manifests. Their
    # dated comparison tables remain part of the original certificate bytes.
    _frozen_proofs = {
        'verifications/improved/dim54-59-p48-coverage/README.md':
            'c58ee2a6acb4d0e18799b9a31500d59c7a0b7964f6628158beecb18faa98d014',
        'verifications/improved/dim54-60-p48-tail-antipodes/README.md': '3a33db541a30977c02568884591cb3f4c0050e10e982e12a5e5b67633825f7d0',
        'verifications/improved/dim50-59-p48-joint-transport/README.md': '6fb701d44038120bb3f76957db5dc7d80a06527ddec51daa48b587f3896135c7',
        'verifications/improved/dim49-60-p48-pointwise-refill/README.md':
            'daf064d4dae3e569bc4b707a207c1a0e201894e2709c0db81835a2ecf1b56805',
        'verifications/improved/dim49-60-p48-signed-refill/README.md':
            'c6b0f587538dd8973d7a6989d89ec27744d2b410aee7279f0ee253d5d6ec7381',
        'verifications/improved/dim93-96-e7-rs-root-augmentation/three_basis_final_independent_20261117/input/PROOF.md':
            'f025abd12bca5eb17a6fbefef0e77ce39e0aff1e0ce53e1177628ce650020448',
        'verifications/improved/dim93-96-e7-rs-root-augmentation/three_basis_final93_96_20261117/PROOF.md':
            'f025abd12bca5eb17a6fbefef0e77ce39e0aff1e0ce53e1177628ce650020448',
        'verifications/improved/dim26-30-asymmetric-exchanges/README.md':
            '7be3f41eaa0e998941ec34fc3bb3f89b88620bdc07064eac1b48713545fc3021',
        'verifications/improved/dim26-31-residual-completions/README.md':
            '2bc1a0707bdf2ff160ef6576050a7b593a72304cc57f1a610e368a622fd9c0c0',
        'verifications/improved/dim27-31-joint-refills/README.md':
            'b410093caa06be18b01e7486d7bff406ef1d4014efaab98d68395ee07cf77b63',
        'verifications/improved/dim29-30-midpoint-replacements/source/README.md':
            'e834854ad153bd09cf471129f2ed2b30816ef0fc44a7a120ef204af6441d525a',
    }
    # The package index identifies earlier certificates as retained constructions.
    # Only an exact value registered for that package and dimension can explain
    # a historical row. A column labelled as the current registry must still agree.
    _retained = {k: {v} for k, v in WITHDRAWN_COUNTS.items()}
    for _hd, _hv, _hp, _, _ in SUPERSEDED:
        _retained.setdefault((_hp, _hd), set()).add(_hv)
    for _dp, _dn, _fn in _sweep():
        _dn[:] = [_x for _x in _dn if _x not in ('__pycache__', '.git', 'research', 'colab')]
        for _f in _fn:
            # RESULTS.md is the generated authority these claims are read FROM, and in
            # --write-results mode it is the output; comparing it with itself would deadlock a
            # regeneration on its own staleness.  Step 5 already compares it, claim by claim.
            if not _f.endswith('.md') or _f in ('KNOWLEDGE.md', 'RESULTS.md'):
                continue
            _p = os.path.join(_dp, _f)
            try:
                _lines = io.open(_p, encoding='utf-8').read().split(chr(10))
            except (IOError, UnicodeDecodeError):
                continue
            _proof_rel = os.path.relpath(_p, HERE).replace(os.sep, '/')
            if _proof_rel in _frozen_proofs:
                import hashlib as _proof_hashlib
                with open(_p, 'rb') as _proof_stream:
                    _proof_digest = _proof_hashlib.sha256(_proof_stream.read()).hexdigest()
                if _proof_digest != _frozen_proofs[_proof_rel]:
                    bad('frozen historical proof hash mismatch: ' + _proof_rel)
                continue
            _package_parts = _proof_rel.split('/')
            _owner = (_package_parts[2] if _package_parts[:2] == ['verifications', 'improved']
                      and len(_package_parts) >= 4 else None)
            _header = None
            for _i, _L in enumerate(_lines, 1):
                if not _L.lstrip().startswith('|'):
                    _header = None
                elif _header is None:
                    _header = _L.lower()
                if _L.count('|') < 3:
                    continue
                _parts = [_x.strip() for _x in _L.split('|')]
                _d = _cell(_parts[1]) if len(_parts) > 1 else None
                if _d not in _canon:
                    continue
                _vals = [_cell(_x) for _x in _parts[2:]]
                _vals = [_v for _v in _vals if _v is not None and _v >= 1000]
                if (_header and len(_package_parts) == 4 and _f == 'README.md'
                        and re.search(r'current (?:registry|repo)', _header)
                        and not re.search(r'current repository bound \(\d+ \w+ \d{4}\)', _header)):
                    # These tables put the registry last. A named historical date
                    # qualifies the comparison in an archived certificate.
                    _last = _cell(_L.rstrip(' |').split('|')[-1])
                    if _last is not None and _last != _canon[_d]:
                        _stale.append('%s:%d current column gives %d for dimension %d, expected %d'
                                      % (_proof_rel, _i, _last, _d, _canon[_d]))
                        continue
                if _canon[_d] in _vals or _retained.get((_owner, _d), set()).intersection(_vals):
                    continue
                for _v in _vals:
                    if _canon[_d] * 0.97 <= _v <= _canon[_d] * 1.03:
                        _stale.append('%s:%d quotes %d for dimension %d; the claim is %d'
                                      % (os.path.relpath(_p, os.path.dirname(HERE)), _i,
                                         _v, _d, _canon[_d]))
                        break
if _stale:
    for _t in _stale[:8]:
        bad(_t)
else:
    print("   no stale comparison found outside the archived proof tables")

# ---- 5n. no private tau table disagrees with common/published.py -----------------------
# axis_rotate.py and verify_poles.py both carried tau(20) = 17400 and tau(21) = 27720 until
# 2026-08-27.  Those are Lambda_20 and Lambda_21; the best known configurations in 20 and 21
# are not lattices, and both entries were 2048 low.  Nothing computed used them -- they set a
# printed column and an "AT THE CEILING" note -- so nothing failed, and the repository simply
# stated tau(20) two ways.  Retyping the two numbers would fix this instance; reading
# published.py fixes the class, and this check keeps the next copy from being retyped.
print()
print("5n. no script carries a tau table that disagrees with common/published.py")
_drift = []
for _dp, _dn, _fn in _sweep():
    _dn[:] = [_d for _d in _dn if _d not in ('__pycache__', '.git', 'research', 'colab')]
    for _f in _fn:
        if not _f.endswith('.py'):
            continue
        _p = os.path.join(_dp, _f)
        try:
            _t = io.open(_p, encoding='utf-8').read()
        except (IOError, UnicodeDecodeError):
            continue
        for _m in re.finditer(r'TAU\s*=\s*\{([^{}]*)\}', _t):
            _body = _m.group(1)
            if '"' in _body or chr(39) in _body:      # keyed by root-system name, not by k
                continue
            try:
                _d = eval('{' + _body + '}', {'__builtins__': {}}, {})
            except Exception:
                continue
            # eval of a brace body gives a SET for {1, 2, 3} and a dict for {1: 2}, and
            # .items() was called before anything checked which.  A set literal named TAU
            # anywhere in the swept tree crashed this, clone or not.
            if not isinstance(_d, dict) or not _d or not all(
                    isinstance(_k, int) and isinstance(_v, int) for _k, _v in _d.items()):
                continue
            for _k in sorted(_d):
                if _k in PUBTAU and _d[_k] != PUBTAU[_k]:
                    _drift.append('%s says tau(%d) = %d; common/published.py says %d'
                                  % (os.path.relpath(_p, os.path.dirname(HERE)),
                                     _k, _d[_k], PUBTAU[_k]))
if _drift:
    for _x in _drift[:8]:
        bad(_x)
else:
    print("   every tau table in the tree agrees with the published one, entry for entry")

# ---- 5o. the rotated axis layers lie in the axis space --------------------------------
# Dimension 72+k puts the cap directions AND the poles in one R^k.  Several direction sets
# are stored in more coordinates than they span -- Lambda_21's cross-section is 27 720
# vectors in Lambda_24's 24 coordinates spanning 21 -- and the first rotations built for
# those layers were isometries of the STORED coordinates, which carried the poles out of
# R^k.  Every inner product was right; the configuration needed R^96 instead of R^93.  The
# rotation is linear, so checking a basis of the span settles it, which is why this costs
# nothing and can sit in the fast audit.
print()
print("5o. every rotated axis layer lies in the axis space")
_pkg = os.path.join(HERE, 'verifications', 'improved', 'dim73-95-gamma72-caps')
if os.path.exists(os.path.join(_pkg, 'scripts', 'axis_block.py')):
    sys.path.insert(0, os.path.join(_pkg, 'scripts'))
    from axis_block import directions as _dirs, preserves_span as _pspan, rows as _rows
    _R = _rows()
    _leaks = []
    for _k in [_x for _x in range(9, 24) if _x != 11]:
        _f = os.path.join(_pkg, 'data', 'poles_rot_%d.npz' % _k)
        if not os.path.exists(_f):
            continue
        _W, _c, _m = _dirs(_k, _R)
        if not _pspan(_W, np.load(_f, allow_pickle=True)['N']):
            _leaks.append('k=%d: the rotation carries the poles out of R^%d, so dimension '
                          '%d does not hold' % (_k, _k, 72 + _k))
    if _leaks:
        for _x in _leaks:
            bad(_x)
    else:
        print("   all %d rotated layers are inside R^k, checked on a basis of the span"
              % len([1 for _k in range(9, 24)
                     if os.path.exists(os.path.join(_pkg, 'data', 'poles_rot_%d.npz' % _k))]))
else:
    bad("scripts/axis_block.py is missing: the axis-space check cannot run")

# ---- 5p. verify_poles.py's docstring states the size of the layers; is it still true? --
# The same claim in the PAPER is guarded by paper/factcheck.py, which reads the percentage
# out of the text and brackets it with the shipped layers.  This one sat in a script header
# with nothing reading it, and script headers are where a measured number goes stale in
# silence: it claimed "between 86% and 100% ... above 98% once k >= 12" while the layers
# moved twice underneath it.  Same treatment: derive, then parse.
print()
print("5p. the layer percentages in verify_poles.py's header are still the measured ones")
_vp = os.path.join(_pkg, 'scripts', 'verify_poles.py')
if os.path.exists(_vp):
    # Self-contained: 5o's imports live inside its own branch, and a check that runs only
    # when the check above it did is a check that can disappear without saying so.
    sys.path.insert(0, os.path.join(_pkg, 'scripts'))
    from axis_block import directions as _dirs5p, rows as _rows5p
    _R5p = _rows5p()
    _pcs = {}
    for _k in range(3, 24):
        # The layer file follows the CAP SET, not the dimension.  At k = 12 and 13 the
        # directions are the Kappa sections K_12 and K_13 and the layer is
        # poles_kap_<k>.npz; poles_rot_<k>.npz there would be a layer of Lambda_k, whose
        # indices point at vectors this W does not contain -- a percentage computed from
        # the pair would be arithmetic performed on two unrelated objects.
        _names = (('poles_kap_%d.npz' % _k,) if _R5p.get(_k, {}).get('W') == 'kappa'
                  else ('poles_rot_%d.npz' % _k, 'poles_rot_k%d.npz' % _k))
        _f = [_x for _x in _names if os.path.exists(os.path.join(_pkg, 'data', _x))]
        if not _f:
            continue
        _lay = len(np.load(os.path.join(_pkg, 'data', _f[0]))['keep'])
        if _k <= 8:
            # the direction set IS the root system, and |roots| = tau(k) for A3 .. E8
            _nz = PUBTAU[_k]
        else:
            _W5p, _c5p, _m5p = _dirs5p(_k, _R5p)
            _nz = len(_W5p)
        _pcs[_k] = 100.0 * _lay / _nz
    _flat5p = ' '.join(io.open(_vp, encoding='utf-8').read().split())
    _mm = re.search(r'keep between (\d+)% and 100% of the direction set; the caps are '
                    r'small and the smallest layer, at k = (\d+), is ([0-9.]+)% of it',
                    _flat5p)
    if not _mm:
        bad("verify_poles.py no longer states the layer floor in the shape 5p reads")
    else:
        _said, _saidk, _saidpc = (int(_mm.group(1)), int(_mm.group(2)),
                                  float(_mm.group(3)))
        _worst = min(_pcs, key=lambda _x: _pcs[_x])
        if not (_said <= _pcs[_worst] < _said + 1):
            bad("verify_poles.py says the layers keep at least %d%%; the smallest is %.2f%%"
                % (_said, _pcs[_worst]))
        elif _saidk != _worst or abs(_saidpc - _pcs[_worst]) > 0.005:
            bad("verify_poles.py names k = %d at %.2f%% as the smallest layer; it is "
                "k = %d at %.2f%%" % (_saidk, _saidpc, _worst, _pcs[_worst]))
        elif max(_pcs.values()) != 100.0:
            bad("verify_poles.py says 100%% is attained; the largest layer is %.2f%%"
                % max(_pcs.values()))
        else:
            print("   %d layers, %.2f%% at k = %d up to 100%% -- the header agrees"
                  % (len(_pcs), _pcs[_worst], _worst))
else:
    bad("scripts/verify_poles.py is missing")

# ---- 5r. the record-configuration axis layers, and the table that describes them --------
print()
print("5r. the record axis layers agree with the README table that states them")
_recs = {}
for _k in range(9, 24):
    for _nm in ('poles_rec_%d.npz' % _k, 'poles_sqrt2_%d.npz' % _k):
        _p = os.path.join(_pkg, 'data', _nm)
        if not os.path.exists(_p):
            continue
        _z = np.load(_p)
        _recs[_k] = int(len(_z['keep']))
        if _nm.startswith('poles_rec') and 'sha' not in _z.files:
            bad("data/%s is unsealed: run scripts/seal_record.py" % _nm)
        if _recs[_k] > PUBTAU[_k]:
            bad("the layer at k = %d is %d, above tau(k) = %d" % (_k, _recs[_k], PUBTAU[_k]))
if not _recs:
    print("   no record-configuration layer is shipped")
else:
    _rd = io.open(os.path.join(_pkg, 'README.md'), encoding='utf-8').read()
    _sec = _rd.find('The poles do not have to be a copy of the caps')
    if _sec < 0:
        bad("the package README no longer describes the record-configuration layers")
    else:
        # bound the window at the NEXT table: the per-k layer table below this one has
        # the same first three columns, and without the bound 5r reads fifteen rows out
        # of it against four shipped layers.
        _end = _rd.find('| dim | k | shell layer |', _sec)
        _win = _rd[_sec:_end if _end > _sec else _sec + 6000]
        _rows = re.findall(r'^\| (\d+) \| (\d+) \| ([0-9 \u00a0\u202f]+) \| '
                           r'([0-9 \u00a0\u202f]+) \| ([0-9 \u00a0\u202f]+) \|',
                           _win, re.M)
        _said = {}
        for _d, _kk, _before, _now, _tau in _rows:
            _said[int(_kk)] = (int(re.sub(r'[^0-9]', '', _now)),
                               int(re.sub(r'[^0-9]', '', _tau)))
        if set(_said) != set(_recs):
            bad("the README table describes k = %s; the shipped layers are k = %s"
                % (sorted(_said), sorted(_recs)))
        for _k in sorted(set(_said) & set(_recs)):
            if _said[_k][0] != _recs[_k]:
                bad("the README says dimension %d has %d poles; the shipped layer has %d"
                    % (72 + _k, _said[_k][0], _recs[_k]))
            elif _said[_k][1] != PUBTAU[_k]:
                bad("the README quotes tau(%d) = %d; the table says %d"
                    % (_k, _said[_k][1], PUBTAU[_k]))
        # the two axis spaces where the discriminant forbids a frame: 18 and 22, recomputed
        _noframe = []
        for _k in (18, 22):
            _W = np.load(os.path.join(_pkg, 'data', 'lam%d_W.npy' % _k)).astype(np.int64)
            _W = _W[:, np.abs(_W).sum(0) > 0]
            _r = int(np.linalg.matrix_rank(_W.astype(np.float64)))
            if _r % 2 == 0:
                _noframe.append(_k)
        if not all(('k = %d' % _k) in _rd[_sec:_sec + 6000] or
                   ('| **3** |' in _rd[_sec:_sec + 6000]) for _k in _noframe):
            bad("the README no longer names the axis spaces with no frame")
        print("   %d layers, %d described in the README table, tau(k) quoted correctly"
              % (len(_recs), len(_said)))

# The list of dimensions whose axis layer reaches tau(k) exactly is stated in prose in two
# documents and guarded by nothing.  It has just gained dimension 83, which had no layer at
# all.  Derive it and parse it: a list like this is precisely what goes stale in silence.
_ceil = []
for _k in range(1, 24):
    _best = 0
    for _nm in ('poles_rec_%d.npz' % _k, 'poles_sqrt2_%d.npz' % _k, 'poles_rot_%d.npz' % _k,
                'poles_rot_k%d.npz' % _k):
        _p = os.path.join(_pkg, 'data', _nm)
        if os.path.exists(_p):
            _best = max(_best, int(len(np.load(_p)['keep'])))
    for _nm in ('poles_%d.npy' % _k, 'poles_k%d.npy' % _k):
        _p = os.path.join(_pkg, 'data', _nm)
        if os.path.exists(_p):
            _best = max(_best, 2 * len(np.load(_p)))
    if _best and _k in PUBTAU and _best == PUBTAU[_k]:
        _ceil.append(72 + _k)


def _spanlist(_xs):
    """'74-82, 86, 88' from a sorted list of integers, en-dash for the ranges"""
    _out, _i = [], 0
    while _i < len(_xs):
        _j = _i
        while _j + 1 < len(_xs) and _xs[_j + 1] == _xs[_j] + 1:
            _j += 1
        _out.append(str(_xs[_i]) if _j == _i else
                    '%d%s%d' % (_xs[_i], chr(0x2013), _xs[_j]))
        _i = _j + 1
    return ', '.join(_out)


_want = _spanlist(sorted(_ceil))
_seen, _here = 0, 0
for _rel in ('../notes/PAPER-WORKLOG.md', '../notes/SUBMISSION-all-dimensions.md'):
    _fp = os.path.join(HERE, _rel)
    if not os.path.exists(_fp):
        continue
    _here += 1
    _flat = ' '.join(io.open(_fp, encoding='utf-8').read().split())
    for _m in re.finditer(r'reach(?:es|ing) \u03c4\(k\) exactly in (?:dimensions )?'
                          r'([0-9,\u2013 ]+?)\. ', _flat + ' '):   # to the PERIOD: the list is
                          # "74-83, 86, 88", and stopping at the first comma read
                          # only the first range and reported its own bug

        _seen += 1
        _got = _m.group(1).strip().rstrip('.').strip()
        if _got != _want:
            bad("%s says the layer reaches tau(k) exactly in %s; it is %s"
                % (_rel, _got, _want))
if not _here:
    # Both documents are the author's working folder, not the deliverable.  In a clone of
    # this package alone the sentence does not exist, so there is nothing to be wrong --
    # and reporting a failure there made `python audit.py`, the first command the README
    # gives a reviewer, end in "1 FAILURES" on a clean checkout.
    print("   the outer working folder is not here, so the sentence it states is not "
          "checked; the layer is at tau(k) in %s" % _want)
elif not _seen:
    bad("no document states which dimensions reach tau(k) exactly, in the shape 5r reads")
else:
    print("   the layer is at tau(k) in %s; %d document(s) agree" % (_want, _seen))


# ---- 5q. the denominator digit-ranges quoted in prose ---------------------------------
# paper/README.md and the package README each say how many digits the rotations'
# denominators run to.  Both said "three to ..." while the shipped layers start at two.  Both
# were right when written; the search only began preferring a small denominator on
# 2026-08-29, and D = 19 at k = 7 falsified them silently.
print()
print("5q. the axis-layer figures quoted only in prose match the shipped layers")
_NUM = {'one': 1, 'two': 2, 'three': 3, 'four': 4, 'five': 5, 'six': 6, 'seven': 7,
        'eight': 8,
        'nine': 9, 'ten': 10, 'eleven': 11, 'twelve': 12, 'thirteen': 13, 'fourteen': 14,
        'fifteen': 15, 'sixteen': 16, 'seventeen': 17, 'eighteen': 18, 'nineteen': 19}
_dg = {}
for _k in list(range(3, 9)) + [_x for _x in range(9, 24) if _x != 11]:
    for _f in ('poles_rot_%d.npz' % _k, 'poles_rot_k%d.npz' % _k):
        _p = os.path.join(_pkg, 'data', _f)
        if os.path.exists(_p):
            _dg[_k] = len(str(int(np.load(_p)['D'][0])))
if not _dg:
    bad("no rotated axis layer to read a denominator from")
else:
    _lo, _hi = min(_dg.values()), max(_dg.values())
    _said = []
    for _rel in ('../notes/PAPER-WORKLOG.md',
                 'verifications/improved/dim73-95-gamma72-caps/README.md'):
        _fp = os.path.join(HERE, _rel)
        if not os.path.exists(_fp):
            continue
        _flat = ' '.join(io.open(_fp, encoding='utf-8').read().split())
        for _m in re.finditer(r'denominator[^.]{0,60}?with (\w+) to (\w+) digits', _flat):
            _a, _b = _NUM.get(_m.group(1)), _NUM.get(_m.group(2))
            if _a is None or _b is None:
                # A number-word this table does not know reads as None and then compares
                # unequal, which is the right verdict by accident.  Say what happened.
                bad("5q cannot read the number-word '%s' or '%s'"
                    % (_m.group(1), _m.group(2)))
                continue
            _said.append((os.path.basename(os.path.dirname(_fp)) + '/README.md', _a, _b))
    if not _said:
        bad("no document states a denominator digit range in the shape 5q reads")
    else:
        _wrong = [(w, a, b) for w, a, b in _said if (a, b) != (_lo, _hi)]
        if _wrong:
            for _w, _a, _b in _wrong:
                bad("%s says the denominators run to %s..%s digits; they run %d..%d"
                    % (_w, _a, _b, _lo, _hi))
        else:
            print("   %d layers, denominators of %d to %d digits; %d document(s) agree"
                  % (len(_dg), _lo, _hi, len(_said)))

    # The other axis-layer figure that lives only in prose: what the shell rule cost, i.e.
    # what the rotated layers gain over it across 73-95.  Three documents quote it; two are
    # generated, this is the check that keeps all three honest.
    _sh = _ro = 0
    for _k in range(1, 24):
        _s1 = 0
        for _f in ('poles_%d.npy' % _k, 'poles_k%d.npy' % _k):
            _p = os.path.join(_pkg, 'data', _f)
            if os.path.exists(_p):
                _s1 = 2 * len(np.load(_p))
        _r1 = _s1
        # the CURRENT layer, whichever of the four kinds it is: the documents this compares
        # against say in so many words that their counts are the current ones.
        for _f in ('poles_rot_%d.npz' % _k, 'poles_rot_k%d.npz' % _k,
                   'poles_rec_%d.npz' % _k, 'poles_sqrt2_%d.npz' % _k,
                   # k = 12 and 13 since 2026-08-30: a rotated copy of the Kappa cap set
                   'poles_kap_%d.npz' % _k):
            _p = os.path.join(_pkg, 'data', _f)
            if os.path.exists(_p):
                _r1 = max(_r1, len(np.load(_p)['keep']))
        _sh += _s1
        _ro += _r1
    _tot = _ro - _sh
    _quotes = []
    for _rel, _pat in (('README.md',
                        r'became the search space, and cost ([0-9\u202f ]+) spheres'),
                       ('RESEARCH_GUIDE.md',
                        r'became the search space, and cost ([0-9\u202f ]+) spheres'),
                       ('../notes/PAPER-WORKLOG.md',
                        r'\*\*\+([0-9\u202f ]+) spheres across \w+ dimensions\*\*'),
                       ('../notes/SUBMISSION-all-dimensions.md',
                        r'are worth ([0-9\u202f ]+) spheres across')):
        _fp = os.path.join(HERE, _rel)
        if not os.path.exists(_fp):
            continue
        _m = re.search(_pat, ' '.join(io.open(_fp, encoding='utf-8').read().split()))
        if _m:
            _quotes.append((_rel, int(re.sub(r'[^0-9]', '', _m.group(1)))))
    if not _quotes:
        bad("no document states what the shell rule cost, in the shape 5q reads")
    else:
        _off = [(w, v) for w, v in _quotes if v != _tot]
        if _off:
            for _w, _v in _off:
                bad("%s says the axis layers are worth %d spheres over the shell rule; "
                    "the shipped layers give %d" % (_w, _v, _tot))
        else:
            print("   the axis layers are worth %d over the shell rule; %d document(s) agree"
                  % (_tot, len(_quotes)))

print()
print("5s. the READMEs quote the size run_all.py and this tree actually have")
# "19 scripts, about 7 minutes" against a table of 53 taking 28, and "~300 files / 37 MB"
# against 359 -- a fifth out, in the first command a reader runs and in the line that says
# how big the download is.  Both are measured here instead of read.
sys.path.insert(0, HERE)
try:
    from run_all import JOBS as _JOBS                                        # noqa: E402
except Exception as _e:                                                      # noqa: BLE001
    bad("run_all.py does not import: %s" % _e)
    _JOBS = None
if _JOBS is not None:
    _fast = sum(1 for _j in _JOBS if _j[4])
    _rmp = os.path.join(HERE, 'README.md')
    _rm = _project_documentation()
    # README.md states it and so does run_all.py's own header, in the same phrasing, so one
    # regex covers both.  The header was the one that went stale unnoticed: it read
    # "55 scripts ... 71 scripts" against 59 and 74 on 2026-09-15.
    _rdoc = io.open(os.path.join(HERE, 'run_all.py'), encoding='utf-8').read()[:1500]
    _q = re.findall(r'python run_all\.py\s*(--full)?\s*#.*?(\d+) scripts', _rm + _rdoc)
    if len(_q) != 4:
        bad("README.md and run_all.py's header no longer state the script counts of both modes")
    else:
        _want = {'': _fast, '--full': len(_JOBS)}
        _off = [(f or 'fast', int(v)) for f, v in _q if int(v) != _want[f]]
        if _off:
            for _f, _v in _off:
                bad("README.md or run_all.py's header says the %s set is %d scripts; run_all.py has %d"
                    % (_f, _v, _want['' if _f == 'fast' else '--full']))
        else:
            print("   README.md gives %d fast and %d in all, which is the table"
                  % (_fast, len(_JOBS)))
    # the tree's own size, after its own .gitignore -- the number the root README quotes
    _n = _b = 0
    for _dp, _dn, _fn in os.walk(HERE):
        _dn[:] = [_d for _d in _dn if _d not in ('__pycache__', '.git', 'selftest-tmp')]
        for _f in _fn:
            _p = os.path.join(_dp, _f)
            if _ignored(_p):
                continue
            _n += 1
            _b += os.path.getsize(_p)
    _mb = _b / 1e6
    if _rr is None:
        print("   the outer working folder is not here, so its size line is not checked; "
              "the tree is %d files, %.0f MB" % (_n, _mb))
    else:
        _m = re.search(r'the deliverable\*\*, ~?([0-9]+) files / ([0-9]+) MB', _rr)
        if not _m:
            bad("the root README no longer states the deliverable's file count and size")
        else:
            _sf, _sm = int(_m.group(1)), int(_m.group(2))
            _e1 = abs(_sf - _n) / float(_n)
            _e2 = abs(_sm - _mb) / _mb
            if _e1 > 0.05 or _e2 > 0.05:
                bad("the root README says %d files / %d MB; the tracked tree is %d / %.0f "
                    "(%.0f%% and %.0f%% out)" % (_sf, _sm, _n, _mb, 100 * _e1, 100 * _e2))
            else:
                print("   the root README's %d files / %d MB is the tracked %d / %.0f MB, "
                      "within 5%%" % (_sf, _sm, _n, _mb))

print()
# ---- 5t. the root README's headline table against the registered values ----------------
print()
print("5t. the root README's dimension table quotes the registered values")
# The root README carried 220 450 for dimension 30 after the claim had moved twice: a number
# in prose that nothing downstream reads goes stale silently.  Parse every row of the form
# `| dim | ... | **value** |` and compare with the claim for that dimension.
if _rr is None:
    print("   the outer working folder is not here, so there is no root README to check")
else:
    _vals = dict((_d, _v) for _d, _v, _p, _h in claims)
    _rows = re.findall(r"^\|\s*(\d+)\s*\|[^|]*\|\s*\*\*([0-9   ]+)\*\*\s*\|", _rr, re.M)
    if not _rows:
        bad("the root README no longer has a dimension table with bolded values")
    else:
        _nbad = 0
        for _ds, _vs in _rows:
            _d = int(_ds); _v = int(re.sub(r"[^0-9]", "", _vs))
            if _d in _vals and _v != _vals[_d]:
                bad("the root README says tau(%d) >= %d; the claim is %d" % (_d, _v, _vals[_d]))
                _nbad += 1
        if not _nbad:
            print("   %d bolded rows, every one of them a registered value" % len(_rows))
        # ... and the VALUES being guarded is why the MEMBERSHIP drifted: dimension 18 is the
        # first dimension of the paper's own title and has its own row in its Table 1, and it
        # was missing from this README altogether -- from the table AND from the sentence that
        # accounts for the rest -- because nothing compared the enumeration.  Same scoped-claim
        # trap as CITATION.cff below.  The README states its own accounting, so check it: the
        # table plus the "plus dimensions ..." sentence must cover every claim exactly once.
        _shown = set(int(_d) for _d, _v in _rows)
        _plus = re.search(r'plus dimensions([^.]*)\.', _rr)
        _listed = set()
        if _plus:
            for _a, _b, _c in re.findall(r'(\d+)\s*[-–]\s*(\d+)|(\d+)', _plus.group(1)):
                _listed |= {int(_c)} if _c else set(range(int(_a), int(_b) + 1))
        _acct = _shown | _listed
        _claimed = set(_vals)
        if _plus is None:
            bad("the root README has no 'plus dimensions ...' sentence accounting for the rest")
        elif _shown & _listed:
            bad("the root README both tabulates and lists dimension(s) %s"
                % sorted(_shown & _listed))
        elif _acct != _claimed:
            bad("the root README accounts for %s and omits %s"
                % (sorted(_acct - _claimed) or 'nothing extra',
                   sorted(_claimed - _acct) or 'nothing'))
        else:
            print("   %d tabulated + %d listed = the %d claims, each exactly once"
                  % (len(_shown), len(_listed), len(_claimed)))

print("6. every claim says what would have to change for it to improve")
_unclassified = [d for d, v, pkg, how in claims if status_for(d)[0] is None]
if _unclassified:
    bad("no status for dimension(s) %s -- classify them in common/status.py"
        % sorted(_unclassified))
else:
    _by = {}
    for d, v, pkg, how in claims:
        _by.setdefault(status_for(d)[0], []).append(d)
    for _st in sorted(_by):
        _ds = _by[_st]
        _rng = runs(_ds)
        print("   %-10s %2d dims  %-12s %s" % (_st, len(_ds), _rng, LEGEND[_st]))

# The counts quoted in the front matter drift when a dimension is added: CITATION.cff still
# said 44 and omitted 68-69 long after they were claimed.  Tie them to the claim list.
_cff = os.path.join(HERE, 'CITATION.cff')
if os.path.exists(_cff):
    _t = io.open(_cff, encoding='utf-8').read()
    _t = _t.replace('\r\n', '\n')
    if ('in %d\n  dimensions' % len(claims)) not in _t:
        bad("CITATION.cff does not say '%d dimensions'" % len(claims))
    else:
        print("   CITATION.cff agrees that there are %d" % len(claims))
    # ... and the COUNT being guarded is why the LIST drifted: the abstract still ended at
    # 73-95 after dimension 96 was claimed, because nothing compared the enumeration.  A
    # guarded number beside an unguarded list is the scoped-claim trap.
    _abs = ' '.join(_t.split())
    _abs = _abs[_abs.index('dimensions:'):] if 'dimensions:' in _abs else ''
    _abs = _abs[:_abs.index('.')] if '.' in _abs else _abs
    _listed = set()
    for _tok in re.findall(r'(\d+)\s*-\s*(\d+)|(\d+)', _abs):
        if _tok[2]:
            _listed.add(int(_tok[2]))
        else:
            _listed |= set(range(int(_tok[0]), int(_tok[1]) + 1))
    _want = {d for d, _v, _p, _h in claims}
    if _listed != _want:
        bad("CITATION.cff enumerates %s, the claims are %s (missing %s, extra %s)"
            % (runs(sorted(_listed)), runs(sorted(_want)),
               runs(sorted(_want - _listed)) or 'none',
               runs(sorted(_listed - _want)) or 'none'))
    else:
        print("   CITATION.cff enumerates exactly those %d dimensions" % len(_listed))
_rm = os.path.join(HERE, 'README.md')
if os.path.exists(_rm):
    _t = io.open(_rm, encoding='utf-8').read()
    if ('**%d dimensions**' % len(claims)) not in _t:
        bad("README.md does not say '**%d dimensions**'" % len(claims))
    else:
        print("   README.md agrees that there are %d" % len(claims))
# ... and the same count is written in prose all over the tree, where nothing tied it to
# anything.  Going from 46 to 47 needed fifteen edits in three separate sweeps, each found by
# grepping a different phrasing, which is the duplicated-constant problem at documentation
# scale.  Sweep for a claim-count that is not the claim count.  HISTORICAL lines are allowed,
# but only by being named here with a reason -- an allowlist that must be read, not a pattern
# that silently forgives.
# "claims" is also a VERB: "Dimension 83 claims none" and "dimension 73-80 claims take no
# poles" are not counts.  So require a determiner in front, or an unambiguous noun after.
_COUNT_RE = re.compile(
    r'(?:all|the|among the|of the)\s+(\d{2})\s+claims\b'
    r'|(?<![-\u2013\u2014\d.])(\d{2})\s+claims,'
    r'|counted among the\s+(\d{2})\b'
    r'|(?<![-\u2013\u2014\d.])(\d{2})\s+(?:improvements|dimensions improved)\b'
    # "the full table of all 50 is RESULTS.md" has no noun after the number and stood
    # at 50 while the count was 52, because every alternative above needed one.
    r'|(?:table|list) of all\s+(\d{2})\b',
    re.I)
_COUNT_OK = {
    # dated entries in the knowledge base, describing the state at the time of writing
    ('KNOWLEDGE.md', '**Running total: 53 dimensions improved**'),  # explicitly dated 2026-09-15
    ('KNOWLEDGE.md', '**`kissing_verifications` brought in line.**  46 claims'),
    ('KNOWLEDGE.md', '`recheck_all.py` recomputes all 46'),
    # Research-log entries retain the registry scope before this integration.
    ('KNOWLEDGE.md', 'Coverage is all 58 claims'),
    ('KNOWLEDGE.md', 'arithmetic behind 39 of the 58 claims'),
}
_count_bad = []
for _dp, _dn, _fn in list(os.walk(HERE)) + _walked:
    _dn[:] = [d for d in _dn if d not in ('__pycache__', '.git', 'classes', 'state')]
    for _f in _fn:
        if not _f.endswith(('.md', '.py', '.cff', '.tex')) or _f == 'audit.py':
            continue                       # audit.py quotes the strings it is looking for
        _p = os.path.join(_dp, _f)
        _rel = os.path.relpath(_p, HERE).replace('\\', '/')
        for _i, _line in enumerate(io.open(_p, encoding='utf-8', errors='replace'), 1):
            for _m in _COUNT_RE.finditer(_line):
                _n = next(g for g in _m.groups() if g)
                _in_paper = (_PAPERDIR is not None and
                             os.path.commonpath([os.path.abspath(_p), _PAPERDIR]) == _PAPERDIR)
                _expected_count = len(paper_claims) if _in_paper else len(claims)
                if int(_n) == _expected_count:
                    continue
                if any(_k in _line for _fk, _k in _COUNT_OK if _fk == _f):
                    continue
                _count_bad.append((_rel, _i, _line.strip()[:78]))
if _count_bad:
    for _rel, _i, _line in _count_bad:
        bad("%s:%d says a claim count that is not %d -- %s" % (_rel, _i, len(claims), _line))
else:
    print("   claim counts agree with their scope: repository %d, manuscript snapshot %d"
          % (len(claims), len(paper_claims)))

byp = {}
for d, v, pkg, how in claims:
    byp.setdefault(pkg, []).append(d)
for pkg in sorted(byp):
    ds = byp[pkg]
    print("   %-38s %2d dims: %s" % (pkg, len(ds),
          runs(ds) if len(ds) > 2 else ds))

# RESULTS.md is WRITTEN from these claims (--write), so a divergence between the two would
# otherwise be repaired by overwriting the file rather than reported.  Compare them.
_rp = os.path.join(HERE, 'RESULTS.md')
# In --write-results mode RESULTS.md is the OUTPUT, so comparing against it would only
# report the differences that the write is about to remove -- and the write is guarded on
# there being no failures, so the comparison would prevent its own fix.
if os.path.exists(_rp) and '--write-results' not in sys.argv:
    _txt = io.open(_rp, encoding='utf-8').read()
    _pat = re.compile(r'^\| (\d+) \| ([0-9  ]+) \| \*\*([0-9  ]+)\*\*', re.M)
    _res = {int(m.group(1)): int(re.sub(r'[^0-9]', '', m.group(3))) for m in _pat.finditer(_txt)}
    _mine = {d: v for d, v, _p, _h in claims}
    _agree = True
    if set(_res) != set(_mine):
        bad("RESULTS.md lists dimensions %s, the audit %s"
            % (sorted(set(_res) - set(_mine)), sorted(set(_mine) - set(_res))))
        _agree = False
    for _d in sorted(set(_res) & set(_mine)):
        if _res[_d] != _mine[_d]:
            bad("dim %d: RESULTS.md says %d, the audit recomputes %d"
                % (_d, _res[_d], _mine[_d]))
            _agree = False
    # The summary line used to print whatever the comparison found, so a reader skimming the
    # tail of a failing run was told RESULTS.md agreed on the line after being told which
    # dimensions it did not agree on.
    if _agree:
        print("   RESULTS.md agrees with every recomputed claim (%d dimensions)" % len(_mine))
    else:
        print("   RESULTS.md does NOT agree with the recomputation; see the failures above")

print()
print("=" * 92)
print("TOTAL %d registered dimensions.  %s"
      % (len(claims), "ALL CHECKS PASSED" if not fail else "%d FAILURES" % fail))
print("=" * 92)

# ------------------------------------------------------------------ RESULTS.md
if '--write-results' in sys.argv and not fail:
    def gr(x):
        return "{:,}".format(x).replace(",", "\u202f")

    PKGDOC = {
        'dim70-gamma72-mixed-a2-normals': 'Mixed Γ72 A2 normal embedding',
        'dim71-gamma72-single-block-refill': 'Single-block Γ72 refill',
        'dim73-82-gamma72-depth6-lattice': 'Depth-six Γ72 lattice shell',
        'dim89-96-rs-axis-code-repack': 'Restricted Reed–Solomon axis code',
        'dim91-92-anisotropic-three-row': 'Anisotropic three-row triality',
        'dim33-recentered-dense-split': 'Recentered dense-pair split',
        'dim34-dense-pair-split': 'Dense antipodal-pair split',
        'dim39-binary-orthoplex-cosets-834460': 'Orthoplex of affine binary cosets',
        'dim40-joint-octad-star-rebuild': 'Joint octad and star rebuild',
        'dim49-59-p48-reassignment': 'Signed class of 16,462 P48p heads and disjoint ownership',
        'dim59-68-sign-exchanges': 'Binary support and sign exchanges',
        'dim86-90-ternary-phases': 'Ternary phases from Meadows codes',
        'dim94-e6-transversal': 'All 72 E6 heads',
        'dim59-68-binary-projections': 'Binary projections and affine sign codes',
        'dim94-96-dodecacode-parity': 'Parity checks for the signed dodecacode',
        'dim89-93-julin-projections': 'Punctured axes and Julin sign projections',
        'dim49-59-p48-shell': 'P48p shell, a class of 16,505 and joint assignments',
        'dim49-59-p48-exchanges': 'P48p class of 16,500 and exchanges between tail lines',
        'dim89-96-heads-and-rows': 'Signed heads, multiple ternary phases and six-row replacements',
        'dim59-p48-signed103': 'Eight-for-six pure-tail exchange',
        'dim60-joint-parity-banks': 'Joint parity rephasing on the D4 fold',
        'dim61-joint-hamming-transfer': 'Joint Hamming-bank transfer',
        'dim62-dg-fourth-kerdock': 'Four spike prefixes with a Kerdock subcode',
        'dim64-rank32-outer-banks': 'Rank-32 outer support extension',
        'dim65-66-tag3-hybrid': 'Diagonal hybrid of weight-14 banks',
        'dim67-balanced-chart-restoration': 'Balanced Hamming chart restoration',
        'dim81-gamma72-d9-octad': 'D9 roots and even-octad tail layer',
        'dim82-83-gamma72-norm4-tail-weave': 'Norm-four and five-cube tail layers',
        'dim90-qr16-constant-rails': 'QR16 constant rails',
        'dim94-95-concentrated-six-coordinate-supports': 'Concentrated six-coordinate signed layer',
        'dim96-concentrated-six-coordinate-supports': 'Concentrated six-coordinate signed layer',
        'dim35-dense-pair-splits': 'Eight antipodal splits with twelve re-signed heads',
        'dim40-qr-central-split': 'QR48 central-word split with an exact forty-daughter shell',
        'dim79-86-norm10-triangle-layers': 'Gamma72 norm-ten shells with exact joint-moment and marginal duals, local triangle bounds and blocked independence recurrence',
        'dim70-gamma72-d4-planar-heads': 'D4-profile compression with anisotropic planar heads and independently replayed Gamma72 populations',
        'dim92-four-row-partition-heads': 'Four-row partition heads with three crosspolytope alphabets and compatible Reed-Solomon/root layers',
        'dim88-89-z8-prefix-anticode': 'Punctured Z8 prefix fibers with complete parent replay; 89D by thirteen mixed-latitude fibers',
        'dim87-89-hexagonal-phase-unions': 'Compressed ternary fibers with nonlinear hexagonal phases and pure-head root systems',
        'dim92-two-alphabet-fibers': 'Two Gray alphabets with D4 heads, shortened support/sign codes and compatible Reed-Solomon layers',
        'dim94-95-e6-e7-head-exchange': 'E6 and mixed E7 head exchanges with exact Reed-Solomon/root augmentation',
        'dim93-96-e7-rs-root-augmentation': 'Three crosspolytope alphabets, E7 head sections and exact Reed-Solomon/root augmentation',
        'dim93-96-three-crosspolytope-alphabets': 'Three isometric crosspolytope alphabets, exact root-head compression and full inherited parent minimum replay',
        'dim91-92-direct-latitude-layers': 'Direct signed-grid latitudes with exact linear ternary phase codes; published parent minima retained',
        'dim90-92-hexagonal-phase-layers': 'Pless weight 15 words with nonlinear 7812-word hexagonal phases; complete phase-pair and exact cross-layer checks, published parent minima',
        'dim68-91-lattice-code-continuation': 'mixed norm-8/norm-10 sections and antipodal ternary QR48 head compression with XOR-zero sparse layers; independent finite checks with explicit published source premises',
        'dim18-bent-hexagon': 'odd BW16 in R^16 plus a hexagon of tiers in R^2 whose three six-set families are bent cosets of RM(1,4) with pairwise-bent sums not summing to zero; tier B rises from 256 to 960',
        'dim25-lens-heads': '1016 heads in the lens of a minimal vector, no removal shared, plus one non-lattice equator point.  972 are class heads x = u + t- v and the other 44 are exact rationals, and the 44 are a MAXIMUM INDEPENDENT SET of the whole admissible pool rather than heads added one at a time: solving max |x| over the region of each owner against the class core alone gives a pool of 1188 heads, whose greedy answer is the 35 this package used to ship and whose CP-SAT answer is 44',
        'dim26-27-iota-triangles': 'the coset triangle of three norm-6 vectors on every triangle of directions, the side chosen per head; in 26 the second side is the involution image of the first.  On top of it a layer of FREE heads y = +-2v, which remove no equator point and are therefore worth 3 where a class head is worth 2: their conflicts with the class layer concentrate onto about 72 heads, so the deletions are shared and the trade is solved jointly -- 129 free heads for 77 class heads in dimension 27, since improved by B. Lindow to 2090 class heads, 168 axial normals and a 310-head second layer by optimising all three TOGETHER rather than in sequence (contributed, 2026-09-21; the artefact is contributed/dim27-joint-optimised-two-layer/).  In dimension 26 the free heads are given up instead: they are the ONLY thing blocking its second layer, because a free head y = 2v makes <Y,u> = 2<v,u> a multiple of 16, hence 32 the moment <v,u> = 16, above the bar of 24 whatever the geometry.  Over the class heads alone 1188 owners qualify and 324 fit, so dropping all 96 free heads costs 288 and buys 324: +36, and no free head can be put back.  Both dimensions carry a SECOND cap layer at |x|^2 = 3 with |y| = 1, at |x|^2 = 3: such a cap points anywhere (|y||a| = 2), carries the antipodal pair +-y, and the scaled owner sqrt(3)/2 u deletes exactly u, so it is +1 each.  Its direction must clear the twelve first-layer directions, and the cuboctahedron covers at 45 degrees where the hexagon covers at 30, so the bar is <Y,u> <= 32 against 24 -- 3009 admissible owners against 1188, and 284 heads on the three square-face lines against 324 on the three vertex lines of the hexagon.  That layer is a maximum 3-COLOURABLE induced subgraph -- one condition on a line, none across lines.  In dimension 27 it now carries 310 heads (105 + 104 + 101) over 3110 admissible owners.  Beware the ceiling that was once recorded for it: three times a REALISED single-line count is not an upper bound at all, and 299 exceeds both figures (285, 297) that were derived that way',
        'dim28-norm8-frame-layer': 'a deletion-free layer at height sqrt2 on a NORM-8 head: the 24 '
                                   'vectors 8e_i are a Leech frame, each carries the eight '
                                   'directions +-e_k of R^4, and both signs give 48 x 8 = 384 '
                                   'points; a norm-8 head at this height clears the cap threshold '
                                   'where a norm-6 head does not, and the 8 classes are chosen so '
                                   'that every owner meets every head at |<u,v>| <= 2.  The axis '
                                   'drops from 24 to the 16 half-vectors, so the layer nets +376',
        'dim29-30-frame-layer': 'the dimension-28 norm-8 FRAME layer at height sqrt2, carried to '
                                'R^{24+k}: all 48 vectors of a Leech frame on the whole '
                                'cross-polytope of R^k, 96k points, deleting no equator point.  It '
                                'needs every owner to be TYPE B for the frame, and in the '
                                'coordinates where the frame is 8e_i the type-B lines are exactly '
                                'the 48576 octad vectors of the Golay code, which the whole '
                                'monomial group 2^12:M24 permutes -- so every monomial image of a '
                                'class is again a clean class, and what is left is a packing.  Both '
                                'families are EXACT -- 14 x 248 owner lines in dimension 29 and '
                                '24 x 248 in dimension 30, the second by freezing a core of 12 '
                                'disjoint classes, pooling the images disjoint from all of it, and '
                                'solving max-clique on that pool.  The axis is 32 of 40 in '
                                'dimension 29 and, after a free rotation of the E6 it is a copy of, '
                                '68 of 72 in dimension 30 where the published axis kept 48; both '
                                'are MAXIMAL exhaustively -- the admissible set is a polytope with '
                                'the origin interior, so max |a| sits at a VERTEX, and every vertex '
                                'is below 1 (ceilings.py)',
        'dim31-frame-layer': 'the norm-8 FRAME layer at height sqrt2 in dimension 31: all 48 vectors '
                             'of a Leech frame on the whole cross-polytope of R^7, 672 points, deleting '
                             'no equator point.  It needs 42 pairwise disjoint type-B classes carrying at '
                             'least 10 252 of the 10 416 lines that 42 full classes would give, which is '
                             'what the earlier sign-word descent of this project, at 10 183, could not '
                             'reach; this one carries 10 328.  A family of 42 is a clique in a graph of density p on the ~1e12 '
                             'monomial images and a sampled search reaches k = 1 + 12 ln10 / ln(1/p), so 42 '
                             'needs p >= 0.5097 where a uniform scan gives 0.4319; since p is set by the '
                             'octad-support overlap, candidates are screened on the FREE SLOTS their octads '
                             'still have and on a convex penalty in the octad loads (packgpu/deep31.py).  The axis is E7 rotated by 45, 45 and 90 '
                             'degrees in the coordinate planes (0,3), (2,4), (5,6), which keeps 118 of '
                             '126 against the 110 the published axis kept, and those 118 are MAXIMAL '
                             'exhaustively: the admissible set is a polytope with the origin interior, '
                             'so max |a| sits at a VERTEX, and all 1120 vertices are below 1 '
                             '(ceilings.py 31).  Supersedes the height-sqrt3 '
                             'layer, now in verifications/superseded/dim31-sqrt3-layer/',
        'dim36-37-coxeter-todd': 'independent three-point Coxeter-Todd base switches and joint equatorial refill; '
                                  'two exact coordinate proofs with fresh short-shell enumeration; '
                                  'all 37D latitude orbits retained',
        'dim88-96-z8-golay': 'published nonlinear Z8 Golay parent, exact central sections and compatible sparse layers; two independent arithmetic replays',
        'dim61-68-95-96-code-layers': 'shared parity-compatible Hamming layers, binary compression and central sections; exact code and geometry replay',
        'dim26-30-asymmetric-exchanges': 'signed-point normal-sector exchanges without antipodal constraints; full independent exact all-pairs replay',
        'dim28-takhanov-root-exchange': 'E8 contact cycles and auxiliary-frame exchange over the pinned Takhanov witness; complete exact geometry',
        'dim26-ambient-guard-rebuild': '111-for-113 ambient chamber and Leech-guard replacement; full exact geometry',
        'dim26-section-rational-kernel': '27D section with fixed Leech-based exterior and a new 340-point rational kernel; exact replay',
        'dim33-joint-signed-refill': 'joint repacking of individual signed octads, stars and roots',
        'dim33-octad-switches': 'two full-octad swaps and two signed-star families',
        'dim34-octad-switches': 'coordinated octad switches and root-star exchanges; two exact proofs',
        'dim35-octad-switches': 'octad switches and a signed-star exchange',
        'dim35-shared-root-heads': 'shared signed-root deletion ledger and exact coordinate replay',
        'dim29-even-grid-exchange': '14-for-11 projected-grid exchange with exact integer and full-pair replay',
        'dim29-takhanov-auxiliary-exchange': 'E8 midpoint and auxiliary exchange over Takhanov; complete exact geometry',
        'dim30-row-midpoint-packing': 'packing of lifted Leech contact midpoints with complete exact geometry',
        'dim30-reflected-certificate-unions': 'four reflected certificate unions and four auxiliary points with complete exact geometry',
        'dim30-contact-sum-exchanges': 'contact-sum continuation with shared deletion pricing and complete exact geometry',
        'dim28-31-quaternary-frames': 'quaternary frames with reconstruction and exact all-pairs geometry',
        'dim29-30-frame-exchanges': 'frame exchanges with complete exact pair geometry and reversible integer steps',
        'dim31-mixed-heads': 'mixed heads and joint exchanges with full exact pair geometry',
        'dim29-31-antipodal-recombination': 'signed tail recombinations and antipodal matching; full exact pair geometry',
        'dim30-31-midpoint-exchanges': 'joint row-midpoint, fibre, auxiliary and Leech-root exchanges; complete exact geometry',
        'dim30-certificate-unions': 'exact unions with retained Barnes-Wall and joint-refill certificates; complete final geometry and independent integer exchange',
        'dim26-27-radical-orbits': '26D radical-orbit and 27D E8 head-frame exchanges over PackingStar; complete exact final geometry and independent integer exchanges',
        'dim27-quadratic-normal-module': '384-point quadratic E8/cuboctahedral module replacing a 370-point normal sector; complete independent exact all-pairs verification',
        'dim28-29-november-sextets': 'corrected sextet unions over the November 11 PackingStar files; complete exact geometry and independent direct-int64 changed-pair replay',
        'dim30-bw14-module': 'oriented Barnes-Wall 14-dimensional module; 932-for-960 exchange over the November 11 PackingStar source; complete exact geometry and independent integer reconstruction',
        'dim30-leech-sloane-section': '1356-point Leech-Sloane section with partial fibers; 1056 insertions and 964 deletions; complete exact geometry and independent integer reconstruction',
        'dim61-62-66-affine-reconstruction': 'affine sign-subcode extension, exact changed geometry and independent sign-pair replay',
        'dim63-65-affine-reconstruction': 'affine sign-subcode extension with explicit relabeled octad section and exact sign enumeration',
        'dim29-30-native-partial-design': 'native partial transversal designs without complete-parent extendibility; exact module, source exchange and full final geometry',
        'dim31-annealed-design': 'exact E8 orientation search with full exterior deletion pricing; 2218 insertions and 2052 deletions; full exact final geometry',
        'dim31-joint-design': 'joint exact-cover design and exterior deletion optimization; 1004 insertions and 1003 deletions; full exact geometry and independent integer exchange',
        'dim31-leech-sloane-module': '2559-point subset of an oriented 2564-point Leech-Sloane module; 2219 insertions and 2078 deletions; complete exact geometry and independent integer reconstruction',
        'dim31-latitude-contact-exchange': 'whole-latitude negative-contact closure and an orthogonal four-for-eight exchange; two complete exact pair enumerations, including direct integer arithmetic without antipodal compression',
        'dim27-31-algebraic-completion': 'partial signed-orbit selection with shared deletions in 27D and an eight-point orthogonal sign cube in 31D; full exact geometry and independent direct-integer changed pairs',
        'dim27-31-joint-refills': 'joint core/auxiliary refills, reflected unions and corrected sextet symmetries over the October 28 PackingStar files; complete exact geometry and direct-int64 insertion checks',
        'dim31-normal-module-exchange': 'signed simplex module exchanged into PackingStar coordinates by exact bipartite matching; complete independent all-pairs verification',
        'dim26-31-residual-completions': 'shared midpoint replacements, axiswise residual heads and exact exceptional pure tails; independent full-coordinate proof',
        'dim26-27-midpoint-replacements': 'shared midpoint replacements on orthogonal tail directions; exact Leech membership, midpoint identities and all inserted-pair products',
        'dim29-30-midpoint-replacements': 'shared Leech midpoint replacements with D5/D6 inserted tails and pure D5/E6 roots; exact coordinate replay',
        'dim32-35-signed-layers': 'signed octad layers, rational 34D heavy-head rotation and shared root-star deletions; two independent exact proofs',
        'dim25-critical-cluster': 'critical-cluster replacement with 926 Leech circles and 247 rational points; rational conic contact preservation and complete independent exact proof',
        'dim25-point-split': 'one-for-two general-point splitting with collective motion of 971 Leech circles and 103 rational points; complete independent exact proof',
        'dim25-collective-deformation': 'collective rational deformation of 971 Leech circles and 102 moved points; exact biquadratic comparisons',
        'dim31-dual-centres': 'shared midpoint replacements and dual E7 centres; exact coordinate replay',
        'dim36-ct-nonlocal': 'Nonlocal Coxeter–Todd phase rebuild; two exact integer replays',
        'dim36-ct-double-trine': 'Two full Coxeter–Todd trine fibres',
        'dim36-ct-triangle-refill': 'Coxeter–Todd triangle switches and phase refill with an explicit changed-point audit',
        'dim37-qr-flat-repack': 'QR 12-flat phase repacking',
        'dim37-qr-radical-families': 'QR compression and radical support packing; exact changed-pair proof',
        'dim37-qr-shared-stars': 'QR compression and shared signed-root cuts; exact sparse geometry',
        'dim38-qr-octad-switches': 'Unchanged QR fibres, ten octad switches and a verified signed star/root trade',
        'dim38-qr-star-trades': 'QR offsets and signed star trades; exact affected-pair proof',
        'dim38-qr-free-offsets': 'New QR offsets after compression; signed octads and roots retained',
        'dim37-38-qr-merge': 'QR coordinate compression with signed octads and roots; two exact layer proofs',
        'dim38-triangle-hamming': 'Parity-split triangular Hamming latitudes; two exact changed-pair proofs',
        'dim38-joint-latitudes': 'Orthogonal Hamming latitude replacement; two exact proofs with inherited Golay/Leech minimum-norm premise',
        'dim39-deformed-orbits': '32-element nonbinary sign orbits with actual support/parity bounds; two independent complete exact orbit proofs',
        'dim39-qr-three-coordinate-heads': '84 QR quotient fibres with rational three-coordinate heads and exact sparse pruning',
        'dim39-qr-pentapolar': 'QR quotient fibres at five rational heads with exact sparse pruning',
        'dim40-affine-shells': 'affine lattice shells and eight minimum-shell vectors, verified by exact integer products',
        'dim40-affine-centre-refill': 'alternate affine centre and thirteen individual short-shell points',
        'dim36-e8-line-exchange': 'Individual E8 lines and twelve D4 tails',
        'dim37-orthogonal-tails': 'Seventeen tail lines and projective octads',
        'dim38-39-linked-qr48': 'Centered QR48 layers with a double circulant in 39D',
        'dim37-two-octad-extension': 'Exchange 57 octads for 59 and reselect the stars',
        'dim38-39-dodecad': 'QR48 shortened at a dodecad with square and octahedral heads',
        'dim38-projected-line': 'A 17-coordinate projection and 1,024 signs on a projective line',
        'dim38-five-sign-cosets': 'Five cosets of 128 signs on a projective line',
        'dim38-40-projective-sign-layers': 'Extra sign classes on the two projective lines',
        'dim25-orbit-replacement': 'Orbit replacement on the Leech shell',
        'dim29-sign-orbits': 'Sign orbits in a 13-dimensional section',
        'dim30-antipodal-exchange': 'Joint block exchanges and antipodal completion of seven four-cycles',
        'dim31-35-e8-signed-cycles': 'Separate sign choices for four factors and for the two endpoints of each cycle edge',
        'dim34-35-e8-tail-exchange': 'Longer tails on one line in 34D and six lines rebuilt from a planar section in 35D',
        'dim33-35-e8-joint-exchanges': 'Joint exchanges of four-root words, tail triples and triangle edges on four E8 blocks',
        'dim33-35-e8-flexible-triangles': 'Movable equal roots, partial triangles and full four-root lists on four E8 blocks',
        'dim33-35-e8-partial-triangles': 'Partial triangles on four E8 blocks and three-root products on tail lines',
        'dim32-e8-trimmed-triangle': '531 extra four-root words and one trimmed triangle',
        'dim36-e8-reoriented-triangles': 'Reoriented triangles on four E8 blocks and twelve D4 lines',
        'dim31-35-e8-exchanges': 'Exchanges of E8 root products and independent line matchings',
        'dim31-sevenfold-rematching': 'Order-seven orbits and independent matchings on heavy lines',
        'dim31-e7-line-matchings': 'Independent matchings on heavy lines in three E8 blocks and an E7 section',
        'dim31-e7-hexagons': 'Cycle matchings in three E8 blocks and an E7 section',
        'dim31-three-octads': 'Midpoint groups on three active octads',
        'dim32-e8-split-triangles': 'Split triangles on heavy antipodal pairs in four E8 blocks',
        'dim32-e8-alternating-forms': 'Two alternating forms and position-dependent triangles on four E8 blocks',
        'dim33-35-e8-packets': 'Three-root packets on four E8 blocks',
        'dim32-34-e8-tournaments': 'Tournaments on four E8 blocks and orthogonal extensions',
        'dim32-34-four-e8-blocks': 'Four E8 blocks and antipodal extensions',
        'dim35-reciprocal-star-exchange': 'Joint octad exchange and 51 reciprocal star pairs',
        'dim38-40-two-projective-lines': 'Seven orbits on two projective lines and binary sign layers',
        'dim34-38-signed-support-extensions': 'Projective extensions, half octads and reciprocal stars',
        'dim25-31-leech-recombinations': 'Leech shell deformations and signed exchanges',
        'dim32-antipodal-orbits': 'Antipodal octad orbits',
        'dim39-40-five-block-orbits': 'Five-block orbits and stars',
        'dim39-signed-octad-exchanges': 'Order-three symmetry and signed octad exchanges',
        'dim35-37-octad-rebuild': 'Rebuilt octads, signed families and reciprocal stars',
        'dim33-38-joint-sign-exchanges': 'Joint changes to signed octads, stars and roots',
        'dim42-eighteen-families': 'Joint fit of 18 short-body families in the P48q section',
        'dim41-42-neighbor-exchanges': 'Joint exchange of short bodies and their neighbors on an affine section',
        'dim45-eleven-lines': 'Eleven orthogonal lines and a joint refit of nine groups',
        'dim45-nine-movable-groups': 'Joint fit of nine groups with 3,483 new points and no deletions',
        'dim41-short-body-exchange': 'Joint fit of 27 short bodies and 72 neighbors with the polar exchange',
        'dim43-coupled-displacements': 'Ten new families and 104 individual points with 344,529 coupled displacements',
        'dim43-45-rebuilt-sections': 'New sections with 438 affine families in 43D and 16 groups in 45D',
        'dim45-three-new-shells': 'Three extra shells in a P48m section',
        'dim43-45-wider-exchanges': 'Local exchanges and a larger rotation',
        'dim41-45-coupled-exchanges': 'Coupled exchanges in affine and D4 sections',
        'dim41-45-tilted-exchanges': 'Local exchanges and a relative rotation of projected families',
        'dim44-d4-section': 'scaled D4 section with exact projected shell populations and class distances',
        'dim45-p48m-d4-heads': 'P48m projected shell populations and rational heads',
        'dim45-p48m-partial-section': 'P48m section with 33 individually tilted directions',
        'dim45-p48n-d4-heads': 'P48n projected shell populations and rational heads',
        'dim41-43-affine-sections': 'affine body shells with rational heads and fresh counts for every family',
        'dim40-p48q-affine-refill': 'P48q affine core and joint short-layer exchange',
        'dim38-latitude-extension': '24 additional latitude points and an exact rational axis rotation over the Leech caps and Lin equator',
        'dim39-root-replacements': 'four neutral support substitutions and 64-for-56 root replacements over the ERS layers',
        'dim28-joint-leech-layers': 'joint selection of even Leech heads and auxiliary layers over Li\'s odd blocks; exact arithmetic replay',
        'dim64-65-signed-parity': '1,835 added Hamming sign blocks with reusable parity-check spaces; 65D caps replace 68,224 BCH and affine-line owners',
        'dim73-88-gamma72-cosets': 'Gamma72 nearest cosets, explicit norm-ten 73D additions and exact mixed/signed-tail weighted-priority existence bounds in 77-87D',
        'dim38-leech-large-codimension': 'the Leech cap construction at codimension 14',
        'dim39-ers-constant-weight': 'Edel-Rains-Sloane with the 2026 constant-weight codes',
        'dim41-46-p48-heads': 'independently normalized P48n body families with rational '
                            'heads, partial-family 43D points and coordinated 45D motion; '
                            'angles and exact ranks replay using inherited body populations',
        'dim49-63-p48-caps': 'the cap construction over P_48, with explicit classes',
        'dim49-60-p48-pointwise-refill': 'pointwise P48 refill with ownership rerouting; two exact head proofs, exact tails and poles, complete-coordinate disjointness',
        'dim49-joint-signed-exchange': 'joint signed P48 exchange with exact full final-class check',
        'dim50-59-p48-joint-transport': 'transported signed P48 trades with exact pair and ownership checks',
        'dim50-60-p48-global-owner-refill': 'global P48 owner exchanges and exact tetrahedral tail geometry',
        'dim60-p48-n12-blockers': 'matched norm-12 layer with exact shared-blocker accounting',
        'dim60-p48-frame48-tail': 'Common-class 48-frame and signed tail',
        'dim62-67-rm2-cubic-cosets': 'Eighty cubic cosets with exact sparse transfer',
        'dim62-67-rm2-selfsparse': 'Dense code and its sparse shells',
        'dim59-p48-frame-cube': 'Weighted Pless cube',
        'dim59-p48-pure94': 'Antipodal pure-tail refill',
        'dim59-p48-signed101': 'Signed pure-tail trade',
        'dim63-66-internal-tags-bch': 'Internal tags and BCH polar cells',
        'dim65-68-complete-hyperplane-atlas': 'All 126 affine hyperplanes with 24-cell heads',
        'dim36-ct-pocket-trade': 'Coxeter–Todd pocket trades',
        'dim65-optimal-quadruple-layer': 'Optimal quadruple layer (existence proof)',
        'dim80-gamma72-partial-fibres': 'Clipped Γ72–E8 fibres',
        'dim81-82-gamma72-clipped-sidecars': 'Clipped Γ72–E8 fibres with orthogonal sidecars',
        'dim82-84-gamma72-full-sidecar': 'Full D4 sidecar on clipped Γ72–E8 fibres',
        'dim36-ct-joint-relocation': 'Joint Coxeter–Todd trine relocation',
        'dim36-ct-multicell-fibres': 'Coxeter–Todd multicell fibre reassignment',
        'dim36-ct-whole-cell-response': 'Coxeter–Todd whole-cell reallocation',
        'dim62-single-mark-square': 'Single-mark signed shells',
        'dim81-85-gamma72-apn-multipartite': 'APN-coloured multipartite Γ72–D fibres',
        'dim62-63-guarded-rephase': 'Simultaneous support rephasing',
        'dim77-80-gamma72-apn-coupled-tails': 'Complete Γ72 tails and coupled contacts',
        'dim81-85-gamma72-apn-complete-dm': 'Complete D-type Γ72 fibres',
        'dim81-84-antipodal-tail-codes': 'Antipodal support codes as Γ72 tails',
        'dim84-85-gamma72-norm4-tail-weave': 'Signed packets and additional norm-four tails',
        'dim93-anisotropic-three-row-transfer': 'Anisotropic three-row transfer',
        'dim93-z8-long-radius-shell': 'Long-radius heads with exact Z8 coset shells',
        'dim84-85-all-profiles-append': 'Shared phases and horizontal triple components',
        'dim60-61-rm80-guard-transfer': 'Transferred Reed–Muller sign banks',
        'dim60-d4-affine-cube-fold': 'Affine-cube fold into D4 heads and guarded sparse sign banks',
        'dim60-61-dg-spike-banks': 'Delsarte–Goethals spikes on transferred banks',
        'dim85-gamma72-signed-apron': 'Independent signed Γ72 norm-4+8 packets',
        'dim85-gamma72-ze99-tail': 'Zinoviev–Ericson tail with all profiles',
        'dim64-65-dg-split-amplitudes': 'Split-amplitude Delsarte–Goethals donors',
        'dim65-68-dg-retained-atlas': 'Split-amplitude donors with retained hyperplanes',
        'dim82-83-gamma72-antipodal-tails': 'Complete antipodal 510- and 604-point tails',
        'dim82-83-gamma72-signed-apron': 'Larger signed norm-4+8 packets',
        'dim82-83-gamma72-signed-packets': 'Independent signed Γ72 packets',
        'dim65-pair-triple-rails': 'Paired-body Delsarte–Goethals donors with opposite tail signs',
        'dim65-68-dg-diagonal-triples': 'Three-site donors with a 46-hyperplane atlas',
        'dim68-outer-signed-banks': 'Outer sparse banks and pointwise refill',
        'dim67-68-expanded-hyperplane-palette': 'Expanded hyperplane palettes and sparse sign recovery',
        'dim36-ct-rotation-exchange': 'Coxeter–Todd block rotation and exact exchange',
        'dim38-joint-sparse-continuation': 'Coupled octad–star continuation',
        'dim66-68-dg-rephased-banks': 'Rephased sparse banks and off-axis DG donors',
        'dim66-68-dg-d4-tail-donors': 'Delsarte–Goethals donors on D4 tail roots',
        'dim65-dg-three-site-donors': 'Three-site Delsarte–Goethals donors (partly theorem-dependent)',
        'dim86-90-qr-pless-phase7906': 'Larger ternary QR–Pless phases',
        'dim62-dg-three-prefixes': 'Three Delsarte–Goethals spike prefixes',
        'dim62-63-dg-spike-banks': 'Delsarte–Goethals spike banks',
        'dim63-doubled-spike-quotient': 'Doubled spike quotient',
        'dim62-two-mark-diagonals': 'Orthogonal two-mark heads',
        'dim85-shared-phase-refill': 'Shared-phase Γ72 contact refill',
        'dim60-61-rm80-puncture': 'Punctured Reed–Muller signs, unequal heads and shared parity checks',
        'dim36-ct-neutral-reheat': 'Coxeter–Todd cell perturbations and recovery',
        'dim82-85-bw16-tail-sections': 'Barnes–Wall-type equality-section tails',
        'dim77-84-gamma72-extra-triples': 'Extra signed Γ72 triples on nearby tails',
        'dim77-85-gamma72-rebuilt': 'Rebuilt Γ72 layers with signed distance checks',
        'dim81-85-gamma72-half-sign': 'Half-sign tails and coupled Γ72 profiles',
        'dim81-85-gamma72-norm4-layer': 'Complete D-type fibres and B-only tail shells',
        'dim77-79-gamma72-clipped-fibres': 'Clipped Γ72–D5, E6, E7 fibres',
        'dim65-66-grouped-four-site-designs': 'Grouped four-site designs',
        'dim66-68-nested-affine-face-trades': 'Nested affine face trades',
        'dim77-79-gamma72-seven-charts': 'Seven-chart Γ72 tail fibres',
        'dim63-68-affine-hyperplane-heads': 'Affine hyperplanes with 24-cell heads',
        'dim77-84-gamma72-half-root-rephased': 'Rephased half-root shell and exact appends',
        'dim79-84-gamma72-half-root-appends': 'Half-root shell extensions',
        'dim63-67-signed-overlap': 'Support-specific Hamming sign codes',
        'dim66-67-rm2-axial-weight12': 'Axial weight-12 additions',
        'dim65-rm2-polar-lift': 'Alternating-checksum polar shelves',
        'dim54-60-p48-tail-antipodes': 'complementary tail directions above signed P48 with exact ownership and angles',
        'dim49-60-p48-signed-refill': 'signed P48 classes with individual ownership; complete finite class, isometry, tail and pole verification',
        'dim54-59-p48-coverage': 'joint maximum-coverage selections of existing P48 class images; exact tails, isometries and full-coordinate ownership replay',
        'dim60-antipodal840-lift': '840 antipodal quaternionic directions, 420 disjoint P48 classes and 841 independent poles; exact finite replay',
        'dim62-63-ers-chain': 'the Edel-Rains-Sloane chain (n, 15, 2), levels 1-2 built here',
        'dim68-69-gamma72-cross-sections': 'Weyl-averaged six-slice 68D and ten-slice 69D Gamma72 unions; exact integral orientations, averaged moment duals and geometry',
        'dim69-gamma72-head-compression': 'ten Gamma72 slices compressed to one reconstructed coordinate; two independent exact population and geometry proofs',
        'dim68-69-gamma72-extended-moments': 'actual D7 normals, nested D4 orientation averaging and stronger exact moment duals; two independent complete profile and geometry proofs, including two 69D poles',
        'dim36-37-ct-cell-rebuild': 'Coxeter–Todd cell-layer rebuild; two exact coset geometry proofs',
        'dim36-37-orbit-exchange': 'compatible Coxeter-Todd orbit exchange; fresh exact source and replacement geometry, retaining all latitude body orbits',
        'dim61-67-compatible-sign-families': 'larger compatible support and sign families in shortened, compressed and extended binary-code layers; fresh exact finite replay',
        'dim70-71-gamma72-cross-sections': 'central Gamma72 sections and a three-slice 70D affine union with an independent exact dual proof',
        'dim73-95-gamma72-caps': 'the cap construction over Gamma_72, with zero-sum triples',
        'dim96-ers-takeover': 'the Edel-Rains-Sloane chain (96, 24, 6, 1)',
    }
    # Every package but one lives under improved/.  dim96-ers-takeover is under closed/,
    # because it was written to close dimension 96 against the cap construction -- which it
    # still does; the claim it carries is Edel-Rains-Sloane's, not this paper's.
    PKGTREE = {'dim96-ers-takeover': 'closed'}
    out = []
    out.append("# Results")
    out.append("")
    out.append('> **77–85D correction, 29 December 2026.** [The original lifts](research/gamma72-distance-20261229/) contained pairs at 5/8. [Extra signed Γ72 triples](verifications/improved/dim77-84-gamma72-extra-triples/) in 77–84D and the [first correction](verifications/improved/dim77-85-gamma72-rebuilt/) in 85D now exceed all nine withdrawn figures. **85D reaches 6,300,121,943**.')
    out.append("")
    out.append('30 December 2026 — [Eleven orthogonal lines in 45D](verifications/improved/dim45-eleven-lines/) give **7,672,868 points**. Refitting 969,003 directions adds 22 points to the nine-group construction, improving [Yingying Yu’s LoopOPT result](https://github.com/YUYING07/LoopOPT/releases/tag/kissing-45d-7672849) by **19**.')
    out.append('')
    out.append('30 December 2026 — [Exchanging root products on individual E8 lines](verifications/improved/dim36-e8-line-exchange/) raises **36D to 547,720** (+304). With 157,048 specified points fixed, this attains the maximum for four doubled E8 blocks and an arbitrary real four-dimensional tail.')
    out.append('')
    out.append('30 December 2026 — [Seventeen tail lines](verifications/improved/dim37-orthogonal-tails/) raise **37D to 602,192** (+836). The new frame supports 34 groups of 4,096 points. A separate [conditional bound](verifications/improved/dim37-orthogonal-tails/BOUND.md) permits simultaneous changes to 271,568 points.')
    out.append('')
    out.append('30 December 2026 — [Centering the QR48 heads](verifications/improved/dim38-39-linked-qr48/) preserves **775,548 in 38D**. A double circulant raises **39D to 1,017,236** (+1,024). Each added point touches 552 dense points.')
    out.append('')
    out.append('30 December 2026 — [Binary support and sign exchanges](verifications/improved/dim59-68-sign-exchanges/) raise all ten bounds in **59–68D**. The largest relative gain is **7.238% in 63D**, reaching **256,280,626**. The new 68D construction has **523,992,248** points.')
    out.append('')
    out.append('30 December 2026 — [Ternary phases from Meadows codes](verifications/improved/dim86-90-ternary-phases/) improve **86–88D and 90D**. With 10,206 phases on each of 130,944 supports, **90D** reaches **22,257,594,908** after rechecking the smaller layers.')
    out.append('')
    out.append('30 December 2026 — [All 72 E6 heads](verifications/improved/dim94-e6-transversal/) fit in **94D**. Four additional fibres give **4,294,967,296** more points, bringing the lower bound to **78,452,051,192**.')
    out.append('')
    out.append('29 December 2026 — [Binary projections and affine sign codes](verifications/improved/dim59-68-binary-projections/) improve **59–68D**. In 59D a 23-label projection replaces the P48p lift and gives **57,519,558** points. In 62D the gain is **6,688,680**, reaching **180,421,948**.')
    out.append('')
    out.append('29 December 2026 — [Parity checks for the signed dodecacode](verifications/improved/dim94-96-dodecacode-parity/) improve **94–96D**. An inner code of 1,052,672 points adds **4,165,632** in both 94D and 95D and **11,354,112** in 96D.')
    out.append('')
    out.append('29 December 2026 — [Punctured axes and Julin sign projections](verifications/improved/dim89-93-julin-projections/) add **1,111,040** points in each of **89D and 91–93D** on the same 993 Golay patterns.')
    out.append('')
    out.append('29 December 2026 — [A class of 16,505 signed P48p heads](verifications/improved/dim49-59-p48-shell/) and new assignments improve all eleven bounds in 49–59D. The largest gains are **+1,864 in 58D** and **+2,503 in 59D**, giving **56,562,233** and **57,314,009** respectively.')
    out.append("")
    out.append('29 December 2026 — [Shortening QR48 on a dodecad](verifications/improved/dim38-39-dodecad/) gives **775,548 in 38D** and **1,016,212 in 39D**. A square and an octahedron carry 40 and 56 translates of a 36-bit code with 8,192 words. Each bound rises by **64,512 points**.')
    out.append("")
    out.append('29 December 2026 — [A second fit of the 18 short-body families](verifications/improved/dim42-eighteen-families/) raises **42D to 1,994,419** (+37). The exact CPU checks for both 41D and 42D now use AVX2 when available.')
    out.append('')
    out.append('29 December 2026 — [A wider exchange in the projected P48q section](verifications/improved/dim41-42-neighbor-exchanges/) raises **41D to 1,460,172** (+12). The fit now moves 2,923 neighbors across three body radii.')
    out.append('')
    out.append('29 December 2026 — [Choosing root signs separately](verifications/improved/dim31-35-e8-signed-cycles/) raises the bounds to **277,618 in 31D**, **457,348 in 34D** and **486,996 in 35D**. These exceed the [LoopOPT table](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) by **12**, **814** and **4,792** points.')
    out.append("")
    out.append('29 December 2026 — [A new layer in 34D and a rebuilt 35D code](verifications/improved/dim34-35-e8-tail-exchange/) raise the lower bounds to **457,340** and **486,980**. These exceed [Yu’s LoopOPT counts](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) by **806** and **4,776** points.')
    out.append("")
    out.append('29 December 2026 — [Joint exchanges on four E8 blocks](verifications/improved/dim33-35-e8-joint-exchanges/) raise the bounds to **442,810 in 33D**, **457,070 in 34D** and **486,836 in 35D**. The gains over [the updated LoopOPT archive](https://github.com/YUYING07/LoopOPT/blob/2b988c1d7127a49767b2a64466d7b45f3e04d2b1/assets/kissing-numbers/comparison.md) are **280, 536 and 4,632** points.')
    out.append("")
    out.append('29 December 2026 — [Moving equal roots on four E8 blocks](verifications/improved/dim33-35-e8-flexible-triangles/) raises the bounds to **442,754 in 33D**, **457,038 in 34D** and **486,564 in 35D**. The gains over [Yu’s updated LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md) are **224, 504 and 4,424** points.')
    out.append("")
    out.append('29 December 2026 — [Partial triangles on four E8 blocks](verifications/improved/dim33-35-e8-partial-triangles/) give **442,594 in 33D**, **456,590 in 34D** and **482,228 in 35D**, improving [Yu’s updated LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/8ef4d20c1408b97438bc57200bfe24f7c7425047/assets/kissing-numbers/comparison.md) by **64, 56 and 88** points.')
    out.append("")
    out.append('29 December 2026 — [Trimming one triangle on a single heavy line](verifications/improved/dim32-e8-trimmed-triangle/) raises **32D to 431,848**, eight above [Yu’s LoopOPT result](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md). The four-root layer gains 16 points and the triangle layer loses eight.')
    out.append("")
    out.append('29 December 2026 — [A joint rotation of 19 new rays and the outer families](verifications/improved/dim43-45-wider-exchanges/#44d) raises **44D to 4,940,980** (+2). An optional integer GPU filter accelerates the exact pair checks.')
    out.append('')
    out.append('29 December 2026 — [Reoriented triangles on four E8 blocks](verifications/improved/dim36-e8-reoriented-triangles/) raise **36D to 547,416** (+9,280). Trimming four triangle products admits 16 more words, giving 7,584 three-root products on twelve lines. The coordinate check covers all 149,831,864,820 pairs.')
    out.append('')
    out.append('29 December 2026 — [Exchanges of E8 root products](verifications/improved/dim31-35-e8-exchanges/) give **277,606 in 31D**, **442,386 in 33D**, **456,470 in 34D** and **482,028 in 35D**, beating [Yu’s LoopOPT bounds](https://github.com/YUYING07/LoopOPT/blob/main/assets/kissing-numbers/comparison.md) by **8, 16, 16 and 32** points. A noncongruent **32D** code matches Yu’s **431,840**.')
    out.append("")
    out.append('28 December 2026 — [Orbit replacement on the Leech shell](verifications/improved/dim25-orbit-replacement/) raises **25D to 197,601** (+1 over Ma). Replacing 55 of 66 split sites gives 11 triangles and 11 paths. Two exact checks of all 19,522,978,800 pairs count 435,574,658 contacts at 60 degrees.')
    out.append("")
    out.append('28 December 2026 — [Sign orbits in a 13-dimensional section](verifications/improved/dim29-sign-orbits/) raise **29D to 232,936** (+4). Replacing 436 points by 440 gives an antipodal configuration. A separate indexed family has at least $2^{411}$ pairwise noncongruent configurations of this size.')
    out.append("")
    out.append('28 December 2026 — [Order-seven orbits and independent matchings](verifications/improved/dim31-sevenfold-rematching/) give **277,590 in 31D** (+512). [An antipodal exchange](verifications/improved/dim30-antipodal-exchange/) gives **249,860 in 30D** (+4). Both coordinate checks cover every pair. [Independent exchanges in 29D](research/29-independent-switches-20261228/) give at least $2^{321}$ pairwise noncongruent configurations of **232,932** points.')
    out.append("")
    out.append('27 December 2026 — [Independent matchings on heavy lines](verifications/improved/dim31-e7-line-matchings/) give **277,078 points in 31D**, up **1,352** from 275,726. Each heavy line can keep its own compatible edges. The coordinate check covers all 38,385,970,503 pairs, and the shell test rules out further single insertions.')
    out.append("")
    out.append('27 December 2026 — [Cycle matchings in 31D](verifications/improved/dim31-e7-hexagons/) give **275,726 points**, up **19,210** from 256,516. Trading 64 points for 80 raises the first E7 section result of 275,710 by 16. The coordinate check covers all 38,012,275,675 pairs. No further point from this lattice shell fits.')
    out.append("")
    out.append('27 December 2026 — [Split triangles on four E8 blocks](verifications/improved/dim32-e8-split-triangles/) raise 32D by 976 to **431,824**. Choosing orientations separately on the eight antipodal pairs of a heavy label admits 529 extra four-root words. Both orientations are necessary in 256 comparisons. A direct integer check covers all 93,235,767,576 pairs.')
    out.append("")
    out.append('27 December 2026 — [Two alternating forms on four E8 blocks](verifications/improved/dim32-e8-alternating-forms/) raise 32D by 2,368 to **430,848**. The two forms generate 2,880 four-root words. Allowing a different triangle orientation at each heavy position makes room for 468 more words. A direct integer check covers all 92,814,784,128 pairs.')
    out.append("")
    out.append('27 December 2026 — [Three active octads in 31D](verifications/improved/dim31-three-octads/) give **256,516 points**, a gain of **1,364** over the previous 255,152. All three octads contribute groups of midpoint replacements. Python and C++ independently check all 32,900,100,870 pairs.')
    out.append("")
    out.append('27 December 2026 — [Three-root packets on four E8 blocks](verifications/improved/dim33-35-e8-packets/) give **439,490 in 33D**, **455,110 in 34D** and **481,100 in 35D**, gains of **8,960**, **22,274** and **24,628**. Each packet contributes 128 points. An independent coordinate check covers all 315,866,203,250 pairs across the three configurations.')
    out.append("")
    out.append('27 December 2026 — [Tournaments on four E8 blocks](verifications/improved/dim32-34-e8-tournaments/) raise 32D by 7,936 to **428,480**. The 1,600 representatives determine both the four-root words and the triangle orientations. A separate check shows that the 32D set admits no further point from its lattice shell. Orthogonal extensions give **430,530 in 33D** and **432,836 in 34D**.')
    out.append("")
    out.append('27 December 2026 — [A 37D exchange](verifications/improved/dim37-two-octad-extension/) replaces 57 octads by 59 and selects new stars. Two additional octads gain 256 points and two fewer reciprocal pairs cost eight. The result is **601,356 points**, up 248.')
    out.append("")
    out.append('27 December 2026 — [A class of 16,500 signed P48p heads](verifications/improved/dim49-59-p48-exchanges/) and exchanges between tail lines improve all eleven bounds in 49–59D. In 56D we reach **54,382,653**, up **20,626** from [Joshua Smandych’s PR #6](https://github.com/alexlegeartis/KissingNumbers/pull/6). In 59D we reach **57,311,506**, up **135,388** from the previous repository result.')
    out.append("")
    out.append('27 December 2026 — [A 17-coordinate projection](verifications/improved/dim38-projected-line/) raises the 38D lower bound to **711,036**, up **384**. New square offsets and four parity equations allow 1,024 sign vectors on one projective line. The coordinate check covers all 252,785,741,130 pairs.')
    out.append("")
    out.append('27 December 2026 — [Five sign cosets](verifications/improved/dim38-five-sign-cosets/) raise the 38D lower bound to **710,652**. Puncturing a binary code of distance six gives 640 sign rows on a projective line, up from 512. A separate coordinate check covers all 252,512,777,226 pairs.')
    out.append("")
    out.append('27 December 2026 — [Sign layers on projective lines](verifications/improved/dim38-40-projective-sign-layers/) give **710,524 in 38D**, **951,700 in 39D** and **1,355,696 in 40D**. The new points use 18 or 19 axes of a single line. Parity checks and a rational rotation allow gains of 512, 1,024 and 4,096 over the preceding constructions.')
    out.append("")
    out.append('27 December 2026 — [Four E8 blocks](verifications/improved/dim32-34-four-e8-blocks/) give **420,544 in 32D**, up **67,520** from 353,024. The full 32D section extends to **423,042 in 33D** and **426,054 in 34D**. The certificate checks every product of lift sets. An independent coordinate check covers all unordered pairs in each dimension.')
    out.append("")
    out.append('27 December 2026 — [A 35D exchange](verifications/improved/dim35-reciprocal-star-exchange/) replaces 58 full octads and raises the number of reciprocal star pairs from 50 to 51. The new bound of **456,472** adds 4 points.')
    out.append("")
    out.append('27 December 2026 — [Two projective lines](verifications/improved/dim38-40-two-projective-lines/) give **710,012 in 38D**, **950,676 in 39D** and **1,351,600 in 40D**. Seven orbits yield 5,415 octads in 40D. Shortening at one or both points at infinity gives 4,332 and 3,477 octads. The gains over the preceding repository certificates are 14,212, 64,712 and 80,960.')
    out.append("")
    out.append('26 December 2026 — [Leech shell deformations and exchanges](verifications/improved/dim25-31-leech-recombinations/) match Ma’s 25D and Takhanov’s 26–31D lower bounds. The seven configurations differ from their inputs in the number of unpaired points. The 25D construction permits **77,239 independent height choices**. The 31D construction changes **62,030 directions** and raises our previous count by **3,210** to **255,152**.')
    out.append("")
    out.append('27 December 2026 — [A new fit of 18 short-body families in 42D](verifications/improved/dim42-eighteen-families/) gives **1,994,382 points** (+1,605). We move 43,575 neighbors and replace a family of 30 points with 2,937 new directions.')
    out.append("")
    out.append('27 December 2026 — [Joint exchanges in 41D and 42D](verifications/improved/dim41-42-neighbor-exchanges/) give **1,460,160 points in 41D** (+57) and **1,992,777 in 42D** (+1,302). We insert short bodies and refit the neighboring directions together.')
    out.append("")
    out.append('27 December 2026 — [Nine movable groups in 45D](verifications/improved/dim45-nine-movable-groups/) give **7,672,846 points** (+3,483). Jointly fitting 969,003 directions accommodates three new groups of 1,161 points each without any deletions.')
    out.append("")
    out.append('27 December 2026 — [A larger exchange in 41D](verifications/improved/dim41-short-body-exchange/) gives **1,460,103 points** (+27). We fit 27 more short bodies and 72 neighbors together with the polar exchange.')
    out.append("")
    out.append('27 December 2026 — [Coupled displacements in 43D](verifications/improved/dim43-coupled-displacements/) give **2,947,230 points** (+4,017). We jointly optimize 344,529 directions and replace 1,037 old points with ten families of 495 points each and 104 individual points.')
    out.append("")
    out.append('27 December 2026 — [New sections in 43D and 45D](verifications/improved/dim43-45-rebuilt-sections/) give **2,943,213 in 43D** (+21,541) and **7,669,363 in 45D** (+484). The 43D construction has 103 families at squared body length 12. In 45D three groups of 133,272 directions move individually.')
    out.append("")
    out.append('27 December 2026 — [Three new shells in a P48m section](verifications/improved/dim45-three-new-shells/) raise the 45D lower bound from 7,656,159 to **7,668,879**. Each shell adds 4,328 points. Replacing the earlier 264 individual additions gives a net gain of 12,720.')
    out.append("")
    out.append('26 December 2026 — [Local exchanges and a larger rotation](verifications/improved/dim43-45-wider-exchanges/) give **2,921,672 in 43D**, **4,940,978 in 44D** and **7,656,159 in 45D**. The gains over the preceding constructions are 12, 9 and 16. The gains over the [26 December table](upper_bounds/cohn_20261226.json) are 45, 13 and 149.')
    out.append("")
    out.append('26 December 2026 — [Coupled exchanges in four dimensions](verifications/improved/dim41-45-coupled-exchanges/) give **1,460,076 in 41D**, **2,921,660 in 43D**, **4,940,969 in 44D** and **7,656,143 in 45D**. The gains over the [26 December table](upper_bounds/cohn_20261226.json) are 2, 33, 4 and 133. The 45D construction moves 942 shared neighbors to admit 133 points.')
    out.append("")
    out.append('26 December 2026 — [Signed support extensions](verifications/improved/dim34-38-signed-support-extensions/) give **404,284** in 34D, **456,468** in 35D, **601,108** in 37D and **695,800** in 38D. The gains over the preceding repository certificates are 4, 8, 1,472 and 10,156 points.')
    out.append("")
    out.append('26 December 2026 — [An antipodal configuration in 32D](verifications/improved/dim32-antipodal-orbits/) gives **353,024 points** in **176,512 opposite pairs**. This adds 32 to the earlier repository count and matches [Kremer and Ma](README.md#results-and-construction-history).')
    out.append("")
    out.append('26 December 2026 — [Five blocks of eight coordinates](verifications/improved/dim39-40-five-block-orbits/) give **885,964 in 39D** and **1,270,640 in 40D**, gains of **44,984** and **58,240** over [Ma’s bounds in the 26 December table](upper_bounds/cohn_20261226.json). In 40D, 27 orbit representatives generate 4,765 full octads. Deleting one axis leaves 3,812 in 39D.')
    out.append("")
    out.append('26 December 2026 — [A new 39D signed octad layer](verifications/improved/dim39-signed-octad-exchanges/) raises the lower bound to **841,748**, an increase of **768** over [Ma’s 840,980](upper_bounds/cohn_20261226.json). It exchanges 43 full supports for 22 others and increases the number of half supports from 666 to 720.')
    out.append("")
    out.append('26 December 2026 — [New octad families in 35–37D](verifications/improved/dim35-37-octad-rebuild/) give **456,460**, **538,136** and **599,636** points. They exceed [Ma’s bounds](upper_bounds/cohn_20261226.json) by **116**, **640** and **5,196** respectively.')
    out.append("")
    out.append('25 December 2026 — [Joint changes to supports, signs and stars](verifications/improved/dim33-38-joint-sign-exchanges/) improve [S. Ma’s witnesses](https://github.com/seanmamasde/llmcosolver/tree/2d4f6188f254d92d7dce4a47151230ec098d0829/examples/gemma4_kissing#dimensions-covered-by-cohn) by **68 points in 33D, 64 in 34D and 132 in 38D**.')
    out.append("")
    out.append('25 December 2026 — [Local exchanges and a relative rotation](verifications/improved/dim41-45-tilted-exchanges/) improve the [December 17 bounds](https://github.com/calistra-labs/calistra-math-proofs/tree/ed6b6ad2b93a44d1bd4b8960de01589a9558e0ce/kissing-lower-bounds/december-17) by **4 in 41D, 15 in 43D, 1 in 44D and 5 in 45D**.')
    out.append("")
    out.append('25 December 2026 — [A class of 16,462 signed P48p heads](verifications/improved/dim49-59-p48-reassignment/) improves all eleven of [Ma’s 49–59D bounds](common/llmcosolver_20261225.json) by 120 to 48,548 points. [Three layer changes in 89–96D](verifications/improved/dim89-96-heads-and-rows/PROOF.md) improve eight earlier repository bounds.')
    out.append("")
    out.append('12 December 2026 — [Quaternary frames](verifications/improved/dim28-31-quaternary-frames/) give **224,656 in 28D** and **251,942 in 31D**. The gains over the previous repository bounds are **1,128** and **342**.')
    out.append('')
    out.append('12 December 2026 — [Frame exchanges in 29D and 30D](verifications/improved/dim29-30-frame-exchanges/) give **232,515** and **249,336**, respectively. These improve Takhanov’s [dated bounds](common/cohn_20261212.json) by **123** and **36**.')
    out.append('')
    out.append('12 December 2026 — [Mixed heads in 31D](verifications/improved/dim31-mixed-heads/) give **251,600**, up 64 from the 251,536-point parent. The exchange replaces 472 rows with 536.')
    out.append('')
    out.append('12 December 2026 — [Eight dense-pair splits in 35D](verifications/improved/dim35-dense-pair-splits/) give **415,384**, [305 additional short vectors in 43D](verifications/improved/dim41-43-affine-sections/) give **2,921,383** and [33 tilted directions in the 45D P48m section](verifications/improved/dim45-p48m-partial-section/) give **7,655,929**. These exceed the three Kremer entries in the [earlier Cohn snapshot](common/cohn_20261212_0011.json) by 10, 307 and 33 respectively. [Current comparisons and credits](README.md#results-and-construction-history).')
    out.append('')
    out.append('4 December 2026 — The [joint octad–star rebuild](verifications/improved/dim40-joint-octad-star-rebuild/) gives **1,140,183 in 40D**, 1,008 above [Carder’s 1,139,175](https://doi.org/10.5281/zenodo.24619144) and 1,024 above our previous 1,139,159.')
    out.append('')
    out.append('28 November 2026 — [Jointly rephased Hamming banks transferred to 61D](verifications/improved/dim61-joint-hamming-transfer/) give **122,604,210** contacts, up **2,279,424** (+1.8944%) from 120,324,786. The construction adds 1,113 full banks and preserves old support populations; it does not assert that all old sparse vectors are unchanged.')
    out.append('')
    out.append("28 November 2026 — [Joint parity rephasing](verifications/improved/dim60-joint-parity-banks/) raises **60D to 86,423,592**, up **3,569,664** (4.308%) from 82,853,928. It preserves every old support's population, not every old vector, and adds 1,813 verified sign banks.")
    out.append('')
    out.append('28 November 2026 — Sixteen [affine-translate sign banks](verifications/improved/dim60-affine-translate-banks/) add **32,768** points to the verified D4-fold configuration, with no deletions, raising **60D to 82,853,928**.')
    out.append('')
    out.append("27 November 2026 — A [root–star matching exchange](verifications/improved/dim33-root-star-exchange/) raises the repository construction to **370,556 in 33D**, +28. This remains below [P. Carder's reported 370,568](https://doi.org/10.5281/zenodo.24577265).")
    out.append('')
    out.append('27 November 2026 — A [two-colour midpoint switch](verifications/improved/dim29-kempe-tail-switch/) gives **232,236 in 29D**, six above [Takhanov’s 232,230](https://github.com/k-nic/KissingNumbers/tree/77f0860bf93a745140e6e25481d3f60773b11441/version2) and 79 above our preceding witness. It reorients 3,792 full antipodal fibres and replaces six singletons with pairs.')
    out.append('')
    out.append("27 November 2026 — A separate long-head shell raises **93D to 49,546,479,128** (+819,200), retaining all 46 full preceding fibres and the complete sparse stock. [Exact replay](verifications/improved/dim93-z8-long-radius-shell/).")
    out.append("")
    out.append("27 November 2026 — Folding eight affine-cube coordinates into four D4 head coordinates raises **60D to 82,821,160** (+13,116,536, or 18.82%), with an exact guarded sparse layer. [Exact replay](verifications/improved/dim60-d4-affine-cube-fold/).")
    out.append("")
    out.append("27 November 2026 — Independent linear selectors in the contracted quadratic conflict graph double the 63D spike layer and raise **63D to 234,222,852** (+2,031,616), preserving all non-spike points. [Exact replay](verifications/improved/dim63-doubled-spike-quotient/).")
    out.append("")
    out.append("27 November 2026 — Opposite-tail three-donor groups on paired body sites raise **65D to 424,312,658** (+135,166), retaining 30 signed atlas fibres. The four-site layer uses the same cited existence theorem. [Exact replay](verifications/improved/dim65-pair-triple-rails/).")
    out.append("")
    out.append('26 November 2026 — A one-for-forty split of a central QR word gives **1,139,159 in 40D** (+39 over Smart + Edel–Rains–Sloane), retaining all signed octads and roots. [QR48 central-word split with an exact forty-daughter shell](verifications/improved/dim40-qr-central-split/).')
    out.append('')
    out.append('26 November 2026 — Transferring the scaled D4 projection and rational heads from P48m to P48n gives **7,655,249 in 45D** (+36). [Proof and exact replay](verifications/improved/dim45-p48n-d4-heads/).')
    out.append('')
    out.append('26 November 2026 — Replacing the P48m normal frame and adding two compatible families raises 45D to **7,655,213** (+122 from the preceding certificate). [Proof and exact replay](verifications/improved/dim45-p48m-d4-heads/).')
    out.append('')
    out.append('26 November 2026 — A new scaled D4 embedding in P48m and rational heads give **7,655,091 in 45D** (+35). [Proof and exact replay](https://github.com/alexlegeartis/KissingNumbers/tree/91c1bef4ebe42f0b774adb0f29b069af2697d481/verifications/improved/dim45-p48m-d4-heads/).')
    out.append('')
    out.append('**Withdrawn.** 23 November 2026 — The D9 root system and an even octad layer give **6,251,562,978 in 81D** (+39,168). [Exact replay](verifications/improved/dim81-gamma72-d9-octad/).')
    out.append('')
    out.append('23 November 2026 — A fourth Delsarte–Goethals spike prefix using a Kerdock subcode gives **173,733,268 in 62D** (+15,360). [Exact replay](verifications/improved/dim62-dg-fourth-kerdock/).')
    out.append('')
    out.append('**Withdrawn.** 23 November 2026 — A separate norm-four layer raises **82D to 6,269,102,538** (+14,976) and **83D to 6,278,834,796** (+66,816); the 83D construction uses a perfect matching of the five-cube. [Exact replay](verifications/improved/dim82-83-gamma72-norm4-tail-weave/).')
    out.append('')
    out.append('23 November 2026 — An eight-for-six pure-tail exchange raises **59D to 56,969,166** (+2), with all mixed stock unchanged. [Exact replay](verifications/improved/dim59-p48-signed103/).')
    out.append('')
    out.append("23 November 2026 — Replacing the remaining pure poles by a 94-point antipodal code improves 59D to **56,969,157**. [Exact replay](verifications/improved/dim59-p48-pure94/).")
    out.append("")
    out.append("23 November 2026 — Transferring signed support banks between dimensions raises **60D to 68,721,704** (+688,128) and **61D to 118,850,346** (+210,944). [Exact replay](verifications/improved/dim60-61-rm80-guard-transfer/).")
    out.append("")
    out.append("23 November 2026 — Delsarte–Goethals spike banks and short guards raise **62D to 172,734,988** (+600,576) and **63D to 232,191,236** (+2,031,616). [Exact replay](verifications/improved/dim62-63-dg-spike-banks/).")
    out.append("")
    out.append("23 November 2026 — Spike-amplified Delsarte–Goethals layers add **982,920** contacts in 60D and **1,474,440** in 61D, for **69,704,624** and **120,324,786** respectively. [Exact replay](verifications/improved/dim60-61-dg-spike-banks/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Replacing the Barnes–Wall tail by the 1,154-point Zinoviev–Ericson code raises **85D to 6,297,176,738** (+2,055,936). [Exact replay](verifications/improved/dim85-gamma72-ze99-tail/).")
    out.append("")
    out.append("23 November 2026 — Split-amplitude Delsarte–Goethals replacements raise **64D to 422,673,152** (+4,194,176) and **65D to 422,678,354** (+3,678,080). The 65D four-site count inherits its existing theorem. [Exact replay](verifications/improved/dim64-65-dg-split-amplitudes/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Using complete antipodal small-dimensional tails raises **82D to 6,269,068,246** (+14,289,094) and **83D to 6,278,746,180** (+13,542,662), with the Γ72 carrier unchanged. [Exact replay](verifications/improved/dim82-83-gamma72-antipodal-tails/).")
    out.append("")
    out.append("23 November 2026 — Rephasing the overlapping sparse banks and adding off-axis donors raises **66D to 434,471,332**, **67D to 454,416,648**, and **68D to 486,029,082** (+83,966, +348,160 and +638,976). [Exact replay](verifications/improved/dim66-68-dg-rephased-banks/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Choosing the sign of the norm-eight component separately gives **6,269,087,562 in 82D** (+3,172) and **6,278,767,980 in 83D** (+11,040). [Exact replay](verifications/improved/dim82-83-gamma72-signed-apron/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Signed norm-4+8 packets with the Zinoviev–Ericson tail raise **85D to 6,297,207,062** (+30,324). [Exact replay](verifications/improved/dim85-gamma72-signed-apron/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — A separate norm-four tail layer gives **6,292,644,032 in 84D** (+255,920 over its preceding public construction) and **6,297,321,110 in 85D** (+114,048 over its signed-mask result). [Exact replay](verifications/improved/dim84-85-gamma72-norm4-tail-weave/).")
    out.append("")
    out.append("23 November 2026 — Delsarte–Goethals layers on D4 tail roots raise **66D to 434,387,366**, **67D to 454,068,488**, and **68D to 485,390,106** (+247,808, +929,792, and +2,052,096). [Exact replay](verifications/improved/dim66-68-dg-d4-tail-donors/).")
    out.append("")
    out.append("23 November 2026 — A signed pure-tail trade raises **59D to 56,969,164** (+7), keeping all weighted and mixed families. [Exact replay](verifications/improved/dim59-p48-signed101/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Independent packet choices for each signed tail raise **82D to 6,269,084,390** (+16,144) and **83D to 6,278,756,940** (+10,760). [Exact replay](verifications/improved/dim82-83-gamma72-signed-packets/).")
    out.append("")
    out.append("23 November 2026 — Three-site donors on a tail diagonal raise **66D to 434,139,558**, **67D to 453,138,696**, and **68D to 483,338,010** (gains of +1,327,106, +1,335,298, and +1,409,026). Two additional atlas hyperplanes and the unused coordinate poles raise **65D to 424,177,492**. [Exact replay](verifications/improved/dim65-68-dg-diagonal-triples/).")
    out.append("")
    out.append("23 November 2026 — Three-site Delsarte–Goethals replacements raise **65D to 424,169,298** (+1,310,720). The four-site count retains its theorem dependency. [Exact replay](verifications/improved/dim65-dg-three-site-donors/).")
    out.append("")
    out.append("23 November 2026 — Replacing the 7,812-word ternary phase code by an exact 7,906-word one raises **86D to 8,009,440,206**, **87D to 8,161,875,776**, **88D to 13,361,878,540**, and **90D to 21,956,420,122**. The QR–Pless construction does not use the Nebe lattice. [Exact replay](verifications/improved/dim86-90-qr-pless-phase7906/).")
    out.append("")
    out.append("23 November 2026 — Retaining 44 hyperplanes alongside the split-amplitude donors raises **65D to 422,858,578**, **66D to 432,812,452**, **67D to 451,803,398**, and **68D to 481,928,984**. [Exact replay](verifications/improved/dim65-68-dg-retained-atlas/).")
    out.append("")
    out.append("23 November 2026 — Three omitted prefixes give **173,717,908** in 62D (+982,920), replacing the single spike layer. [Exact replay](verifications/improved/dim62-dg-three-prefixes/).")
    out.append("")
    out.append("23 November 2026 — Orthogonal two-mark heads and shared parity checks raise **62D to 172,134,412**, adding **1,854,464** (+1.09%) over the preceding bound. [Exact replay](verifications/improved/dim62-two-mark-diagonals/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Sharing phase occupancy across all three horizontal profiles and reallocating triple groups raises **84D to 6,292,388,112** and **85D to 6,295,120,802**. [Exact replay](verifications/improved/dim84-85-all-profiles-append/).")
    out.append("")
    out.append("**Withdrawn.** 23 November 2026 — Antipodal support-code tails raise **81D to 6,251,523,810** and **84D to 6,291,169,688**. Sharing phases without sharing any horizontal point raises **85D to 6,294,162,634**. [81/84D replay](verifications/improved/dim81-84-antipodal-tail-codes/) · [85D replay](verifications/improved/dim85-shared-phase-refill/).")
    out.append('')
    out.append("23 November 2026 — Four-coordinate Reed–Muller puncturing, unequal heights and shared parity checks raise **60D to 68,033,576** and **61D to 118,639,402** (+15.97% and +30.32% over the preceding bounds). [Exact replay](verifications/improved/dim60-61-rm80-puncture/).")
    out.append('')
    out.append("**Withdrawn.** 23 November 2026 — Barnes–Wall-type equality-section tails improve **82D, 83D and 85D**, including **6,265,203,518 in 83D** and **6,292,777,568 in 85D**. [Exact replay](verifications/improved/dim82-85-bw16-tail-sections/).")
    out.append('')
    out.append("23 November 2026 — Perturbing and reassembling Coxeter–Todd cells raises **36D to 506,628** (+252). [Exact replay](verifications/improved/dim36-ct-neutral-reheat/).")
    out.append('')
    out.append("**Withdrawn.** 23 November 2026 — Half-sign tails and three separate horizontal contact graphs improve **77–85D**, including **6,281,841,864 in 84D** and **6,286,710,352 in 85D**. [Exact replay](verifications/improved/dim81-85-gamma72-half-sign/).")
    out.append('')
    out.append("23 November 2026 — Coordinated Coxeter–Todd cell swaps and lifted-fibre reassignment raise **36D to 506,376**, an increase of 2,011. [Exact replay](verifications/improved/dim36-ct-multicell-fibres/).")
    out.append('')
    out.append("23 November 2026 — Shared eight-site parity checks add signed supports without shrinking any old bank: **170,279,948 in 62D** and **230,159,620 in 63D**. [Exact replay](verifications/improved/dim62-63-guarded-rephase/).")
    out.append("")
    out.append("23 November 2026 — Full root tails, coupled contacts and additional B-only fibres raise **77–85D**, including **6,243,307,240 in 80D** and **6,251,849,384 in 85D**. [77–80D replay](verifications/improved/dim77-80-gamma72-apn-coupled-tails/) · [81–85D replay](verifications/improved/dim81-85-gamma72-norm4-layer/).")
    out.append("")
    out.append("23 November 2026 — A signed shell obtained by detaching one marked coordinate gives **166,921,228 in 62D** and **226,280,708 in 63D**. [Exact replay](verifications/improved/dim62-single-mark-square/).")
    out.append("")
    out.append("23 November 2026 — A finite-field Sidon map couples the clipped Γ72 fibres to multipartite D-type root systems, raising **81–85D**, including **6,246,072,200 in 85D**. [Exact replay](verifications/improved/dim81-85-gamma72-apn-multipartite/).")
    out.append("")
    out.append("23 November 2026 — Replacing whole Coxeter–Todd label cells and recomputing the heavy-vector assignments raises **36D to 504,365**, an increase of 328 over the four-cell construction. [Exact replay](verifications/improved/dim36-ct-whole-cell-response/).")
    out.append("")
    out.append("23 November 2026 — Exact cross-chart shell checks let the clipped 80D construction carry a full orthogonal D4 sidecar. The resulting bounds are **6,229,251,942 in 82D**, **6,230,072,172 in 83D** and **6,231,712,632 in 84D**. [Exact replay](verifications/improved/dim82-84-gamma72-full-sidecar/).")
    out.append("")
    out.append("23 November 2026 — A four-cell min-cut raises **36D to 504,037**. Orthogonal root-system sidecars extend the 80D clipped-fibre construction to **6,228,705,122 in 81D** and **6,229,187,942 in 82D**. [36D replay](verifications/improved/dim36-ct-joint-relocation/) · [81–82D replay](verifications/improved/dim81-82-gamma72-clipped-sidecars/).")
    out.append("")
    out.append("23 November 2026 — Joint trine relocation raises **36D to 504,015**, and the clipped-fibre construction transfers to **77–79D**, reaching **6,225,814,200 in 78D**. [36D exact replay](https://github.com/alexlegeartis/KissingNumbers/tree/220a01c660ebe09c1a80a4a4856ee7ced7ce0803/verifications/improved/dim36-ct-joint-relocation) · [77–79D exact replay](verifications/improved/dim77-79-gamma72-clipped-fibres/).")
    out.append("")
    out.append("23 November 2026 — Clipping only the blocked portions of twelve minimum-depth fibres gives **6,228,431,712 in 80D**. [Exact replay](verifications/improved/dim80-gamma72-partial-fibres/).")
    out.append("")
    out.append("23 November 2026 — Coxeter–Todd pocket trades and spare-block refills raise **36D to 503,548**. A cited optimal quadruple design raises **65D to 419,000,274**. [36D exact replay](verifications/improved/dim36-ct-pocket-trade/) · [65D existence proof](verifications/improved/dim65-optimal-quadruple-layer/).")
    out.append("")
    out.append("23 November 2026 — Grouped four-site designs raise **65D to 419,000,034** and **66D to 429,290,020**. The 66D layer attains the exact four-site alphabet cap. [Exact replay](verifications/improved/dim65-66-grouped-four-site-designs/).")
    out.append("")
    out.append("23 November 2026 — Nested affine face trades give **429,284,740 in 66D**, **448,616,838 in 67D**, and **481,044,376 in 68D**. [Exact replay](verifications/improved/dim66-68-nested-affine-face-trades/).")
    out.append("")
    out.append("23 November 2026 — The complete 126-hyperplane atlas gives **481,013,656 in 68D**. An independent seven-chart Γ72 construction raises the bounds in 77–79D, including **6,226,104,558 in 79D**. [Atlas replay](verifications/improved/dim65-68-complete-hyperplane-atlas/) · [Seven-chart replay](verifications/improved/dim77-79-gamma72-seven-charts/). Two complete trine fibres give **502,929 in 36D**. [36D replay](verifications/improved/dim36-ct-double-trine/).")
    out.append("")
    out.append("23 November 2026 — Signed sparse shelves and a 24-cell head on 94 affine hyperplanes raise the verified kissing lower bounds to **448,201,606 in 67D** and **479,699,848 in 68D**, gains of 1.33% and 1.50% over the preceding repository constructions. [Exact replay](verifications/improved/dim63-68-affine-hyperplane-heads/).")
    out.append("")
    out.append("23 November 2026 — Support-specific Hamming codes allow signed supports to overlap in 9 or 10 coordinates. The new bounds in 63–67D include **216,972,548** in 63D and **442,334,086** in 67D. [Exact replay](verifications/improved/dim63-67-signed-overlap/).")
    out.append("")
    out.append("23 November 2026 — Internal weight-12 tags strengthen the 63D, 64D, and 66D shells. A three-cell BCH polar layer and the new equator bring 65D to **413,985,666** (+196,608). [Exact replay](verifications/improved/dim63-66-internal-tags-bch/).")
    out.append("")
    out.append("23 November 2026 — A diagonally weighted Pless-frame cube improves 59D by 1,520 points to **56,969,091**. [Exact replay](verifications/improved/dim59-p48-frame-cube/).")
    out.append("")
    out.append("23 November 2026 — Weight-12 bodies with axial tags add 65,536 kissing points in 66D and 24,576 in 67D. [Exact replay](verifications/improved/dim66-67-rm2-axial-weight12/).")
    out.append("")
    out.append("23 November 2026 — Two alternating-checksum polar shelves add 262,144 kissing points in 65D, reaching **413,789,058**. [Exact replay](verifications/improved/dim65-rm2-polar-lift/).")
    out.append("")
    out.append("23 November 2026 — A common-class 48-frame and 32-color tail give **58,665,998** in 60D (+1,814), with literal signed deletion accounting. [Exact replay](verifications/improved/dim60-p48-frame48-tail/).")
    out.append("")
    out.append("23 November 2026 — One binary code supplies both dense and sparse layers, improving all six 62–67D lower bounds again. The 64D bound is **413,526,912** (+10,706,944), and three tagged weight-14 shells raise 67D to **437,513,094** (+15,308,784). [Exact replay](verifications/improved/dim62-67-rm2-selfsparse/).")
    out.append("")
    out.append("22 November 2026 — Eighty cubic cosets of RM(2,6) give 335,544,320 dense signs and improve all dimensions 62–67. The 64D lower bound is **402,819,968** (+67,021,024), and the 67D lower bound is **422,204,310**. [Exact replay](verifications/improved/dim62-67-rm2-cubic-cosets/).")
    out.append("")
    out.append("22 November 2026 — The signed-owner replay corrects the 60D bound to **58,664,184** (+462 over 58,663,722), with 231 compatible ray pairs and no blockers. [Exact replay and correction](verifications/improved/dim60-p48-n12-blockers/).")
    out.append("")
    out.append("22 November 2026 — Global owner migration and a second refill improve 50–60D. The 60D construction reaches 58,663,722, combining exact owner changes with the 16-head sign cube and nested tetrahedral palettes. [Exact replay](verifications/improved/dim50-60-p48-global-owner-refill/).")
    out.append("")
    out.append("22 November 2026 — New signed-head exchanges and complementary tail directions improve every dimension from 49D through 60D. [Transport proof](verifications/improved/dim50-59-p48-joint-transport/). [Tail proof and replay](verifications/improved/dim54-60-p48-tail-antipodes/) · [49D proof](verifications/improved/dim49-joint-signed-exchange/).")
    out.append('**22 November 2026 — 62D partial nonary refill.** An exact sign exchange adds 1,914 and retires 971 old rays, producing **126,571,579** (+943). [Proof and replay](verifications/improved/dim62-partial-nonary-refill/).')
    out.append('')
    out.append('**22 November 2026 — 71D single-block refill.** Keeping the entire norm-ten slice, a Leech-block exchange adds 81,952 rays and removes 4,600, giving **2,623,656,288** (+77,352). [Exact proof and replay](verifications/improved/dim71-gamma72-single-block-refill/).')
    out.append('')
    out.append('**22 November 2026 — Half-root Γ72 shells.** Exact lattice shells improve **eight bounds in 77–84D**; the largest gains over the preceding certificates are **3,314,392** each in 81D and 82D. [Proof and replay](verifications/improved/dim77-84-gamma72-half-root-shells/).')
    out.append('')
    out.append('**22 November 2026 — Depth-six Γ72 lattices.** Exact shortest shells of explicit Leech-block lifts raise **all ten 73–82D bounds**, with a largest increment of **3,028,346** in 80D (to **6,224,790,624**). Each root-height layer has exactly 136,704 horizontal contacts. [Proof and exact replay](verifications/improved/dim73-82-gamma72-depth6-lattice/).')
    out.append('')
    out.append('22 November 2026: exact harmonic-theta constraints on joint shell profiles give twelve stronger existence lower bounds in 74–85D. The largest gain is 7,405,724 in 85D, reaching 6,235,824,404. [Exact replay](verifications/improved/dim74-85-gamma72-harmonic-latitudes/).')
    out.append('')
    out.append('22 November 2026: fourteen non-Steiner triality modes append another 14,336 rays each in 91D, 92D, and 93D. [Exact replay](verifications/improved/dim91-93-nonsteiner-triality-append/).')
    out.append('')
    out.append('22 November 2026: complementary parity Steiner modes append 40,960 rays each in 91D, 92D, and 93D. [Exact replay](verifications/improved/dim91-93-complementary-parity-steiner-append/).')
    out.append('')
    out.append('22 November 2026: repacking the row alphabets of seven mixed-tetrad modes adds a net 35,872 points in 96D, reaching 209,299,907,072. [Exact replay](verifications/improved/dim96-mixed-tetrad-row-alphabet-repack/).')
    out.append('')
    out.append('22 November 2026: six mixed-tetrad modes append 279,552 points in each of 94D and 95D, reaching 74,147,456,772 and 117,097,130,108. [Exact replay](verifications/improved/dim94-95-mixed-tetrad-axis-sign-fibres/).')
    out.append('')
    out.append('22 November 2026: a different $A_2$ normal embedding in $\\Gamma_{72}$ raises the 70D lower bound to 1,361,142,400 (+5,184). [Exact replay](verifications/improved/dim70-gamma72-alternate-a2-normals/).')
    out.append('')
    out.append('22 November 2026: mixed-tetrad dodecad axis and sign fibres add 4,621,984 points to 96D without removing any retained point, reaching 209,299,871,200. [Exact replay](verifications/improved/dim96-mixed-tetrad-axis-sign-fibres/).')
    out.append('')
    out.append('22 November 2026: coordinate-aligned and trimmed dodecacode fibres append 4,978,936 points without removing any stock preceding the adapted append. Replacing that append adds a net 3,926,712 points each in 94D and 95D, reaching 74,147,177,220 and 117,096,850,556. [Exact replay](verifications/improved/dim94-95-coordinate-aligned-dodecad-fibres/).')
    out.append('')
    out.append('21 November 2026: joint signed-star/root repacking adds 16 stars for 14 signed roots, giving 415360 in 35D (+2 over 415358). [Exact replay](verifications/improved/dim35-joint-star-root/).')
    out.append('')
    out.append('22 November 2026: a larger eight-row inner code and revised pattern list raise 89D to 15184866834 (+783360). [Exact replay](verifications/improved/dim89-mixed-matching-rows/).')
    out.append('')
    out.append('22 November 2026: mixed matching-row codes raise 89D to 15184083474 (+4624384). [Exact replay](verifications/improved/dim89-mixed-matching-rows/).')
    out.append('')
    out.append('22 November 2026: signed plane and row designs add 24268 in 88D and 2069008 in 89D. [Exact replay](verifications/improved/dim88-89-signed-row-designs/).')
    out.append('')
    out.append('22 November 2026: coordinate-weighted rank-16 kernels add 1945600 points in 62D, reaching 126570636. [Exact replay](verifications/improved/dim62-coordinate-weighted-distance/).')
    out.append('')
    out.append('22 November 2026: two further omitted fibres add 983040 points in 61D, reaching 91038762. [Exact replay](verifications/improved/dim61-62-omitted-fibre-spikes/).')
    out.append('')
    out.append('22 November 2026: using all sixty ordinary axes raises 61D to 90055722 and 62D to 124625036. [Exact replay](verifications/improved/dim61-62-omitted-fibre-spikes/).')
    out.append('')
    out.append('22 November 2026: two Delsarte–Goethals slices raise 61D to 89622928, and mixed triality adds 1937408 each in 94D/95D. [61D replay](verifications/improved/dim61-62-omitted-fibre-spikes/) · [94–95D replay](verifications/improved/dim94-95-mixed-triality/).')
    out.append('')
    out.append('22 November 2026: a rank-fifteen omitted-fibre code raises 62D to 123750194 (+540672). [Exact replay](verifications/improved/dim61-62-omitted-fibre-spikes/).')
    out.append('')
    out.append('22 November 2026: omitted-fibre weighted spikes give 89116048 in 61D and 123209522 in 62D. [Exact replay](verifications/improved/dim61-62-omitted-fibre-spikes/).')
    out.append('')
    out.append('22 November 2026: adapted dodecad sign fibres append 1052224 each in 94D and 95D, reaching 74143250508 and 117092923844. [Exact replay](verifications/improved/dim94-95-adapted-dodecad-fibres/).')
    out.append('')
    out.append('22 November 2026: adapting each dodecad sign kernel to the active projections gives 209295249216 in 96D (+827308 beyond the first joint append). [Exact replay](verifications/improved/dim96-adapted-dodecad-fibres/).')
    out.append('')
    out.append('22 November 2026: coupled axis and sign dodecad fibres append 389428 points in 96D, reaching 209294421908. [Exact replay](verifications/improved/dim96-joint-dodecad-fibres/).')
    out.append('')
    out.append('22 November 2026: post-RS partial axis fibres give 74142198284, 117091871620 and 209294032480 in 94D, 95D and 96D. [Exact replay](verifications/improved/dim94-96-post-rs-partial-fibres/).')
    out.append('')
    out.append('22 November 2026: restricted quinary Reed–Solomon axis words raise the bounds in 89D and 91–96D, including 209293999424 in 96D. [Exact replay](verifications/improved/dim89-96-rs-axis-code-repack/).')
    out.append('')
    out.append('22 November 2026: 60 partial axis fibres add 167680 in 96D, reaching 209292462656. [Exact replay](verifications/improved/dim96-partial-triality-fibres/).')
    out.append('')
    out.append('22 November 2026: 103 affine-phase patterns append 421888 points in 96D, giving 209292294976. [Exact replay](verifications/improved/dim96-affine-phase-projections/).')
    out.append('')
    out.append('22 November 2026: 348 further six-row patterns add 1425408 in 96D, giving 209291873088. [Exact replay](verifications/improved/dim96-mixed-triality-six-rows/).')
    out.append('')
    out.append('22 November 2026: mixed triality rows add 3366912 in 96D. [Exact replay](verifications/improved/dim96-mixed-triality-six-rows/).')
    out.append('')
    out.append('22 November 2026: the aligned mixed-depth transfer gives 342390951 in 66D and 355203873 in 67D. [Exact replay](verifications/improved/dim66-67-mixed-depth-transfer/).')
    out.append('')
    out.append('22 November 2026: a BCH-aligned mixed-depth transfer gives 336258432 in 65D. [Exact replay](verifications/improved/dim65-mixed-depth-transfer/).')
    out.append('')
    out.append('22 November 2026: mixed-depth clones give 184428848 in 63D and 335798944 in 64D. [Exact replay](verifications/improved/dim63-64-mixed-depth-clones/).')
    out.append('')
    out.append('22 November 2026: cloned cyclic dense owners raise 63D to 184427691 and 64D to 335797303. [Exact replay](verifications/improved/dim63-64-dense-owner-clones/).')
    out.append('')
    out.append('22 November 2026: matching-row append adds 463872 each in 94D and 95D. [Exact replay](verifications/improved/dim94-95-matching-row-append/).')
    out.append('')
    out.append('22 November 2026: triality and matching-row transfer adds 4881936 in each of 91–93D. [Exact replay](verifications/improved/dim91-93-triality-matching-transfer/).')
    out.append('')
    out.append('22 November 2026: rotated layers add 6444 each in 86D and 87D and 10912 in 90D. [Exact replay](verifications/improved/dim86-87-90-rotated-plane-trades/).')
    out.append('')
    out.append('22 November 2026: GF(8) norm pole replacement adds 784 in 63D and 896 per dimension in 64–67D. [Exact replay](verifications/improved/dim63-67-gf8-norm-poles/).')
    out.append('')
    out.append('22 November 2026: signed Netto trades improve 66D by 16 and 67D by 13. [Exact replay](verifications/improved/dim66-67-netto-signed-trades/).')
    out.append('')
    out.append('22 November 2026: a distance-22 BCH cap and exterior translates raise 65–67D to 336256796, 342389558 and 355195391. [Exact replay](verifications/improved/dim65-67-bch-exterior-caps/).')
    out.append('')
    out.append('22 November 2026 — A scaled D4 in P48m gives 4940961 points in 44D. [Configuration and exact moment proof](verifications/improved/dim44-d4-section/).')
    out.append('22 November 2026 — Affine shells in the P48q and P48p complements give 1460066 in 41D, 1991475 in 42D and 2921073 in 43D. [Exact replay](verifications/improved/dim41-43-affine-sections/).')
    out.append("")
    out.append('22 November 2026 — A joint short-layer exchange in the P48q complement raises 40D to 1126365 (+38 over the P48n construction). [Exact replay](verifications/improved/dim40-p48q-affine-refill/).')
    out.append('22 November 2026 — An alternate affine centre and thirteen individual short-shell points raise 40D to 1126327 (+5). [Exact replays](verifications/improved/dim40-affine-centre-refill/).')
    out.append("")
    out.append('22 November 2026 — Coxeter–Todd triangle switches and a three-block phase refill raise 36D to 502902 (+81). [Exact replays](verifications/improved/dim36-ct-triangle-refill/).')
    out.append("")
    out.append('22 November 2026: a 576-point 12-flat repacking replaces 384 octad phases and gives 544666 in 37D (+192). [Exact replay](verifications/improved/dim37-qr-flat-repack/).')
    out.append('')
    out.append('19 November 2026: 168 signed six-support families and two unit poles give 544474 in 37D (+10,610 over the original QR construction). [Exact replays](verifications/improved/dim37-qr-radical-families/).')
    out.append("")
    out.append('19 November 2026: shared signed-root cuts and a seven-site layer give 536440 in 37D (+2,576). [Exact replay](verifications/improved/dim37-qr-shared-stars/).')
    out.append("")
    out.append('On 22 November 2026, joint signed repacking raised the 33D lower bound to 370,528, a gain of 112. [Complete 33D geometry](verifications/improved/dim33-joint-signed-refill/)')
    out.append("")
    out.append('20 November 2026: two full-octad swaps enable 32 extra stars for 24 roots, giving 370416 in 33D (+8 over 370408). [Two exact replays](verifications/improved/dim33-octad-switches/).')
    out.append("")
    out.append('20 November 2026: four octad switches and a signed-star exchange give 391004 in 34D (+12 over 390992). [Two exact replays](verifications/improved/dim34-octad-switches/).')
    out.append("")
    out.append('20 November 2026: seven octad switches enable a net 96-star gain for 74 signed roots, giving 415358 in 35D (+22 over 415336). [Exact proof](verifications/improved/dim35-octad-switches/).')
    out.append("")
    out.append('20 November 2026: ten octad switches and 288 signed stars give 652076 in 38D, up 4 from 652072. [Exact replay](verifications/improved/dim38-qr-octad-switches/).')
    out.append("")
    out.append('19 November 2026: new exact QR offsets and signed star trades give 652044 in 38D (+8,208), and a nonlocal Coxeter–Todd phase rebuild gives 502821 in 36D (+54). [38D replay](verifications/improved/dim38-qr-star-trades/) · [36D replay](verifications/improved/dim36-ct-nonlocal/).')
    out.append("")
    out.append('19 November 2026: compressing quadratic-residue coset codes raises 37D to 533864 (+27,155) and 38D to 643836 (+32,038). [Two exact replays](verifications/improved/dim37-38-qr-merge/).')
    out.append("")
    out.append('19 November 2026: rebuilt Coxeter–Todd cells give 502767 in 36D (+945) and their two-sided latitude lift gives 506709 in 37D (+1,071). [Two exact coset replays](verifications/improved/dim36-37-ct-cell-rebuild/).')
    out.append("")
    out.append('19 November 2026: parity-split triangular Hamming latitudes give 611798 in 38D, 160 above the previous certificate. The complete Hamming layer grows from 512 to 768, at a net cost of 96 cap points. [Two exact replays](verifications/improved/dim38-triangle-hamming/).')
    out.append("")
    out.append('19 November 2026: exact projected-grid search and coordinated exchange give 232157 in 29D, 3 above the previous certificate. [14-for-11 even-grid exchange](verifications/improved/dim29-even-grid-exchange/).')
    out.append("")
    out.append('19 November 2026: shared root deletions give 415336 in 35D, two above the previous 415334-point construction. [Two exact verification routes](verifications/improved/dim35-shared-root-heads/).')
    out.append("")
    out.append('The 18 November 2026 E8 and auxiliary exchange gives 232154 in 29D, one above the pinned Takhanov witness. Complete exact geometry and the 22-for-21 exchange replay from verifications/improved/dim29-takhanov-auxiliary-exchange/.')
    out.append("")
    out.append('On 22 November 2026, lifted Leech contact midpoints raised the 30D lower bound to 248,506, a gain of 90 over 248,416. [Coordinates and exact exchange](verifications/improved/dim30-row-midpoint-packing/)')
    out.append("")
    out.append('Four reflected unions give 248416 in 30D, gaining 65 over 248351. [Exact coordinate proof](verifications/improved/dim30-reflected-certificate-unions/)')
    out.append('')
    out.append('A 201192-point alternate construction ties Takhanov in 26D. Fixed-projection proofs cover both Takhanov witnesses in 26D and 27D and the 26D alternate. [Research and verifiers](research/26_27_native_projection_obstructions_20261118/)')
    out.append('')
    out.append('A rebuilt 10D section of a 27D Leech-based code gives [**201,204 in 26D**](verifications/improved/dim26-section-rational-kernel/), 12 above [Takhanov’s 201,192](https://github.com/k-nic/KissingNumbers/tree/dadcb2940f7c3c3bd478b0543931d3eef9f4bd65/version1). A preceding 201192-point alternate construction tied Takhanov in 26D. Fixed-projection proofs cover both Takhanov witnesses in 26D and 27D and the 26D alternate. [Research and verifiers](research/26_27_native_projection_obstructions_20261118/)')
    out.append("")
    out.append('Two 18 November 2026 contact-sum rounds give 248351 in 30D, gaining 62 over the 248289-point witness. The exact exchange and every final pair replay from verifications/improved/dim30-contact-sum-exchanges/.')
    out.append("")
    out.append('18 November 2026: complete coordinate certificates give 223528 in 28D, 248289 in 30D and 251524 in 31D. The 28D contact-cycle exchange gains 32 over the pinned Takhanov witness. The 30D and 31D midpoint exchanges gain 77 and 104 over the preceding repository certificates. Every final pair is checked exactly.')
    out.append("")
    out.append('17 November 2026: mixed-shell Gamma72 sections and ternary QR48 head compression improve dimensions 71 and 87–91. Exact finite verifiers and source attributions are in verifications/improved/dim68-91-lattice-code-continuation/. Comparisons are against retained repository constructions, not a worldwide-priority audit.')
    out.append('14 November 2026 certificate unions: 248212 in 30D, 32 above the preceding 248180 and 220 above pinned PackingStar. A 52-for-20 exchange and all 30804474366 unordered final pairs are verified independently. See verifications/improved/dim30-certificate-unions/.')
    out.append("")
    out.append('14 November 2026: radical-orbit and E8 head-frame exchanges give 201188 in 26D and 209884 in 27D, respectively 8 and 22 above the pinned PackingStar November 11 release. The 160-for-152 and 238-for-216 exact exchanges and all 20238205078 and 22025541786 unordered final pairs are verified independently. See verifications/improved/dim26-27-radical-orbits/.')
    out.append('13 November 2026 native partial-design continuation: 231814 in29D and248180 in30D, improvements of 38 and96 over retained repository certificates, and40 and188 over pinned PackingStar. Complete exact source/delta and final geometry verification; see verifications/improved/dim29-30-native-partial-design/.')
    out.append('13 November 2026 reconstructed affine subcodes: 88979562 in61D, 122543436 in62D, 184415700 in63D, 335749696 in64D, 335817922 in65D and342291652 in66D. New exact sign-family certificates and independent replays extend the retained parent proof. See verifications/improved/dim61-62-66-affine-reconstruction/ and verifications/improved/dim63-65-affine-reconstruction/.')
    out.append('13 November 2026 further continuation: annealed E8 orientations and full exterior deletion pricing give 251420 in 31D, 24 above retained 251396 and 166 above pinned PackingStar. Complete exact geometry covers all 31605882490 unordered final pairs; see verifications/improved/dim31-annealed-design/.')
    out.append('13 November 2026 continuation: joint design and exterior deletion optimization gives 251396 in 31D, one above the retained 251395-point certificate and 142 above pinned PackingStar commit 2f3453b. The new proof reconstructs the exact-cover module and the 1004-for-1003 exchange and checks all 31599848710 unordered final pairs; see verifications/improved/dim31-joint-design/.')
    out.append('13 November 2026: exact Leech-Sloane module constructions give 248084 in 30D and 251395 in 31D, respectively 92 and 141 above PackingStar commit 2f3453b, and 112 and 195 above the preceding repository certificates. A 1356-point section with partial fibers supplies 30D; an individually selected 2559-point subset of a 2564-point module supplies 31D. Complete exact geometry covers all 30772711486 and 31599597315 unordered pairs. Separate direct-integer checkers reconstruct the modules and pinned sources and check every inserted pair. The fresh comparison retains unresolved gaps in 26D and 27D. See verifications/improved/dim30-leech-sloane-section/, verifications/improved/dim31-leech-sloane-module/ and common/source_review_20261113_26_31.json.')
    out.append('')
    out.append('The earlier Barnes-Wall module checkpoint from the same campaign gives 248020 in 30D. Its 932-for-960 exchange, complete geometry and independent integer reconstruction remain available in verifications/improved/dim30-bw14-module/.')
    out.append('')
    out.append('13 November 2026 native partial-design continuation: 231814 in29D and248180 in30D, improvements of 38 and96 over retained repository certificates, and40 and188 over pinned PackingStar. Complete exact source/delta and final geometry verification; see verifications/improved/dim29-30-native-partial-design/.')
    out.append('13 November 2026 reconstructed affine subcodes: 88979562 in61D, 122543436 in62D, 184415700 in63D, 335749696 in64D, 335817922 in65D and342291652 in66D. New exact sign-family certificates and independent replays extend the retained parent proof. See verifications/improved/dim61-62-66-affine-reconstruction/ and verifications/improved/dim63-65-affine-reconstruction/.')
    out.append('13 November 2026 further continuation: annealed E8 orientations and full exterior deletion pricing give 251420 in 31D, 24 above retained 251396 and 166 above pinned PackingStar. Complete exact geometry covers all 31605882490 unordered final pairs; see verifications/improved/dim31-annealed-design/.')
    out.append('13 November 2026 continuation: an actual D7 normal extension strengthens the Gamma72 constructions to 471,886,208 in 68D and 746,325,051 in 69D, gains of 1,920 and 2,802,747. Two independent standard-library checkers enumerate the complete 162,969-profile domain and verify all moment duals, geometric cases and the two extra 69D poles. The published Gamma72 minimum, shell population and 11-design remain explicit premises. See verifications/improved/dim68-69-gamma72-extended-moments/.')
    out.append('')
    out.append('The same continuation gives 501,822 in 36D and 505,638 in 37D, adding nine points to each preceding Coxeter-Todd certificate by a verified compatible-orbit exchange. Larger compatible support and sign families also improve dimensions 61–67; their exact current values and package routes are in the table below. All three packages have fresh exact replays, and the manuscript remains deferred.')
    out.append('')
    out.append('13 November 2026: one-coordinate compression of ten Gamma72 slices proves 743,522,304 in 69D, an increase of 54,069,382 (7.8424%) over 689,452,922. Two independent standard-library exact proofs check the actual D4 embedding, full profile domain, orientation averaging, rational moment dual and all 55 pair types. See verifications/improved/dim69-gamma72-head-compression/.')
    out.append('')
    out.append('The same campaign gives twelve signed P48 class improvements in dimensions 49–60, from 52,431,624 through 58,631,571. Independent complete checks certify the new 15,622-point signed class; complete final-family replays check signed ownership, isometries, all exceptional pairs and the direction/pole codes. The published P48 minimum and shell population remain inputs. See verifications/improved/dim49-60-p48-signed-refill/.')
    out.append('')
    out.append('The 10 November Weyl-averaged Gamma72 affine unions gave 471,884,288 in 68D (+517,632) and 689,452,922 in 69D (+10,776 over the preceding affine certificates). Integral Gram-preserving normal orientations, exact moment duals and an averaging/integer-ceiling argument certify existence; no ambient shell symmetry is assumed. These are retained constructions.')
    out.append("")
    out.append('The 10 November affine Gamma72 continuations give 471,366,656 in 68D (+96,144,488; 25.62%) and 689,442,146 in 69D (+61,619,966; 9.81%). Six and ten compatible affine slices replace the central-section restriction. Self-contained exact verifiers check exhibited normals, all cells and equality groups, rational duals and geometry; sixteen corruption controls pass. The lattice minimum, population and 11-design property remain published inputs. The paper and workflows are unchanged.')
    out.append("")
    out.append('The 10 November three-slice Gamma72 construction gives 1,360,986,112 in 70D, improving the preceding 1,249,778,250 by 111,207,862 (8.90%). A self-contained exact verifier regenerates all 61 cells and 108 constraints, checks the rational dual and every projected pair type, and rejects eight corrupted certificates. The published lattice minimum, population and 11-design property remain explicit inputs; the paper and workflows are unchanged.')
    out.append('')
    out.append('The 7 November 33D non-antipodal continuation gives 370408, a gain of 32 over the actual published 370376 repository certificate and 168 over the pinned Lin construction. Its 131072 dense points, 1837 full-even octad layers, 2064 individual exceptional octads, 1956 retained roots and 180 individual stars have squared norm 32 and ordinary inner products at most 16. Exactly 500 points lack antipodes. The unpublished 370392 intermediate gains 16 by octad replacement; the final star/root trade gains another 16. Independent exact geometry, source and coordinate-set deltas, rank 33, two sets of 16 corruption controls and complete manifests are replayed without a solver. No worldwide-priority, source-union optimum or global-optimality claim is made. All prior certificates, other dimension bounds, the paper and workflows remain unchanged.')
    out.append('')
    out.append('The 7 November non-antipodal signed-point continuation gives 352992 in 32D (+160 over the reviewed 352832 repository certificate and +672 over the pinned Lin result). Two independent implementations reconstruct the configuration and cover every pair category; the audit checks all 1662576 exceptional pairs by scalar-mask and int64 coordinate arithmetic. Its 1824 explicit exceptional points occupy 29 supports, and 380 points lack antipodes. Fourteen semantic controls and a hash-corruption control guard the individual-point interpretation. The preceding fixed-25-support capacity proof does not apply to this new witness. No global optimality or worldwide-priority claim is made. Historical certificates and the manuscript are unchanged.')
    out.append("")
    out.append('The 6 November rational heavy-head rotation gives 390992 in 34D (+2 over the preceding 390990 certificate). A changed dense coordinate placement and star parity permit shared root deletion and restore two roots. Two independent exact proofs check all finite layers, uniqueness and rank 34; common scaling gives squared integer norm 5780000 and product bound 2890000. Historical constructions and the manuscript are unchanged.')
    out.append('')
    out.append('The 7 November pruned 29-orbit continuation gives 769852 in 39D (+32 over the preceding published 769820 certificate). It combines all 441244 retained sparse points with 10269 sign orbits of order 32. Two independent exact proofs check all 1687391811 relative products and the actual middle-support geometry, with four extrema-witness replays and eight new geometric rejection controls. All previous published certificates and the manuscript are retained unchanged.')
    out.append('')
    out.append("The 29 October continuation gives 209807, 221988, 231697, 247972, 251188 in 27-31D, exceeding PackingStar commit 477df34 by 47, 124, 21, 5, 19 points. Corrected sextet symmetries reclaim 28D and further strengthen 27D, 29D and 31D. Complete exact coordinate replays and independent direct-int64 insertion checks pass. The manuscript remains deferred.")
    out.append("")
    out.append("The historical synchronized 28 October registry included 201136, 209600, 221694, 231638, 247960 and 251110 in dimensions 26-31, gains of 2, 14, 30, 2, 4 and 108 over PackingStar commit b67832a. Complete coordinate replays verify the integer and quadratic configurations, including all unpaired points. The concurrent 33-96D improvements and corrected nonlinear-code comparisons are retained; the paper remains deferred.")
    out.append("")
    out.append("**Generated by `audit.py --write-results`. Do not edit by hand.**")
    out.append("")
    out.append("%d registered lower bounds on the kissing number tau(n), compared with their\nrecorded published baselines. Later superseding records are listed in README.md."
               % len(claims))
    out.append("")
    out.append("The further 28 October continuation gives 370376 in 33D (+8), 390990 in 34D (+8), 415334 in 35D (+20), 501687 in 36D (+15) and 505503 in 37D (+15), compared with the preceding repository certificates. Shared root-star deletions and a latitude-preserving phase refill have two independent exact proof routes, reconstruction and rejection controls. Broader complete-support, signed-region and base-choice searches have not yielded a larger verified gain in this pass. The 32D, 38D and 39D bounds are unchanged.")
    out.append("")
    out.append("The 6 November orthogonal Hamming construction gives 611638 in 38D (+116 over the preceding 611522-point repository certificate). It replaces 384 cube-edge points by 512 Hamming points, restores four cap lines and removes six new lines, for 12 additional cap deletions. Two exact proof routes check the new layer and retained components; the cap-cap bound inherits the source Golay/Leech minimum-norm argument rather than an exhaustive Leech-pair enumeration. Full seven-coordinate heads and a new norm split escape the old 63-support ceiling. The manuscript remains deferred.")
    out.append("")
    out.append('The 8 November pointwise-refill constructions improve all twelve dimensions 49–60, reaching 58,627,711 in 60D (+84,186 over the preceding repository bound). Ownership rerouting and individual mother-line insertions enlarge the classes beyond their original image subsets. Two exact head implementations, complete direction and pole checks, full-coordinate ownership and twelve rejection controls are supplied. The published P48 minimum and mother-shell population remain explicit inputs; the manuscript is unchanged.')
    out.append('The 6 November antipodal-direction completion gives 58,543,525 in 60D (+575,182 over the preceding repository construction). A known antipodal 840-point quaternionic code supplies 420 direction pairs instead of 378; the 841-point pole code is independent. Joint selection and reassignment of complete classes adds a further 704 points over the first 58,542,821-point composition. Exact tail, pole, base-class, isometry and full-coordinate disjointness checks pass. The published P48 minimum and mother-shell population remain explicit inputs. The manuscript is unchanged.')
    out.append("")
    out.append('The 9 November point-splitting continuation gives 197585 in 25D (+1 over the preceding 197584-point repository certificate). It retains 194569 shell vectors, 2913 circle points and 103 rational general points. A standalone checker independently rebuilds the Golay/Leech shell and covers every pair by exact integer intervals, biquadratic signs or proved shell/circle bounds. Seven corrupted witnesses are rejected. The manuscript remains unchanged; this is not a new exhaustive literature review.')
    out.append("")
    out.append('A further 9 November critical-cluster refinement gives 197586 in 25D (+1 over the published 197585-point certificate, +2 over 197584). It retains 194561 shell vectors, 2778 circle points and 247 rational general points. Nineteen freed points use rational conic coordinates to preserve exact inherited contacts. A fresh full exact replay and seven corruption controls pass. Both earlier packages and the manuscript remain unchanged.')
    out.append("")
    out.append("The 12 November sextet continuation gives 222120 in 28D and 231776 in 29D, respectively 16 and 2 above PackingStar commit 2f3453b. Complete exact finite geometry and independent direct-int64 changed-pair replays pass. This is a modest continuation; substantial improvements in all 26-31D remain open.")
    out.append("")
    out.append("The 8 November latitude-contact exchange gives 251200 in 31D (+4 over the preceding 251196-point certificate). Four latitude points are replaced by eight midpoint points in an orthogonal sign cube. Two independent complete exact proofs check all 31550594400 unordered pairs; one enumerates every pair using integer arithmetic without antipodal compression. The eight additions complete a second scaled A3 subsystem with four retained roots. Fresh primary-source comparisons are bounded in scope, and the manuscript is unchanged.")
    out.append("")
    out.append("The 4 November algebraic completion gives 209825 in 27D (+18) and 251196 in 31D (+8). Individual signed-support choices share 14 deletions for 32 additions in 27D. An eight-point orthogonal sign cube fills a 31D hole without deletion. Both complete explicit configurations and all changed pairs replay exactly; the registered engine reproduces the selections. The manuscript is unchanged.")
    out.append("")
    out.append("The 6 November medium-body splitting continuation gives 2,919,803 points (+4 over the retained 2,919,799-point Weyl construction). Six medium points and three tiny points are removed; twelve medium points and one tiny point are inserted. Two exact implementations pass 431,912 changed-interaction checks, with fresh geometry/gluing and medium-membership checks. P48n minimum/design and family completeness/populations remain inherited; no full large-shell enumeration or worldwide-priority assertion is made. The manuscript remains unchanged.")
    out.append("The 4 November finite body/head 43D continuation gives 2919785 points (+3 over the preceding 2919782 certificate), with 3450 explicit tiny points. The generic engine independently generated the same final point set as the separate discovery task. Both ambient and coefficient-coordinate exact replays pass. Complete-family population inputs and the deferred manuscript scope are unchanged.")
    out.append("")
    out.append("The 7 November Coxeter-Todd triangle-switch continuation gives 501813 in 36D and 505629 in 37D, adding 126 to each preceding certificate. Ninety independent three-point base switches combine with 1511 added and 1469 removed equatorial phase orbits. Two exact coordinate proofs replay every affected category, including new equator versus unchanged base, and retain all 636 lift-body orbits at both heights. The original source and manuscript remain unchanged.")
    out.append("")
    out.append("The 28 October Coxeter-Todd continuation gives 501672 in 36D (+39) and 505488 in 37D (+129), with two independent exact representations and reproducible phase trades.")
    out.append("")
    out.append("The 28 October nonlinear-code correction and section construction raises every bound in 88–96D, from 6,921,251,584 in 88D to 142,162,362,560 in 96D. The parent (96,2^37,24) binary code is published work of Duursma–Greferath–Litsyn–Schmidt (2001), previously missed by this repository's linear-code comparison. Its shortenings correct the comparison floors in 92–96D. Two independent finite proofs recheck all 16,777,216 Z4 words, 4,166,151 octad-coset exclusions and 338,559,231 support pairs. The 96D result exceeds the derived standard chain with that parent by 426,344,448 points. The manuscript remains deferred.")
    out.append("")
    out.append("The 28 October dual-obstruction continuation gives 7,101,541,132 in 95D (+9,209,856) and 13,313,343,680 in 96D (+22,560,768). Its 26,022-support certificate checks all 338,559,231 distinct pairs in two exact representations. Disjoint odd GF(4) trace checks prove compatibility for 2,073 supports in thirteen or fourteen rows, extending the former twelve-row restriction. The manuscript remains deferred.")
    out.append("")
    out.append("The further 28 October continuation gives 6,218,206,932 in 73D from 7,663 explicit norm-ten heads; signed-tail orbit proofs give 6,220,170,666 in 82D, 6,221,008,658 in 83D, 6,222,025,404 in 84D, 6,223,222,688 in 85D and 6,226,194,610 in 87D. A 24,645-support certificate gives 7,092,331,276 in 95D and 13,290,782,912 in 96D. The new explicit layer checks 120,048,558 products in two exact arithmetics, the signed profiles have an independent polynomial replay, and both support representations check all 303,675,690 pairs. The manuscript remains deferred.")
    out.append("")
    out.append("The 28 October mixed-tail weighted-priority continuation gives 6,218,490,542 in 77D, 6,218,688,770 in 78D and 6,218,922,650 in 79D, improving the preceding certificates by 25,526, 2,890 and 10,614 points. All 22,848,388 ordered tail products, joint tail/pole ranks and rational expectations are checked exactly. These are existence proofs under the stated Gamma72/design inputs; selected head sets are not enumerated. The manuscript retains its earlier snapshot.")
    out.append("")
    out.append("The 28 October fill/correct continuation gives 13290553536 in 96D (+294912 over the preceding registered bound) and 7092187916 in 95D (+180224), with all 303330765 support pairs checked in two independent representations. PackingStar reports larger 26–31D bounds; README.md records these supersessions from the pinned 28 October source review. The paper retains its earlier values. The later 26 October update adds 352800 in 32D, 370368 in 33D, 390982 in 34D and 415314 in 35D, each with two independent exact proof representations. The paper update is deferred; common/manuscript_scope.json records its 66-result state and hashes. The 26 October continuation gives 197584 in 25D, 241742 in 31D, 610394 in 38D, 769180 in 39D and 1126314 in the newly registered dimension 40. All five independent exact replays passed. Fresh primary-source comparisons and the unavailable Cohn retrieval are documented in common/source_review_20261026.json. The 24 October 2026 checkpoint adds exact Coxeter-Todd constructions "
               "in dimensions 36 and 37, registers the supplied 2 919 743-point partial-family "
               "43D certificate, and raises 45D to 7 655 056. All 41-46D integer angles "
               "and head dimensions replay; complete-family body populations inherit the "
               "documented identities and have not all been freshly enumerated. "
               "The 25 October continuation adds shared midpoint replacements with 200,918 points in 26D and 204,636 in 27D, adds 216,568 points in 29D and 224,280 in 30D, regains 38D with 605,346 and 39D with 768,924, and strengthens 73D and 76-96D. The norm-ten continuation gives 6,218,204,076 in 73D and exact finite-graph existence bounds in 77-79D. The checkpoint also includes the 205,232-point joint Leech lift in 28D, the 7 387-line P48 class family, code "
               "constructions in 61-68D and 95-96D, including the new signed-support 64-65D constructions, and Gamma72 nearest-coset lifts. "
               "The comparison column uses common/published.py's pinned published data; "
               "this integration is not a new comprehensive literature audit. The paper "
               "currently reports the preceding 66-result checkpoint; the four new 32-35D results await a later manuscript update. Its September appendix is retained. See "
               "[verification scope](verifications/improved/dim41-46-p48-heads/README.md).")
    out.append("")
    out.append("| dim | previously published | **this work** | factor | status | construction |")
    out.append("|---|---|---|---|---|---|")
    for d, v, pkg, how in claims:
        prev, _ = floor_for(d)
        st, _reason = status_for(d)
        out.append("| %d | %s | **%s** | %.2f | `%s` | [%s](verifications/%s/%s/) |"
                   % (d, gr(prev), gr(v), v / prev, st or '?', PKGDOC[pkg],
                      PKGTREE.get(pkg, 'improved'), pkg))
    out.append("")
    out.append("## Status: what would have to change")
    out.append("")
    out.append("A status describes THIS PROJECT'S MECHANISM in that dimension, not tau(n).  No"
               " matching upper\nbound is known in any dimension here, so no value below is"
               " known to be optimal --\n`exhausted` means the idea is finished, not the"
               " dimension.")
    out.append("")
    out.append("| status | dims | what it means | why |")
    out.append("|---|---|---|---|")
    _by = {}
    for d, v, pkg, how in claims:
        _by.setdefault(status_for(d), []).append(d)      # group by (status, REASON)
    for (st, reason) in sorted(_by, key=lambda k: (k[0], min(_by[k]))):
        ds = _by[(st, reason)]
        rng = runs(ds)
        out.append("| `%s` | %s (%d) | %s | %s |" % (st, rng, len(ds), LEGEND[st], reason))
    out.append("")
    # These two counts moved when dimensions 62 and 63 left the cap construction; they are
    # derived from the grouping above rather than written out, so they cannot go stale.
    _ncls = sum(len(v) for k, v in _by.items() if k[0] == 'classes')
    out.append("So the %d `classes` dimensions all improve together when a better family of"
               " pairwise-disjoint\nclasses is found -- which is where compute pays -- and the"
               " other %d need a new idea or a\nrefreshed table, not more search."
               % (_ncls, len(claims) - _ncls))
    out.append("")
    out.append("## How each number is established")
    out.append("")
    out.append("| dim(s) | package | in this audit |")
    out.append("|---|---|---|")
    seen = []
    for d, v, pkg, how in claims:
        key = (pkg, how)
        if key in seen:
            continue
        seen.append(key)
        ds = sorted(x[0] for x in claims if x[2] == pkg and x[3] == how)
        rng = runs(ds)
        out.append("| %s | `%s` | %s |" % (rng, pkg, how))
    out.append("")
    out.append("## Where the previously published figures come from")
    out.append("")
    out.append("Every figure in the second column is produced by `common/published.py`, never")
    out.append("typed by hand. Sources:")
    out.append("")
    out.append("| range | source |")
    out.append("|---|---|")
    out.append("| 18, 25-40 | Historical Cohn table and the attributed comparison overrides in [published.py](common/published.py) |")
    out.append("| 41-46 | Cohn's comparison entries recorded 23 October 2026 |")
    out.append("| 49-63 | 52 416 000 + tau(k): the direct sum P_48 (+) best k-dimensional "
               "lattice. Cohn's table has no entry between 48 and 72. |")
    out.append("| 64 | Edel-Rains-Sloane 1998: 331 737 984 |")
    out.append("| 65-67 | direct sum of ERS64 and the 1D/2D/3D lattice: 331 737 984 + 2/6/12 |")
    out.append("| 68-71 | 331 737 984, inherited by monotonicity from dimension 64 "
               "(Edel-Rains-Sloane 1998). No table has any entry for 65-71. |")
    out.append("| 73-91 | 6 218 175 600 + tau(k): the direct sum Gamma_72 (+) best "
               "k-dimensional lattice. |")
    out.append("| 92-96 | 2^(d-59): shortenings of the nonlinear (96,2^37,24) code "
               "of Duursma-Greferath-Litsyn-Schmidt (2001), embedded by binary signs. "
               "DOI 10.1109/18.923742. |")
    out.append("")
    out.append("## Not claimed, and why")
    out.append("")
    out.append("| dim(s) | why |")
    out.append("|---|---|")
    # 25-31 used to have rows here; the last, dimension 28, left on 2026-09-15.  Nothing
    # replaces them: this table may name no dimension that is claimed, which the check below
    # enforces, so the calibration fact they carried is a sentence under the table instead.
    # Dimensions 32-35 now have signed-layer certificates in the improved tier.
    out.append("| 47 | already in the literature. %s is Boyvalenkov-Cherkashin, "
               "Results Math. 80 (2025), Paper No. 3, equation (3) of the preprint "
               "arXiv:2312.05121. The historical 46D value %s is "
               "Sun-Wang, arXiv:2607.20359, Table 3; the new 46D construction is larger. "
               "`verifications/recovered/dim46-47-p48-cross-sections/` |"
               % (gr(23766960), gr(12309600)))
    out.append("| 48 | 52 416 000 is P_48 itself. |")
    out.append("| 72 | 6 218 175 600 is Gamma_72 itself. |")
    out.append("| 97 and above | **not evaluated here.** Monotonicity gives at least "
               "dimension 96's %s, and nothing in this repository claims "
               "anything there. The Edel-Rains-Sloane chain is the thing to evaluate, as it "
               "was at 96. |" % gr(dict((d, v) for d, v, _, _ in claims)[96]))
    out.append("| 9-17, 19 | every published record is checked MAXIMAL -- no sphere can be "
               "added to any of them, and the margin of each is recorded. "
               "`verifications/closed/dim09-19-record-maximality/` |")
    out.append("| 17, 19-21 | the Cohn-Li mechanism is at its exact ceiling: provably exhausted "
               "in 20 and 21, dimension 19 closed at exactly Ho's 11948, and dimension 17 at its two-slot "
               "value; the middle dimension of that range left this table for the improved tier (the bent-coset hexagon). "
               "`verifications/closed/dim17-23-cohn-li-mechanism/` |")
    out.append("| 17, 19-24 | one construction, not eight: every Leech minimal vector's part in "
               "the 8 coordinates of an octad has norm^2 0, 8, 16 or 32, the multiplicity is "
               "CONSTANT on each of those four position shells (4320, 512, 32, 1), and hence "
               "tau(Lambda_{16+k}) = 4320 + 513*N_2(L_k) + 32*N_4(L_k) for L = A1, A2, A3, D4, "
               "D5, E6, E7, E8.  The records add a flat layer, which is EXACTLY 2048 in 20 and "
               "21 (Koenig on a regular bipartite Cayley graph) -- both are rebuilt there from "
               "the Golay code and checked pair by pair.  The one component not at a proved "
               "ceiling is the tier size, in [512, 533]. "
               "`verifications/closed/dim17-24-layer-identity/` |")
    # Derive this comparison from the current claims, never from the RESULTS.md that
    # this function is about to replace.  The previous exposure note used ranked(),
    # which read the old file and made regeneration depend on its prior contents.
    _chain96 = (1 << 37) + (1 << 32) + (1 << 21) + 192
    _claim96 = dict((d, v) for d, v, _, _ in claims)[96]
    _COMPARISON_NOTE = (
        "**Prior-code comparison in dimensions 92-96.** The published nonlinear parent "
        "corrects the earlier linear-code-only comparison. In 96D, the standard "
        "Edel-Rains-Sloane chain with that parent and the shipped classical auxiliary "
        "codes gives 2^37 + 2^32 + 2^21 + 192 = %s. The current construction exceeds "
        "that derived baseline by %s points. This is a construction-based LOWER bound, "
        "not an upper bound on what other inputs could achieve or a published tabulated "
        "kissing number. Provenance and both arithmetic replays are in "
        "`verifications/improved/dim88-96-z8-golay/`."
        % (gr(_chain96), gr(_claim96 - _chain96)))
    out.append("| 22, 23 | Lambda_22 and Lambda_23 are maximal spherical codes, and Leech "
               "level sets cap at exactly 93150. "
               "`verifications/closed/dim22-23-maximal-cross-sections/` |")
    out.append("| 24 | 196560 is the Leech lattice, and it is optimal (Odlyzko-Sloane, "
               "Levenshtein). |")
    out.append("")
    out.append("Dimensions 25 to 31 left this table on 2026-09-15, when dimension 28 became "
               "the last of them to be claimed. The cap model reproduces the historical Cohn snapshot "
               "*exactly* in 26, 28, 29, 30 and 31 --- that is what "
               "`verifications/improved/dim73-95-gamma72-caps/scripts/calibrate.py` checks --- "
               "and in each of those five a layer now beats the template that calibration "
               "validates.")
    out.append("")
    out.append(_COMPARISON_NOTE)
    out.append("")
    # No dimension in the table above may be one this repository CLAIMS.  It listed 64-69
    # while claiming 68 and 69, and briefly listed 93-95 while claiming all three, because
    # the exposure note was written as a row.  Parse the rows back and check.
    _nc_start = out.index("| dim(s) | why |")
    _nc = set()
    for _row in out[_nc_start + 2:]:
        if not _row.startswith('|'):
            break
        _spec = _row.split('|')[1]
        for _a, _b, _c in re.findall(r'(\d+)\s*-\s*(\d+)|(\d+)', _spec):
            if _c:
                _nc.add(int(_c))
            else:
                _nc |= set(range(int(_a), int(_b) + 1))
    _clash = sorted(_nc & {d for d, _v, _p, _h in claims})
    if _clash:
        bad("RESULTS.md's 'Not claimed' table lists dimensions that ARE claimed: %s"
            % runs(_clash))
    else:
        print("   'Not claimed' lists no dimension that is claimed")
    if not fail:
        io.open(os.path.join(HERE, 'RESULTS.md'), 'w',
                encoding='utf-8', newline='\n').write("\n".join(out) + "\n")
        print("wrote RESULTS.md")

sys.exit(1 if fail else 0)

