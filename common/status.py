#!/usr/bin/env python3
"""What would have to change for each claim to improve.  The status column of RESULTS.md.

    from status import STATUS, LEGEND, status_for

READ THIS FIRST.  A status describes THIS PROJECT'S MECHANISM in that dimension.  None of them
says anything about tau(n) itself.  No matching upper bound is known in any dimension this
repository touches, so no claim here is known to be optimal -- "exhausted" means the idea is
finished, not the dimension.

The point of the column is that 65 dimensions collapse into seven actions:

  cosets      Larger compatible quotient codes or new gluing constructions can improve
              the Coxeter-Todd result; no construction ceiling is claimed.

  heads       Joint changes to body families and heads remain open. The current
              consistency replay inherits body populations; finite sampled
              searches do not establish a construction ceiling.

  exhausted   The mechanism provably cannot give more here.  Do not retry the idea; a
              different construction is needed.
  external    The value is a function of a PUBLISHED TABLE.  It improves the moment that table
              does, with no new mathematics -- so recheck it when the table moves.  Dimensions
              62 and 63 are here because the Edel-Rains-Sloane chain beats the cap
              construction's CEILING there, not merely the family it happens to have.
  classes     The direction side and the axis side are closed and only the class family is
              short of its ceiling.  Every dimension with this status improves TOGETHER when a
              better family of pairwise-disjoint classes is found, which is where the compute
              goes.
  lp-exact    The value is the EXACT OPTIMUM of the k-point programme for a k-tuple Gram
              whose determinant is at the Hermite floor: a rank-k sublattice of Gamma_72 has
              det >= (8/gamma_k)^k, with equality only for the densest rank-k lattice, and
              for k = 1..4 the attaining Gram (A_2, A_3, D_4) is exhibited.  The floor is a
              theorem.  Optimum, not merely a certificate: common/exact_vertex.py solves the
              dual vertex in rational arithmetic and verifies it over every column, and the
              numeric primal attains the same value, so nothing about this programme improves
              it.  That the lowest determinant gives the best bound is a MEASUREMENT across
              the Grams tried; the basis is not a variable at all, all sixteen k = 3
              presentations giving one answer.

The reasons are one line each and cite the script or section that establishes them.
"""
import os

from published import TAU

LEGEND = {
    'codes': 'larger input codes or different layer and section geometry can improve these explicit constructions',
    'cosets': 'larger phase codes, nearest subsets or improved compatible tail assignments remain open',
    'heads': 'joint body-family and head searches remain open; no construction ceiling is claimed',
    'exhausted': 'the mechanism cannot give more; a different construction is needed',
    'external': 'a function of a published table -- recheck when the table moves',
    'classes': 'larger class families or improved direction and pole codes can help',
    'lp-exact': 'the programme solved to its EXACT optimum, for a Gram at the Hermite determinant floor; only a larger k helps',
}

# The largest class actually shipped, and what it is worth against Caro-Wei.  This used to
# be the literal 2111; the greedy family was rebuilt on 2026-08-26 and the largest class
# became 2118, so the sentence described a class the repository no longer held.  It is read
# from the shipped size tables instead, and falls back to the values as of that date when the
# data directory is not present (a clean checkout of the paper alone).
_CW_G72, _CW_LEECH = 221, 11.3


def _g72_best():
    import array
    best = 0
    d = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'verifications',
                     'improved', 'dim73-95-gamma72-caps', 'data')
    for fn in ('class_sizes_32000.npy', 'class_sizes_gpu.npy', 'class_sizes_symmetry.npy'):
        f = os.path.join(d, fn)
        if not os.path.exists(f):
            continue
        import ast
        with open(f, 'rb') as fh:
            assert fh.read(6)[1:] == b'NUMPY'   # the magic, without the 0x93 byte
            major = ord(fh.read(1))
            fh.read(1)
            n = int.from_bytes(fh.read(2 if major == 1 else 4), 'little')
            h = ast.literal_eval(fh.read(n).decode('latin1').strip())
            a = array.array({'|i1': 'b', '<i2': 'h', '<i4': 'i', '<i8': 'q',
                             '<u2': 'H', '<u4': 'I', '<u8': 'Q'}[h['descr']])
            a.frombytes(fh.read())
        best = max(best, max(a))
    return best or 2118


def _axis_layers():
    """{k: poles} for the shipped axis layers, from the .npz headers -- stdlib only.

    Quoted here rather than computed, these numbers went stale twice in one day."""
    import zipfile
    out = {}
    d = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     'verifications', 'improved', 'dim73-95-gamma72-caps', 'data')
    for k in range(1, 24):
        # FIVE files can hold a layer at one k: from the record configuration of R^k,
        # from the same idea over Z[sqrt2], from a rotated copy of a Kappa section, and from
        # a rotated copy of the cap directions under either naming.  The largest is the one
        # the dimension ships, which is how final81-95.py chooses; reading only the rotated
        # file under-reports three of them, and the Kappa pattern was missing until
        # 2026-08-30, which hid k = 12 and 13 entirely.
        for nm in ('poles_rec_%d.npz' % k, 'poles_sqrt2_%d.npz' % k,
                   'poles_kap_%d.npz' % k,
                   'poles_rot_%d.npz' % k, 'poles_rot_k%d.npz' % k):
            f = os.path.join(d, nm)
            if not os.path.exists(f):
                continue
            try:
                with zipfile.ZipFile(f) as z:
                    with z.open('keep.npy') as h:
                        head = h.read(128)
                i = head.index(b'(') + 1
                out[k] = max(out.get(k, 0), int(head[i:head.index(b',', i)]))
            except Exception:
                pass
    return out


def _axis_facts():
    """(best layer, its k, the shell layer there, the k at which the layer reaches tau,
    the total shortfall below tau over every k that has a layer)

    The shortfall is what is left in the axis layers, and it is the figure the sentence
    below used to give as "a few tens of points".  It is 602, which is a few hundred -- so
    it is summed here rather than described."""
    lay = _axis_layers()
    if not lay:
        return 0, 0, 0, '', 0
    kbest = max(lay, key=lambda k: lay[k])
    shell = 0
    d = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                     'verifications', 'improved', 'dim73-95-gamma72-caps', 'data')
    for nm in ('poles_%d.npy' % kbest, 'poles_k%d.npy' % kbest):
        f = os.path.join(d, nm)
        if os.path.exists(f):
            with open(f, 'rb') as fh:
                import ast
                assert fh.read(6)[1:] == b'NUMPY'
                major = ord(fh.read(1))
                fh.read(1)
                n = int.from_bytes(fh.read(2 if major == 1 else 4), 'little')
                shell = 2 * ast.literal_eval(fh.read(n).decode('latin1').strip())['shape'][0]
    at = sorted(k for k in lay if k in TAU and lay[k] == TAU[k])
    short = sum(TAU[k] - lay[k] for k in lay if k in TAU and lay[k] < TAU[k])
    return (lay[kbest], kbest, shell, ', '.join('k = %d' % k for k in at) or 'no k', short)


_B = _g72_best()
_AX = _axis_facts()
_G72_BEST = (_B, _B / float(_CW_G72), 100.0 * (_CW_LEECH * _CW_G72 / float(_B) - 1.0))

REASON = {
    'exhausted-18': 'the bent-coset hexagon over odd BW16 is exactly at its ceiling: tier B <= 6*M6 '
                    'and M6 = 160 (the 512-word slot graph is isomorphic to the girth-5 graph whose '
                    'independence number 160 is CP-SAT-certified), so 8358 is the scheme maximum; poles, '
                    'family size and vector shapes are all pinned (verifications/improved/dim18-bent-hexagon/README.md)',

    'exhausted-25': 'no removal is ever shared (a theorem), so the count is 196560 + H + 2 + |E| '
                    'and only the head count H moves -- and H now has a computed CEILING.  A block is '
                    'exactly 552 heads, A(23,1/5), because it projects to a code at cosine 1/5 in R^23; '
                    'the block family caps at 971 over the WHOLE norm-6 shell of 16 773 120 leans, '
                    'attained by a four-lean block system with blocks 552 + 285 + 133 + 1; and the supplement '
                    'is the independence number of ONE explicit graph, on the 1188 heads admissible against '
                    'that core -- a COMPLETED enumeration over all 77 350 candidate owners, conflict '
                    'density 0.1538 -- which CP-SAT bounds by 89 (a receipt, not a constant: the '
                    'instance does not close and reruns gave 88 and 91).  With 2 poles and the non-lattice '
                    'equator point the whole construction stops at 196560 + 971 + 89 + 3 = 197623, and '
                    'the shipped H = 971 + 45 = 1016, giving 197579, is within 44 of that; more needs a '
                    'head outside the block-plus-supplement family (closed/dim25-construction-ceiling, '
                    'dim25-lens-heads/README)',
    'exhausted-26': 'the hexagon forces every head onto |x|^2 = 8/3 and onto the six edge midpoints, so the '
                    'layer is two head sets at cosine <= 1/4 cross-constrained at cosine 1/2; a zero-sum '
                    'triangle of norm-6 vectors gives 762 heads per side, its exact optimum, and the whole '
                    '24-cell of leans gives no more on a side in three solves, so 2 * 762 is where class '
                    'heads stop; interior heads cost >= 11 there (verify26.py; the note, section 8)',
    'exhausted-27': 'the cuboctahedron pins the twelve directions, four zero-sum triangles pairwise at '
                    '60 degrees, so the layer is four head sets at cosine <= 1/4 cross-constrained at '
                    'cosine 1/2; two coset triangles of norm-6 vectors give 2210 heads, within five '
                    'of the solver bound for that pool, and a third and fourth triangle add nothing '
                    'in an hour, four MUTUALLY ORTHOGONAL ones give 1334 and sequential extraction '
                    'with side 0 at its exact optimum 762 gives 1829: the four sides compete, and 4 x 762 '
                    'is a bound that forgets the cross-side threshold, not room.  The eight zero-sum triples give nothing over '
                    'the four of a partition: shares-a-direction is the cube graph Q3 on them, its '
                    'complement is 4-chromatic, so every eight-triple assignment maps into a '
                    'four-side one.  What was NOT exhausted is the SECOND layer -- a maximum '
                    '3-colourable induced subgraph on 3110 admissible owners, one condition on a line '
                    'and none across lines.  303 are now taken, 104 + 99 + 100, over the first layer '
                    'of 2095 class heads and 164 axial normals that B. Lindow obtained by '
                    're-optimising the three item types jointly; his own second layer on it was 291, '
                    'and 284 was the best over the earlier first layer.  NO ceiling is in hand: the '
                    '297 once recorded here was three times a REALISED single-line count, which '
                    'bounds alpha from below, and 303 refutes it.  '
                    'A fourteenth direction line +-(2/sqrt3)e3 clears the axis at 1.6330 < 2 and is '
                    'empty, and the rho = 2 layer at the axis holes is empty (verify27.py; the note, '
                    'section 8)',
    'classes-28': 'the published configuration is Ma et al. 2025, arXiv:2511.13391 (PackingStar); '
                  'over it, the equator (196 560) and the direction weight (16 = 8 zero-sum '
                  'triples partitioning the 24 directions of the 24-cell, which is K(4)) are at '
                  'their ceilings, and so is the LAYER.  The weight ceiling is a THEOREM and, '
                  'here alone in 28-31, an UNCONDITIONAL one: two owner classes sharing a '
                  'direction would meet at <u,u> <= 1 everywhere and so would be one class, so '
                  'the groups are disjoint; a group is pairwise at <= -1/2, so |sum z|^2 >= 0 caps '
                  'it at three; across groups it is <= 1/2; hence the union of the groups is a '
                  '60-degree code and w = 2t + q <= floor(2 tau(k)/3) = 16, attained -- and tau(4) '
                  '= 24 is PROVED where tau(5), tau(6) and tau(7) are only best known.  Its head is a norm-8 Leech vector, not '
                  'the norm-6 of every other layer in 25-31: at height sqrt2 the cap condition '
                  'needs <v/2,u> <= sqrt6 - sqrt2, which a norm-8 head meets at <u,v> <= 2 and a '
                  'norm-6 head cannot meet at all against D4\'s covering cosine 1/sqrt2.  A head '
                  'carries every direction w with <w,w> <= 0, so the eight +-e_k of R^4; two heads '
                  'share a direction iff <v,v> <= 0, so a frame and its negatives share all eight; '
                  'and 48 pairwise non-positive vectors in R^24 ARE a frame, so H <= 24 head lines '
                  'and 16H = 384 points is the maximum.  The axis falls from 24 to the 16 '
                  'half-vectors of the dual 24-cell, so the layer nets 16H - 8 = +376.  That axis '
                  'is MAXIMAL, exhaustively: a 17th point is a UNIT vector of the polytope cut out '
                  'by <a,a_i> <= 1/2, <a,z> <= sqrt3/2 and |<a,w>| <= 1/sqrt2, every right-hand '
                  'side is positive so the origin is interior, |a| is convex so its maximum is at '
                  'a VERTEX, and all 48 vertices have |a| <= 0.765 -- no unit vector exists at all '
                  '(ceilings.py; the control is that dropping any one of the 16 recovers it, and '
                  'nothing else).  What is left is only the class: +32 per extra LINE (weight 16, two points per weight '
                  'unit per line) against 248 realised and 425 by the Delsarte LP, and here the '
                  'class must additionally consist of type-B lines of shape (2^8, 0^16) in the '
                  'frame coordinates, which is what makes every owner meet every head at |<u,v>| '
                  '<= 2.  Such classes exist: the six tetrads of a sextet carry 24 mutually '
                  'orthogonal sign-lines forming one Leech frame, and in it the record 248-line '
                  'class is all type-B (verifications/improved/dim28-norm8-frame-layer/README.md)',
    'classes-29': 'the published configuration is Ma et al. 2025, arXiv:2511.13391 (PackingStar).  '
                  'Over it the equator (196 560), the direction weight (26 = 12 zero-sum triangles '
                  'plus 2 antipodal pairs) and the LAYER are at their ceilings.  The weight ceiling '
                  'is a THEOREM -- disjoint groups, at most three directions each, union a '
                  '60-degree code, so w = 2t + q <= floor(2 tau(k)/3) = 26 -- but a CONDITIONAL '
                  'one, since tau(5) = 40 is the best known and not a proved value: against the '
                  'proved tau(5) <= 44 the unconditional ceiling is 29, worth 1 488 points, and '
                  'reaching it needs a better 5-dimensional kissing number.  The layer is 480 = 48 frame '
                  'vectors x 10 cross-polytope directions, which is every head line of a Leech frame '
                  'on every direction a head can carry; nothing at height sqrt2 can be larger.  The '
                  'packing is exact: 14 pairwise disjoint classes of the full 248 lines.  Two things '
                  'move it.  (a) The class: +52 per extra LINE (weight 26, two points per weight unit '
                  'per line), against 248 realised and 425.45 by the Delsarte LP on the Leech line '
                  'scheme -- a Leech question, shared with dimensions 28, 30, 31, 49-61 and 73-95.  '
                  '(b) tau(5) itself, above.  The AXIS is not a lever: 32 of the published 40 '
                  'survive |<a,w>| <= 1/sqrt2 -- the 8 that die are at |<a,w>| = 1 EXACTLY, they lie '
                  'along a frame direction -- and those 32 are MAXIMAL exhaustively, not by '
                  'sampling: the admissible set is a polytope with the origin interior, |a| is '
                  'convex so its maximum is at a VERTEX, and all 114 vertices have |a| <= 0.7929, so '
                  'no unit vector can be added at all and no one-for-one swap opens it either '
                  '(ceilings.py 29).  Only a different 60-degree code of R^5 would change that '
                  '(research/collab2531/FINDINGS.md section 59; dim29-30-frame-layer/README.md)',
    'classes-30': 'the equator (196 560), the direction weight (48 = floor(2 x 72 / 3)) and the '
                  'LAYER are at their ceilings.  The weight ceiling is a THEOREM -- disjoint '
                  'groups, at most three directions each, union a 60-degree code, so '
                  'w = 2t + q <= floor(2 tau(k)/3) -- but a CONDITIONAL one, since tau(6) = 72 is '
                  'the best known and not a proved value: against the proved tau(6) <= 77 the '
                  'unconditional ceiling is 51, worth 1 488 points.  The layer is '
                  '576 = 48 frame vectors x 12 cross-polytope directions, every head line of a Leech '
                  'frame on every direction.  Two things move it.  (a) The class: +96 per extra LINE, '
                  'against 248 realised and 425.45 by the Delsarte LP -- the same Leech question as in '
                  'dimensions 28, 29, 31, 49-61 and 73-95.  The PACKING is CLOSED: the 24 classes are '
                  'pairwise disjoint and full, 24 x 248 = 5 952 owner lines, found by freezing a core of 12 '
                  'disjoint classes, building a pool of monomial images disjoint from the whole core, and '
                  'solving max-clique on that pool -- the coordinate descent it replaces was stuck at 5 941 '
                  '(research/collab2531/BRAINSTORM_2831.md).  (b) The axis is now 68 of 72, not the 48 the published axis kept.  A maximum '
                  '60-degree code in R^6 is a ROTATED E6 and the rotation is free: 45, 45 and 90 '
                  'degrees in the coordinate planes (0,1), (2,3), (3,5) keeps every coordinate in the '
                  '(a + b r2 + c r3 + d r6)/24 field the package already stores, and 68 of the 72 are '
                  'flat enough for the layer.  That 68 is MAXIMAL, and exhaustively so rather than '
                  'by the 6e6 samples first used: the admissible set is a polytope with the origin '
                  'interior, |a| is convex so its maximum is at a VERTEX, and all 202 vertices have '
                  '|a| <= 0.8165, so no unit vector can be added at all and no one-for-one swap '
                  'opens it either (ceilings.py 30).  The last 4 would need a different axis code '
                  'altogether.  So the levers are the class and tau(6) '
                  '(research/collab2531/BRAINSTORM_2831.md; dim29-30-frame-layer/README.md)',
    'classes-31': 'the equator (196 560), the direction weight (84 = floor(2 x 126 / 3)), the AXIS '
                  'and the LAYER are at their ceilings.  The weight ceiling is a THEOREM -- '
                  'disjoint groups, at most three directions each, union a 60-degree code, so '
                  'w = 2t + q <= floor(2 tau(k)/3) -- but a CONDITIONAL one, since tau(7) = 126 is '
                  'the best known and not a proved value: against the proved tau(7) <= 134 the '
                  'unconditional ceiling is 89, worth 2 480 points.  The axis of 118 is MAXIMAL '
                  'exhaustively: the admissible set is a polytope with the origin interior, |a| is '
                  'convex so its maximum is at a VERTEX, and all 1120 vertices have |a| <= 0.8660, '
                  'so no unit vector can be added at all (ceilings.py 31).  The layer is 672 = 48 frame vectors x '
                  '14 cross-polytope directions, every head line of a Leech frame on every direction, '
                  'and it deletes no equator point.  Two things move it.  (a) The class: +168 per extra '
                  'LINE, the largest per-line value of any dimension, against 248 realised and 425.45 '
                  'by the Delsarte LP -- the same Leech question as in dimensions 28, 29, 30, 49-61 and '
                  '73-95.  (b) The PACKING: the 42 classes carry 10 328 of the 10 416 lines that 42 full '
                  'classes would give, so closing the remaining 88 repeats is worth up to +352.  That '
                  'is a search, not an obstruction: two random monomial images are disjoint with '
                  'probability 0.4319 +- 0.0030 (0.4155 was measured with a biased sampler; see '
                  '145; re-measured independently over 40 000 uniform images at 0.4305 +- 0.0025), '
                  'so the random-graph clique number on the ~1e12 images is '
                  '2 ln(1e12)/ln(1/0.4319) = 66 and 42 is far below it.  What is closed is the shortcut -- no monomial element '
                  'acts on the type-B lines with order >= 42, and C_M24(7A) = C_7 x S_3, the order-42 '
                  'group that does exist, leaves only 92.7 per cent of the lines in a free orbit, so a '
                  '248-line transversal has probability 7e-9 x 7.6e-13.  Two NEIGHBOURHOODS are '
                  'now closed exhaustively rather than by a search stopping: the sign words, '
                  'where every one of the 861 exact pair tables reaches 0 somewhere but annealing '
                  'cannot leave 88; and the RE-SLOTTING, where one trio admits exactly 2016 '
                  'supports and 64512 x 8 / 2016 = 256 images realise each, so replacing every '
                  'class by each of its 256 same-support images over all 4096 sign words is 44 '
                  'million placements and zero improvements.  The collisions are also completely '
                  'named: every slot lies in a coset of one of the 30 extended Hamming codes of '
                  'its octad, a sign word moves the COSET and never the CODE, and the code is a '
                  'function of the class\'s TRIO -- it IS one of the 15 trios through that octad '
                  '-- so two classes there collide with probability 1/8 when the trios agree and '
                  'exactly 1/2 when they do not, and the 120 code pairs meeting in dimension 0, '
                  'where no sign word could separate them, never occur.  TWO of the 88 are '
                  'CERTIFIED unavoidable: the 15 codes at an octad are the points of a PG(3,2) '
                  'whose 35 lines are the 35 splits of the octad into two 4-sets, and for one '
                  'split the heavy classes it links must be 2-colourable, so an odd cycle -- a '
                  'triangle at octad 458 over classes 20, 22 and 28 -- forces a collision '
                  'costing |U n V| = 2 lines whatever the sign words.  The other 86 are search: '
                  'on octad coverage, bit budget, pair probability and code agreement alike, '
                  'five fresh builds match the shipped family and lose twice as many lines, and '
                  'a support set optimised for coverage EXACTLY over all 3795 x 2016 = 7 650 720 '
                  'of them reaches 1547 against this family\'s 1670 and realises 79 lines WORSE.  '
                  'Nor can a short class take a different line back: a 248-line class is '
                  'recovered from any 216 of its lines, so each short class is a subset of a '
                  'unique full one.  What is left is search depth '
                  '(research/collab2531/BRAINSTORM_2831.md section 9; '
                  'research/collab2531/dim31/{kappa31,reslot31,pg32}.py; '
                  'dim31-frame-layer/README.md)',
    'exhausted-38': 'BOTH layers are at their ceilings: the cap layer at 3 x 196 560 = '
                    '589 680 with the equator empty, and the axis layer at a full tau(14) = '
                    '1932, so the total 591 612 IS 3 tau(24) + tau(14) and this mechanism has '
                    'no slack left at all.  It read 1908 until 2026-08-27, when the axis '
                    'rotation was found by DESCENT on SO(14) rather than by sampling -- '
                    'sampling loses 56 on average and cannot get there, which is a '
                    'measurement, but "so it is not there" was not.  The one caveat is that '
                    'tau(14) = 1932 is the best KNOWN dimension-14 kissing number, not a '
                    'proven one, so improving dimension 14 improves this by the same amount '
                    'and nothing else does.  The construction was run in every dimension '
                    '32-40 and wins only here (dim38/README, scripts/axis_rotation.py)',
    'external-6263': 'the Edel-Rains-Sloane chain (n,15,2): level 0 is the sign code [62,26,16] '
                     'or [63,27,16] from codetables.de, levels 1 and 2 are built here and cite '
                     'nothing; the P_48 cap construction cannot reach even level 0 with ANY '
                     'class family -- its ceiling is 66075240 and 70543480 '
                     '(dim49-63-p48-caps/scripts/ceiling.py)',
    'external-96': 'the Edel-Rains-Sloane chain (96,24,6,1).  Level 0 is the sign code '
                   '[96,33,24] from codetables.de, and its 2^33 is two thirds of the total; '
                   'the support codes are the grid maps [24,9,12]_4 and RS[6,4,3]_16, the '
                   'latter built here.  It improves whenever any of those tables does.  The '
                   'Gamma_72 cap construction is not the rival: at k = 24 it reaches only '
                   '6 480 558 568, so 96 is out of its reach entirely, which is why this '
                   'package sits in closed/ (dim96-ers-takeover/)',
    'external-39': 'the Edel-Rains-Sloane chain evaluated with current constant-weight tables; '
                   'the whole +128 came from A(39,8,8) moving 3323 -> 3324, so it improves '
                   'whenever Brouwer\'s table does',
    'classes-p48': 'pointwise insertions and ownership rerouting enlarge the actual mother classes beyond subsets of the original images. Larger classes, broader candidate pools, joint reassignment and improved direction/pole codes remain possible. The shipped witnesses are finite lower bounds, not a construction or global optimum (verifications/improved/dim49-60-p48-pointwise-refill/README.md)',
    'classes-g72': ('the cap DIRECTIONS are at their ceiling -- the partition into zero-sum '
                   'triples is perfect where one exists, and three is the most a class line '
                   'can ever serve.  The class FAMILY is what moves, and it moved twice in '
                   'one session (KNOWLEDGE 90, 91): the class size %d is a factor %.1f over '
                   "Caro-Wei against the Leech lattice's 11.3, so matching that would be a "
                   'further %.0f%% on every one of these 23 dimensions.  The AXIS layer was '
                   'rebuilt on 2026-08-27 as a ROTATED COPY of the cap directions, which is a '
                   '60-degree code for free and only has to clear the 30-degree caps: at '
                   'k = %d it gives %d poles against the shell rule\'s %d, and it reaches '
                   'tau(k) exactly at %s.  What is left '
                   'there is the handful a rotation loses to the caps, and, where the cap set '
                   'has fewer than tau(k) vectors, the gap between the two -- %d points in '
                   'total, against a claim of 6.4e9, and 321 of them are the two the record '
                   'configuration of R^k cannot be carried into (k = 12 is given in floating '
                   'point by the data set, k = 13 differs from K_13 in Hasse invariant).  The '
                   'class family is the only thing that moves this group '
                   '(scripts/axis_rotate.py, scripts/axis_block.py, '
                   'scripts/verify_poles.py)') % (_G72_BEST + (_AX[1], _AX[0], _AX[2],
                                                               _AX[3], _AX[4])),
    'lp-exact-g72': 'the k-point programme solved to its EXACT optimum by '
                    'common/exact_vertex.py, which substitutes out the identifications and '
                    'solves the dual vertex in rational arithmetic rather than rounding a '
                    'float, so the value is the most this programme can certify: no basis, '
                    'dual or solver setting moves it, and all sixteen determinant-256 '
                    'presentations agree at k = 3.  The Gram determinant is at the Hermite '
                    'floor, which is a theorem, and the tuple is exhibited in Gamma_72.  That '
                    'the lowest determinant gives the best bound is measured across the k = 3 '
                    'table, not proved.  So only a larger k could help, and k = 5 extrapolates '
                    'below the floor (scripts/verify68.py, verify69.py, k4_gram_min_det.py, '
                    'presentation_invariance.py)',
}

STATUS = {}
for _d, _s, _r in ((18, 'exhausted', 'exhausted-18'),
                   (25, 'exhausted', 'exhausted-25'),
                   (26, 'exhausted', 'exhausted-26'),
                   (27, 'exhausted', 'exhausted-27'),
                   (28, 'classes', 'classes-28'),
                   (29, 'classes', 'classes-29'),
                   (30, 'classes', 'classes-30'),
                   (31, 'classes', 'classes-31'),
                   (38, 'exhausted', 'exhausted-38'),
                   (39, 'external', 'external-39')):
    STATUS[_d] = (_s, REASON[_r])
for _d in range(49, 62):
    STATUS[_d] = ('classes', REASON['classes-p48'])
for _d in (62, 63):
    STATUS[_d] = ('external', REASON['external-6263'])
for _d in (68, 69, 70, 71):
    STATUS[_d] = ('lp-exact', REASON['lp-exact-g72'])
for _d in range(73, 96):
    STATUS[_d] = ('classes', REASON['classes-g72'])
STATUS[96] = ('external', REASON['external-96'])
for _d in (36, 37):
    STATUS[_d] = ('cosets', 'exact Coxeter-Todd short shells and phase-orbit angles '
                  'replay in two representations; 37D adds partial latitude orbits. Larger refills remain open '
                  '(dim36-37-coxeter-todd/verify.py, completion/proof.md)')
for _d in range(41, 47):
    STATUS[_d] = ('heads',
                  'independently normalized P48n body families with rational heads and pure '
                  'head points; the latest angles and exact ranks replay, while populations '
                  'inherit the supplied tables and modular-form derivation. Larger coupled '
                  'family changes, partial families and new body models remain open; finite '
                  'search optima are not global ceilings. The partial-family 43D and '
                  'coordinated-motion 45D certificates are installed '
                  '(dim41-46-p48-heads/README.md, verify.py, POPULATIONS.txt)')

STATUS[44] = ('heads', 'scaled D4 section; the parent minimum, projected populations and class distances have exact replays (dim44-d4-section/verify.py)')

for _d in (41, 42, 43):
    STATUS[_d] = ('heads', 'all selected affine shells are freshly enumerated and all angles checked by short differences or direct products (dim41-43-affine-sections/verify.py)')


def runs(ds):
    """compress a dimension list into contiguous runs, e.g. [49..61, 73..95] -> "49-61, 73-95"

    'min-max' is wrong as soon as a status is not an interval, and the class statuses are not:
    they are 49-61 and 73-95, and printing "49-95" silently claims 62-72 as well."""
    out = []
    for d in sorted(ds):
        if out and d == out[-1][1] + 1:
            out[-1][1] = d
        else:
            out.append([d, d])
    return ', '.join('%d-%d' % (a, b) if b > a else str(a) for a, b in out)


def status_for(d):
    """(status, reason) for a dimension, or (None, None) if it has not been classified"""
    return STATUS.get(d, (None, None))


# The October constructions replace earlier mechanisms.
STATUS[28] = ('heads', 'joint even-head and auxiliary-layer selection over Li\'s odd Leech blocks; '
              'larger compatible pools and different joint selections remain open '
              '(dim28-joint-leech-layers/verify.py)')
for _d in (61, 62, 63, 66, 67, 68, 95, 96):
    STATUS[_d] = ('codes', 'explicit binary compression, central sections and enlarged support layers; '
                  'no unrestricted optimality or construction ceiling is claimed '
                  '(dim61-68-95-96-code-layers/verify.py)')
for _d in (64, 65):
    STATUS[_d] = ('codes', 'signed support augmentation with exact shared-check parity certificates; '
                  'larger compatible support families and larger owner classes remain open '
                  '(dim64-65-signed-parity/verify.py)')
for _d in range(73, 87):
    STATUS[_d] = ('cosets', 'nearest Gamma72 subsets and repaired group images; exact geometry and '
                  'the inherited nearestness certificates are replayed '
                  '(dim73-88-gamma72-cosets/verify.py)')


for _d in range(49, 61):
    STATUS[_d] = ('classes', 'the strongest prefix of the old 1400-class family or the October '
                  '577-image family over a 7783-line base; larger base classes, improved direction codes and different '
                  'disjoint families remain open (dim49-63-p48-caps/verify_october.py)')


for _d in (26, 27):
    STATUS[_d] = ('heads', 'shared midpoint replacements with exact coordinate certificates; '
                  'larger compatible groups and different tail assignments remain open '
                  '(dim26-27-midpoint-replacements/verify.py)')


for _d in (29, 30):
    STATUS[_d] = ('heads', 'shared midpoint replacements with D5/D6 inserted tails and pure D5/E6 roots; '
                  'larger compatible groups and nonuniform choices remain open '
                  '(dim29-30-midpoint-replacements/verify.py)')
STATUS[38] = ('heads', 'new latitude points and a compatible rational axis rotation; '
              'the earlier cap/axis ceilings do not close this enlarged family '
              '(dim38-latitude-extension/verify.py)')
STATUS[39] = ('codes', 'neutral support substitutions and shared root replacements; '
              'larger compatible patches and support codes remain open '
              '(dim39-root-replacements/verify.py)')
for _d in (77, 78, 79):
    STATUS[_d] = ('cosets', 'exact norm-ten moments, mixed tails and weighted-priority existence bounds; '
                  'different tail sets and stronger independence bounds remain open '
                  '(dim73-88-gamma72-cosets/verify_norm10.py)')


# Independently replayed 26 October constructions.
STATUS[25] = ('heads', 'critical-cluster replacement with 926 Leech circles and 247 rational points; complete independent exact proof; larger compatible families remain open (dim25-critical-cluster/verify.py)')
STATUS[31] = ('heads', 'shared midpoint replacements and dual E7 centres; exact coordinate replay; larger compatible families remain open (dim31-dual-centres/verify.py)')
STATUS[38] = ('heads', '768 triangular Hamming points replace 512 antipodal latitude points; two exact changed-pair replays (dim38-triangle-hamming/verify.py)')
STATUS[39] = ('codes', '32-element nonbinary sign orbits and retained sparse layers; two independent complete exact proofs; larger compatible orbit families remain open (dim39-deformed-orbits/verify.py)')
STATUS[40] = ('heads', 'alternate affine centre and thirteen individual short-shell points (dim40-affine-centre-refill/verify.py)')

for _d in (32, 33):
    STATUS[_d] = ('codes', 'signed octad replacements over the dense [32,17,8] code; larger signed support families remain open (dim32-35-signed-layers/verify.py)')
for _d in (34, 35):
    STATUS[_d] = ('heads', 'dense-code coset shifts with coordinated full-support heads and root deletions; larger compatible head families and different parities remain open (dim32-35-signed-layers/verify.py)')

# Published nonlinear Z8 parent and fully checked sections, 28 October 2026.
for _d in range(88, 97):
    STATUS[_d] = ('codes', 'nonlinear Z8 Golay parent, optimized zero/equal-row sections and support-adapted linear/nonlinear sign fibers; '
                  'different sections and larger compatible layers remain open '
                  '(dim88-96-z8-golay/verify.py)')

STATUS[27] = ('heads', 'quadratic E8/cuboctahedral normal-module replacement over PackingStar coordinates; full exact all-pairs replay; other tail geometries and coordinated core changes remain open (dim27-quadratic-normal-module/verify.py)')
STATUS[31] = ('heads', 'signed simplex normal-module exchange over PackingStar coordinates; complete exact all-pairs replay; larger modules and coordinated exchanges remain open (dim31-normal-module-exchange/verify.py)')
for _d in (26, 28, 29, 30):
    STATUS[_d] = ('heads', 'asymmetric normal-sector exchange over PackingStar coordinates; complete exact all-pairs replay without antipodality; larger candidate pools and core rerouting remain open (dim26-30-asymmetric-exchanges/verify.py)')

if __name__ == '__main__':
    print(__doc__)
    by = {}
    for d, (s, _r) in sorted(STATUS.items()):
        by.setdefault(s, []).append(d)
    for s in sorted(by):
        ds = by[s]
        print('  %-10s %2d dimensions  %-16s %s' % (s, len(ds), runs(ds), LEGEND[s]))

# Signed constant-weight tail orbits, independently checked 28 October 2026.
for _d in (82, 83, 84, 85, 87):
    STATUS[_d] = ('cosets', 'signed-tail orbit profiles and weighted-priority existence bounds; '
                  'different tail sets and stronger independence bounds remain open '
                  '(dim73-88-gamma72-cosets/verify_norm10.py)')

for _d in (27, 28, 29, 30, 31):
    STATUS[_d] = ('heads', 'joint core/auxiliary refills, reflected unions and corrected sextet isometries over the October 28 PackingStar release; full exact replay and direct-int64 insertion checks; broader geometry remains open (dim27-31-joint-refills/verify.py)')

# Explicit algebraic completions, independently replayed 4 November 2026.
for _d in (27,31):
    STATUS[_d] = ('heads', 'partial signed-orbit shared-deletion selection and an orthogonal sign cube; full explicit geometry and independent direct-integer changed pairs (dim27-31-algebraic-completion/verify.py)')

STATUS[35] = ('heads', 'seven octad switches and a signed-star exchange; the dense code and 12 heads are retained (dim35-octad-switches/verify.py)')

STATUS[34] = ('heads', 'four octad switches; exact signed interactions and full rank with unchanged rational heads (dim34-octad-switches/verify.py)')

STATUS[32] = ('codes', 'non-antipodal explicit signed octads on 29 supports; 1824 exceptional points with 380 unpaired, with broader supports and sign selections still open (dim32-35-signed-layers/nonantipodal32/replay.py)')

STATUS[33] = ('codes', 'two full-octad swaps and new signed star families; 370416 points with 500 unpaired (dim33-octad-switches/verify.py)')

# Complete latitude-contact exchange, independently replayed 8 November 2026.
STATUS[31] = ('heads', 'orthogonal four-for-eight latitude-to-midpoint exchange; two complete exact pair enumerations including integer-only checks without antipodal compression; broader layers remain open (dim31-latitude-contact-exchange/verify.py)')

# Three affine Gamma72 slices, independently verified 10 November 2026.
STATUS[70] = ('heads', 'three normalized affine slices of Gamma72 with an exact moment-dual population certificate; different offset unions and projections remain open, with no global-optimality claim (dim70-71-gamma72-cross-sections/affine70/verify.py)')


# Affine Gamma72 slice unions, independently verified 10 November 2026.
for _d in (68, 69):
    STATUS[_d] = ('heads', 'compatible affine Gamma72 slice unions with exhibited normals and independent exact population-dual proofs; larger offset unions and other projections remain open, without a global-optimality claim (dim68-69-gamma72-cross-sections/affine68_69/verify.py)')



# Finite normal-orientation averaging, independently verified 10 November 2026.
for _d in (68, 69):
    STATUS[_d] = ('heads', 'Weyl-averaged compatible affine Gamma72 unions with integral normal orientations and exact population duals; larger offset unions and other projections remain open, without a global-optimality claim (dim68-69-gamma72-cross-sections/weyl_averaged/verify.py)')

# Exact November 12 unions over the November 11 PackingStar coordinates.
for _d in (28, 29):
    STATUS[_d] = ('heads', 'corrected sextet unions over the November 11 release; full exact geometry and direct-integer changed pairs; new radii and coordinated changes remain open (dim28-29-november-sextets/verify.py)')

# Oriented Barnes-Wall module, independently checked 13 November 2026.
STATUS[30] = ('heads', 'oriented Barnes-Wall 14-dimensional module replaces 932 heads with 960 and preserves every external point; complete exact geometry and independent integer reconstruction; partial fibers and new geometries remain open (dim30-bw14-module/verify.py)')

# Ten-slice normal-coordinate compression, independently checked 13 November 2026.
STATUS[69] = ('heads', 'ten Gamma72 slices compressed from four normal coordinates to one rational-height coordinate; two exact moment-dual and geometry proofs, with published parent lattice inputs (dim69-gamma72-head-compression/verify.py)')

# Signed, non-antipodal P48 mother classes, independently checked 13 November 2026.
for _d in range(49, 61):
    STATUS[_d] = ('classes', 'signed P48 mother-class exchanges with individual ownership; complete finite class and tail checks, independent full seed proof, and published mother-shell inputs (dim49-60-p48-signed-refill/verify.py)')

# Exact continuation in dimensions 36-37 and 61-69, checked 13 November 2026.
for _d in (36, 37):
    STATUS[_d] = ('cosets', 'compatible Coxeter-Todd orbit exchange with fresh exact source and replacement geometry; larger simultaneous exchanges remain open (dim36-37-orbit-exchange/verify.py)')
for _d in range(61, 68):
    STATUS[_d] = ('codes', 'larger compatible support and sign families in shortened, compressed and extended code layers; exact finite replay; broader support and parity choices remain open (dim61-67-compatible-sign-families/verify.py)')
for _d in (68, 69):
    STATUS[_d] = ('heads', 'actual D7 normals strengthen D4 slice populations by nested orientation averaging and exact moment duals; two independent profile and geometry proofs, with published Gamma72 premises; other normal systems and geometries remain open (dim68-69-gamma72-extended-moments/verify.py)')

# Exact Leech–Sloane normal modules, independently checked 13 November 2026.
STATUS[30] = ('heads', '1356-point Leech-Sloane section with partial fibers; 1056 insertions and 964 deletions; complete exact geometry and independent integer reconstruction (dim30-leech-sloane-section/verify.py)')
STATUS[31] = ('heads', '2559-point subset of an oriented 2564-point Leech-Sloane module; 2219 insertions and 2078 deletions; complete exact geometry and independent integer reconstruction (dim31-leech-sloane-module/verify.py)')

# Joint design continuation, 13 November 2026.
STATUS[31] = ('heads', 'joint exact-cover design with exterior deletion optimization; 1004 insertions and 1003 deletions; full exact geometry and direct integer exchange (dim31-joint-design/verify.py)')

STATUS[31] = ('heads', 'annealed E8 orientation and full exterior deletion pricing; 2218 additions and 2052 removals; exact complete geometry (dim31-annealed-design/verify.py)')

STATUS[61] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim61-62-66-affine-reconstruction/verify.py)')

STATUS[62] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim61-62-66-affine-reconstruction/verify.py)')

STATUS[63] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim63-65-affine-reconstruction/verify.py)')

STATUS[64] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim63-65-affine-reconstruction/verify.py)')

STATUS[65] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim63-65-affine-reconstruction/verify.py)')

STATUS[66] = ('codes', 'affine sign-subcode reconstruction with exact affected geometry and independent replay (dim61-62-66-affine-reconstruction/verify.py)')

STATUS[29] = ('heads', 'exact projected-grid donor search and 14-for-11 exchange; whole-coordinate pair replay (dim29-even-grid-exchange/verify.py)')

STATUS[30] = ('heads', 'native partial transversal design, exact oriented module and source exchange, full final geometry (dim29-30-native-partial-design/verify.py)')

STATUS[26] = ('heads', 'ambient chamber and exterior Leech-guard exchange; exact ray geometry (dim26-ambient-guard-rebuild/verify.py)')

STATUS[27] = ('heads', 'E8 head-frame replacement: 238 additions and 216 removals from PackingStar 209862; complete exact geometry of all 209884 points (dim26-27-radical-orbits/verify.py)')

STATUS[30] = ('heads', 'exact unions of native-design, Barnes-Wall and joint-refill certificates; 52 additions and 20 removals, complete exact geometry of 248212 points (dim30-certificate-unions/verify.py)')
STATUS[30] = ('heads', 'four reflected unions and four auxiliary points give 248416; exact 456-for-391 exchange and all-pairs geometry (dim30-reflected-certificate-unions/verify.py)')

# 17 November finite construction continuation.
STATUS[71] = ('heads', 'four normalized slices from two Gamma72 shells; other sections remain open, no global optimality claim')
for _d in range(87,92):
    STATUS[_d] = ('codes', 'ternary QR48 fibers, exact compressed heads and sparse augmentation; parent minimum 15 is a published premise')

for _d in (91,92):
    STATUS[_d] = ('codes', 'direct signed-grid latitude layers with exact linear phase codes and independently checked outer membership; inherited published parent minima')

for _d in (93,94,95,96):
    STATUS[_d]=('codes','three crosspolytope alphabets with exact root-head compression and full inherited Z8 parent minimum replay; no global optimality claim')

for _d in (93,94,95,96):
    STATUS[_d]=('codes','three crosspolytope alphabets with E7 head sections and exact Reed-Solomon/root augmentation; full inherited parent replay')

for _d in (94,95):
    STATUS[_d]=('codes','E6 and mixed E7 head exchanges with exact Reed-Solomon/root augmentation; full inherited parent replay')

STATUS[92]=('codes','two Gray alphabets with D4 heads, independently enumerated shortened support/sign codes and compatible sparse layers')

for _d in (87,88,89):
    STATUS[_d]=('codes','compressed ternary fibers with nonlinear hexagonal phases and pure-head roots; exact union proof with inherited parent minima')

STATUS[92]=('codes','four-row partition heads with three crosspolytope alphabets and exact RS/root augmentation')

STATUS[70] = ('heads', 'D4-profile compression with anisotropic planar heads and independently replayed Gamma72 populations; other profiles and heads remain open; no global-optimality claim (dim70-gamma72-d4-planar-heads/verify.py)')

for _n in range(79,87):
    STATUS[_n] = ('heads', 'joint source moments, local triangle bounds and tail families can improve this existence construction; no optimality claim (dim79-86-norm10-triangle-layers/verify.py)')

STATUS[94] = ('codes', '68 Gram-dominated E6 heads with exact RS/root augmentation; full inherited parent minimum replay; no global-optimality claim (dim94-95-e6-e7-head-exchange/gram_dominated68/check.py)')

for _d in (88,89):
    STATUS[_d] = ('codes', 'twelve punctured Z8 prefix fibers; exact population, all pair types and full inherited parent replay; 89D by zero-coordinate embedding')

STATUS[89] = ('codes', 'thirteen Z8 fibers with opposite mixed latitudes and exact pointwise normalization; complete pair proof and inherited parent replay')

STATUS[36] = ('cosets', 'rebuilt 3669 phase cells over the 403704-point base; two exact coset replays (dim36-37-ct-cell-rebuild/verify.py)')
STATUS[37] = ('cosets', 'two-sided height-2 extension with 219 complete latitude cells over the rebuilt equator (dim36-37-ct-cell-rebuild/verify.py)')

STATUS[37] = ('codes', 'complete projected QR sign code, projective octads and roots (dim37-38-qr-merge/verify.py)')
STATUS[38] = ('codes', 'complete projected QR sign code, Lin octads and roots (dim37-38-qr-merge/verify.py)')

STATUS[36] = ('cosets', 'Individual Coxeter–Todd triangle switches and a repacked three-block phase layer (dim36-ct-triangle-refill/verify.py)')
STATUS[38] = ('codes', '31 QR fibres, ten octad switches and verified signed star/root trade (dim38-qr-octad-switches/verify.py)')

STATUS[37] = ('codes', '720 stars use 576 shared signed-root cuts and permit 2,432 more seven-site points; dense and octad layers retained (dim37-qr-shared-stars/verify.py)')

STATUS[37] = ('codes', '168 six-supports with 10,752 seven-site points; 144 removed marked roots (dim37-qr-radical-families/verify.py)')

STATUS[38] = ('codes', '31 complete affine fibres and a 144-star trade with 128 root deletions (dim38-qr-star-trades/verify.py)')

# Latest 39D construction, following the historical status entries.
STATUS[39] = ('codes', 'QR quotient fibres at five rational heads with exact sparse pruning; verified 774972 (dim39-qr-pentapolar/verify.py)')

STATUS[39] = ('codes', '84 QR quotient fibres with three-coordinate heads; exact sparse signs, 783468 points (dim39-qr-three-coordinate-heads/verify.py)')
STATUS[39] = ('codes', '84 QR fibres with simultaneous body permutation and exact octad parity; verified 783484 (dim39-qr-body-parity-783484/verify.py)')

STATUS[30] = ('heads', 'lifted Leech contact midpoints give 248506 by a 340-for-250 exchange (dim30-row-midpoint-packing/verify.py)')

STATUS[33] = ('codes', 'joint signed refill gives 370528 by selecting octad signs, stars and roots together (dim33-joint-signed-refill/verify.py)')

# 4 December: verified opposite-code matching and neutral tail recombination.
STATUS[29] = ('heads', 'frame exchanges verify 232515 points (dim29-30-frame-exchanges/verify.py)')
STATUS[30] = ('heads', 'frame exchanges verify 249336 points (dim29-30-frame-exchanges/verify.py)')
STATUS[31] = ('heads', 'quaternary frames give 251942 points with exact pair verification (dim28-31-quaternary-frames/verify.py)')

# Methods used by the current certificates in the December comparison.
STATUS[28] = ('heads', 'quaternary frames give 224656 points with exact pair verification (dim28-31-quaternary-frames/verify.py)')
STATUS[33] = ('heads', 'recentered dense antipodal pair split (dim33-recentered-dense-split/verify.py)')
STATUS[34] = ('heads', 'one dense antipodal pair split and 220 parity flips (dim34-dense-pair-split/verify.py)')
STATUS[35] = ('heads', 'eight joint dense pair splits on permuted coordinates with twelve re-signed heads and all stars and roots (dim35-dense-pair-splits/verify.py)')
STATUS[36] = ('cosets', 'block rotation and exact coordinate exchange (dim36-ct-rotation-exchange/verify.py)')
STATUS[37] = ('codes', 'QR phase repacking on a 12-flat (dim37-qr-flat-repack/verify.py)')
STATUS[38] = ('codes', 'four coupled octad exchanges with a signed star bank (dim38-joint-sparse-continuation/verify.py)')
STATUS[39] = ('codes', 'binary coset orthoplex lift (dim39-binary-orthoplex-cosets-834460/verify.cjs)')
STATUS[40] = ('codes', 'Projective octads and 4,096 additional sign vectors (dim38-40-projective-sign-layers/verify.py)')
STATUS[43] = ('heads', '119 complete families and 3,470 individual body points admit eight pure heads (dim41-43-affine-sections/verify.py)')
STATUS[45] = ('heads', 'P48m section with 56 full families, 33 tilted directions and a pole (dim45-p48m-partial-section/verify.py)')

for _d in range(49, 60):
    STATUS[_d] = ('classes', 'P48p shell, a class of 16,505 and joint assignments (dim49-59-p48-shell/verify.py)')
for _d in (89, 91, 92, 93):
    STATUS[_d] = ('heads', 'signed roots coupled to ordered triples of triality frames (dim89-96-heads-and-rows/verify.py)')
STATUS[90] = ('codes', 'simultaneous phase choices on marked QR words (dim89-96-heads-and-rows/verify.py)')
for _d in range(94, 97):
    STATUS[_d] = ('codes', 'mixed row selection followed by a six-site packing (dim89-96-heads-and-rows/verify.py)')

STATUS[41] = ('heads', 'Joint exchange of 2,923 neighbors (dim41-42-neighbor-exchanges/verify.py)')
STATUS[42] = ('heads', 'Joint fit of 18 short-body families (dim42-eighteen-families/verify.py)')
STATUS[43] = ('heads', 'Coupled displacements of 344,529 directions (dim43-coupled-displacements/verify.py)')
STATUS[44] = ('heads', '19 rays and a common rotation (dim43-45-wider-exchanges/verify.py)')
STATUS[45] = ('heads', 'A₃ section with nine jointly fitted groups (dim45-nine-movable-groups/verify.py)')

STATUS[25] = ('heads', 'Orbit replacement on the Leech shell (dim25-orbit-replacement/verify.py)')
STATUS[26] = ('heads', 'Guard exchanges and independent heights (dim25-31-leech-recombinations/verify.py)')
STATUS[27] = ('heads', 'Head exchanges and signed components (dim25-31-leech-recombinations/verify.py)')
STATUS[28] = ('heads', 'Signed exchanges and eight movable points (dim25-31-leech-recombinations/verify.py)')
STATUS[29] = ('heads', 'Sign orbits in a 13-dimensional section (dim29-sign-orbits/verify.py)')
STATUS[30] = ('heads', 'Joint block exchanges and antipodal completion of seven four-cycles (dim30-antipodal-exchange/verify.py)')
STATUS[31] = ('codes', 'Signed cycles in the E7 section (dim31-35-e8-signed-cycles/verify.py)')
STATUS[32] = ('codes', '531 extra four-root words and one trimmed triangle (dim32-e8-trimmed-triangle/verify.py)')
STATUS[33] = ('codes', 'Joint exchanges with one tail line (dim33-35-e8-joint-exchanges/verify.py)')
STATUS[34] = ('codes', 'Root and tail sign constraints (dim31-35-e8-signed-cycles/verify.py)')
STATUS[35] = ('codes', 'Signed cycles with six tail lines (dim31-35-e8-signed-cycles/verify.py)')
STATUS[36] = ('codes', 'Four E8 blocks with independent triangle choices on each heavy line (dim36-e8-line-exchange/verify.py)')
STATUS[37] = ('codes', 'Seventeen tail lines, 2,570 full octads and three half octads (dim37-orthogonal-tails/verify.py)')
STATUS[38] = ('codes', 'Centered square over 40 shortened QR48 translates (dim38-39-linked-qr48/verify.py)')
STATUS[39] = ('codes', 'Double circulant with 552 dense contacts per added point (dim38-39-linked-qr48/verify.py)')

for _d in range(77, 86):
    STATUS[_d] = ('cosets', 'Reassign the 338 shifts and optimize signs of Leech blocks (dim77-85-gamma72-rebuilt/verify.py)')

for _d in range(77, 85):
    STATUS[_d] = ('cosets', 'Select more compatible Leech triples on nearby tails (dim77-84-gamma72-extra-triples/verify.py)')

for _d in range(59, 69):
    STATUS[_d] = ('codes', 'Exchange supports and reassign shared parity checks (dim59-68-sign-exchanges/verify.py)')

for _d in (86, 87, 88, 90):
    STATUS[_d] = ('codes', 'Ternary phases and outer supports (dim86-90-ternary-phases/verify.py)')

STATUS[94] = ('codes', 'All 72 E6 heads and the inherited sparse layers (dim94-e6-transversal/verify.py)')

for _d in (95, 96):
    STATUS[_d] = ('codes', 'Parity checks for the signed dodecacode (dim94-96-dodecacode-parity/verify.py)')

for _d in (89, 91, 92, 93):
    STATUS[_d] = ('codes', 'Punctured axes and Julin sign projections (dim89-93-julin-projections/verify.py)')
