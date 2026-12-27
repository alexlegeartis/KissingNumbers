"""Independent exact verification of the specified sparse split-lift witness.

No search, shell enumeration, imports of campaign code, or public extra fields.
All numerical matrix arithmetic is signed int64 after explicit range checks.
"""
import os
for variable in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS', 'BLIS_NUM_THREADS'):
    os.environ[variable] = '1'
import hashlib
import json
import time
from datetime import datetime, timezone
from pathlib import Path
from fractions import Fraction as F
import argparse
import io
import numpy as np

HERE = Path(__file__).resolve().parent
WITNESS_SHA = '8c73ca997f67276d72264b837a402f50ad9fb5e6e0c0b8eabc8d8036ddde0fce'
GRAM_FILE_SHA = '01a5d107e4424092e5300e201592aaff62804ee27eeb1d23b6e516249897d3e1'

def require(condition, message):
    if not condition:
        raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def integral(a, shape=None, limit=64):
    a = np.asarray(a)
    require(a.dtype.kind in 'iu', 'noninteger array')
    require(shape is None or a.shape == shape, 'array shape')
    require(not a.size or (int(a.min()) >= -limit and int(a.max()) <= limit), 'array range')
    return a.astype(np.int64)

def norm_six(a, gram):
    require(np.all(np.sum((a @ gram) * a, axis=1) == 6), 'head norm not six')

def cap_two(a, gram):
    """Check each strict lower-triangle pair once, with <=128-row blocks."""
    norm_six(a, gram)
    total = 0
    maximum = -6
    for start in range(0, len(a), 128):
        end = min(start + 128, len(a))
        p = (a[start:end] @ gram) @ a[:end].T
        for offset in range(end - start):
            prior = start + offset
            if prior:
                maximum = max(maximum, int(p[offset, :prior].max()))
                require(np.all(p[offset, :prior] <= 2), 'class cap violation')
                total += prior
    require(total == len(a) * (len(a)-1)//2, 'pair coverage')
    return {'pairs': total, 'maximum': maximum}

def packed(a):
    require(a.ndim==2 and a.shape[1]==48, 'packing shape')
    require(not a.size or (int(a.min())>=-127 and int(a.max())<=127), 'packing overflow')
    return [row.tobytes() for row in a.astype('i1')]

def tails_valid(tails, metric, dimension, lines):
    require(np.array_equal(metric, np.eye(dimension, dtype=np.int64)), 'unexpected tail metric')
    require(tails.shape == (lines, dimension), 'tail shape')
    h = tails @ metric @ tails.T
    require(np.all(np.diag(h) == 2), 'tail norm')
    mask = ~np.eye(lines, dtype=bool)
    require(np.all(np.abs(h[mask]) <= 1), 'tail separation')
    # The identity metric proves positive definiteness without numerical tests.

def expect_failure(f):
    try:
        f()
    except ValueError:
        return True
    raise AssertionError('negative control accepted')

PARENT=HERE.parent/'signed_20261226'
COMPARATORS={49:52432464,50:52465392,51:52514772,52:52613431,
             53:52744738,54:53006555,55:53445426,56:54359819}

def rank(rows):
    basis={}
    for row in rows:
        a=[F(int(x)) for x in row]
        for pivot,b in sorted(basis.items()):
            if a[pivot]:
                scale=a[pivot]; a=[v-scale*w for v,w in zip(a,b)]
        j=next((i for i,x in enumerate(a) if x),None)
        if j is not None:
            scale=a[j]; basis[j]=[v/scale for v in a]
    return len(basis)

def sign(x): return (x>0)-(x<0)

def sign_surd(a,b,q):
    """Exact sign of rational a+b*sqrt(q), q>=0."""
    a,b,q=F(a),F(b),F(q)
    require(q>=0,'negative radicand')
    if not b or not q: return sign(a)
    if not a: return sign(b)
    if sign(a)==sign(b): return sign(a)
    return sign(a)*sign(a*a-b*b*q)

def sign_two(u,r,v,s,c):
    """Exact sign of u*sqrt(r)+v*sqrt(s)-c.
    Set L=u*sqrt(r)-c,R=-v*sqrt(s). Equal signs permit comparing
    squares; sign(L-R)=sign(L)*sign(L^2-R^2).
    """
    u,r,v,s,c=map(F,(u,r,v,s,c))
    require(r>=0 and s>=0,'negative radicand')
    left=sign_surd(-c,u,r); right=-sign(v) if s else 0
    if left!=right: return sign(left-right)
    if not left: return 0
    return left*sign_surd(u*u*r+c*c-v*v*s,-2*c*u,r)

def tail_separation(t,m,n):
    h=t@m@t.T; mask=~np.eye(len(t),dtype=bool)
    require(np.all(np.diag(h)==n),'tail norm')
    require(np.all(2*np.abs(h[mask])<=n),'tail separation')

def tail_data(z,d):
    k=str(d)+'_'
    if d<=53:
        t=integral(z[k+'tail_lines']); m=integral(z[k+'tail_metric']); n=2
        require(t.ndim==2 and t.shape[1]==d-48 and m.shape==(d-48,d-48),'tail shape')
        expected={49:[[2]],50:[[2,1],[1,2]]}.get(d,np.eye(d-48,dtype=np.int64))
        require(np.array_equal(m,expected),'tail metric')
    else:
        t=integral(z[k+'a']); b=integral(z[k+'b']); n=8
        require(t.ndim==2 and t.shape[1]==8 and b.shape==t.shape,'tail shape')
        require(np.all(b==0) and np.array_equal(z[k+'w'],np.ones(8,dtype=np.int64)),'weighted tails unsupported')
        require(int(z[k+'r'])==0 and int(z[k+'n'])==8,'tail convention')
        require(np.array_equal(z[k+'lines'],np.arange(len(t))),'line indices')
        m=np.eye(8,dtype=np.int64)
    tail_separation(t,m,n)
    require(rank(t)==d-48,'tail rank')
    return t,m,n

def literal(a):
    if a==[]: return np.empty((0,48),dtype=np.int64)
    return integral(a,(len(a),48))

def parse_edits(entries,k,n):
    require(isinstance(entries,list),'edits list')
    deleted=[set() for _ in range(k)]; additions=[[] for _ in range(k)]
    for entry in entries:
        require(isinstance(entry,list) and len(entry)==3,'edit shape')
        j,indices,rows=entry
        require(type(j) is int and 0<=j<k,'image index')
        require(isinstance(indices,list) and isinstance(rows,list),'edit list fields')
        for i in indices:
            require(type(i) is int and 0<=i<n and i not in deleted[j],'removal index')
            deleted[j].add(i)
        additions[j].extend(literal(rows).tolist())
    return deleted,[literal(a) for a in additions]

def exceptional(z,g,d,t):
    prefix=str(d)+'_'
    names=[k[len(prefix):-5] for k in z.files if k.startswith(prefix) and k.endswith('_head')]
    require(names=={54:['minuscule'],55:['tetrahedral']}[d],'unexpected exceptional families')
    name=prefix+names[0]
    h=integral(z[name+'_head']); q=integral(z[name+'_z'])
    A=F(*map(int,z[name+'_a'])); B=F(*map(int,z[name+'_b']))
    require(A>0 and A<=1 and B>0,'exceptional coefficients')
    require(h.ndim==2 and h.shape[1]==48 and q.shape==(len(h),8),'exceptional shape')
    norm_six(h,g)
    # Unit points (sqrt(A/6)*h,sqrt(B)*z); norm-six points
    # (sqrt(A)*h,sqrt(6B)*z). Both coefficients are interpreted exactly.
    require(all(A+B*int(v)==1 for v in np.sum(q*q,axis=1)),'exceptional norm')
    require(rank(np.vstack((t,q)))==d-48,'exceptional tail span')
    require(len(set(map(tuple,np.hstack((h,q)).tolist())))==len(h),'exceptional duplicate')
    den=int(np.lcm(A.denominator,(6*B).denominator))
    acoef=int(A*den); bcoef=int(6*B*den)
    p=acoef*(h@g@h.T)+bcoef*(q@q.T)
    require(np.all(np.diag(p)==6*den),'exceptional diagonal')
    ii,jj=np.tril_indices(len(h),-1)
    require(np.all(p[ii,jj]<=3*den),'exceptional pair violation')
    pure=integral(z[prefix+'pure'])
    require(pure.shape==(2*len(t),8),'pure shape')
    require(set(map(tuple,pure.tolist()))==set(map(tuple,np.vstack((t,-t)).tolist())),'pure not +/- lines')
    # Pure coefficient sqrt(3)/2, exceptional tail coefficient sqrt(6B).
    maxpure=int(np.max(np.abs(q@pure.T)))
    require(F(9,2)*B*maxpure*maxpure<=9,'exceptional pure violation')
    reserved=integral(z[prefix+'reserved']); retired=integral(z[prefix+'retired'])
    require(reserved.ndim==2 and reserved.shape[1]==48 and retired.ndim==2 and retired.shape[1]==48,'reservation shape')
    norm_six(reserved,g); norm_six(retired,g)
    rs=set(packed(reserved)); rt=set(packed(retired))
    require(len(rs)==len(reserved) and len(rt)==len(retired),'duplicate reservation/retirement')
    require(set(packed(h))<=rt,'exceptional head remains equatorial')
    unique,inverse=np.unique(h,axis=0,return_inverse=True)
    return dict(h=h,q=q,A=A,B=B,unique=unique,inverse=inverse,reserved=rs,retired=rt,
                pair_checks=len(ii),pure_checks=len(q)*len(pure),family=names[0])

def exceptional_ordinary(ex,heads,g,tail):
    if not len(heads): return 0
    # Each exceptional head's tail product is constant along an ordinary
    # line. Maximizing its head product therefore covers every ordinary head.
    maxima=np.full(len(ex['unique']),-2**60,dtype=np.int64)
    for lo in range(0,len(heads),1024):
        p=(ex['unique']@g)@heads[lo:lo+1024].T
        maxima=np.maximum(maxima,p.max(axis=1))
    headmax=maxima[ex['inverse']]; tailabs=np.abs(ex['q']@tail)
    for h,q in zip(headmax,tailabs):
        require(sign_two(int(h),F(3,4)*ex['A'],int(q),F(9,8)*ex['B'],3)<=0,
                'exceptional ordinary violation')
    return len(ex['h'])*len(heads)*2

def dimension(z,g,x,d,entries):
    ts=integral(z[str(d)+'_T']); k=len(ts)
    require(ts.shape==(k,48,48),'isometry shape')
    t,m,n=tail_data(z,d); require(len(t)==k,'line count')
    deleted,added=parse_edits(entries,k,len(x))
    ex=exceptional(z,g,d,t) if d in (54,55) else None
    banned=ex['reserved']|ex['retired'] if ex else set()
    seen=set(); kept=[]; duplicates=0; bans=0
    # Signed byte keys have checked range; masks use one byte per occurrence.
    # At 56D the raw count is 120*16462, less than two million heads.
    for j,T in enumerate(ts):
        require(np.array_equal(T@g@T.T,g),'nonisometry')
        mask=np.zeros(len(x),dtype=bool)
        for i,key in enumerate(packed(x@T)):
            if i in deleted[j]: continue
            if key in banned: bans+=1
            elif key in seen: duplicates+=1
            else: seen.add(key); mask[i]=True
        kept.append(mask)
    original=len(seen); pair_checks=0; new=0; epairs=0
    for j,a in enumerate(added):
        norm_six(a,g)
        cross=(a@g)@x[kept[j]].T
        require(np.all(cross<=2),'addition versus retained violation')
        pair_checks+=cross.size+cap_two(a,g)['pairs']
        for key in packed(a@ts[j]):
            require(key not in seen and key not in banned,'addition collision/reservation')
            seen.add(key); new+=1
        if ex:
            epairs+=exceptional_ordinary(ex,x[kept[j]]@ts[j],g,t[j])
            epairs+=exceptional_ordinary(ex,a@ts[j],g,t[j])
    retired=len(ex['retired']) if ex else 0; extras=len(ex['h']) if ex else 0
    count=52416000+len(seen)-retired+2*k+extras
    return dict(count=count,comparator=COMPARATORS[d],gain=count-COMPARATORS[d],
        strict_improvement=count>COMPARATORS[d],signed_heads=len(seen),
        original_retained_heads=original,added_heads=new,tail_lines=k,tail_rank=d-48,
        pure_points=2*k,exceptional_points=extras,equatorial_retirements=retired,
        reservations=len(ex['reserved']) if ex else 0,removed_occurrences=sum(map(len,deleted)),
        duplicate_occurrences=duplicates,banned_occurrences=bans,addition_pair_checks=int(pair_checks),
        exceptional_ordinary_pair_checks=epairs,exceptional_pair_checks=ex['pair_checks'] if ex else 0,
        exceptional_pure_pair_checks=ex['pure_checks'] if ex else 0,
        exact_isometries=k,addition_collisions=0)

def run(expected):
    started=time.monotonic()
    raw=(PARENT/'kr.npz').read_bytes(); gramraw=(PARENT/'p48p_gram.npy').read_bytes()
    joint=(HERE/'joint.json').read_bytes()
    require(hashlib.sha256(raw).hexdigest()==WITNESS_SHA,'witness hash')
    require(hashlib.sha256(gramraw).hexdigest()==GRAM_FILE_SHA,'Gram hash')
    require(hashlib.sha256(joint).hexdigest()==expected,'joint hash')
    z=np.load(io.BytesIO(raw),allow_pickle=False); g=integral(z['gram'],(48,48)); x=integral(z['local'])
    require(np.array_equal(g,np.load(io.BytesIO(gramraw),allow_pickle=False)),'Gram mismatch')
    require(np.array_equal(g,g.T),'nonsymmetric Gram')
    require(x.ndim==2 and x.shape[1]==48 and len(x)>0,'class shape')
    # Raw integer entries <=64; triple products <=48^2*64^3=603979776.
    # Transformed heads are signed-byte bounded before use. Exceptional
    # coefficients and surd comparisons use exact rational arithmetic.
    baseline=cap_two(x,g); edits=json.loads(joint)
    require(isinstance(edits,dict) and edits,'empty joint mapping')
    require(all(k in {str(d) for d in COMPARATORS} for k in edits),'dimension keys')
    controls=dict(duplicate_pair_rejected=expect_failure(lambda:cap_two(x[[0,0]],g)),
        float_rejected=expect_failure(lambda:integral(np.ones((1,48)))),
        antipodal_allowed=cap_two(np.stack((x[0],-x[0])),g)['maximum']==-6,
        packing_overflow_rejected=expect_failure(lambda:packed(np.full((1,48),128))),
        zero_norm_rejected=expect_failure(lambda:norm_six(np.zeros((1,48),dtype=np.int64),g)),
        duplicate_removal_rejected=expect_failure(lambda:parse_edits([[0,[0,0],[]]],1,len(x))),
        wrong_isometry_rejected=expect_failure(lambda:require(np.array_equal(4*g,g),'nonisometry')),
        rank_degeneracy=rank([[1,0],[2,0]])==1,
        radical_boundary=sign_two(1,2,1,2,0)==1 and sign_two(1,2,-1,2,0)==0,
        radical_negative=sign_two(-10,2,1,3,3)==-1,
        radical_rational=sign_two(3,F(1,4),2,F(9,16),3)==0,
        radical_violation=sign_two(3,F(1,4),3,F(9,16),3)==1)
    result={}
    for key in sorted(edits,key=int):
        d=int(key); t,m,n=tail_data(z,d)
        controls['duplicate_tail_rejected_'+key]=(len(t)==1 or expect_failure(
            lambda:tail_separation(np.repeat(t[:1],len(t),axis=0),m,n)))
        result[key]=dimension(z,g,x,d,edits[key])
    require(all(controls.values()),'negative control failure')
    return dict(status='SCOPED_ACCEPT',created_utc=datetime.now(timezone.utc).isoformat(),
        elapsed_seconds=time.monotonic()-started,witness_sha256=hashlib.sha256(raw).hexdigest(),
        gram_sha256=hashlib.sha256(gramraw).hexdigest(),joint_sha256=hashlib.sha256(joint).hexdigest(),
        verifier_sha256=sha(Path(__file__)),shared_class=baseline,controls=controls,dimensions=result,
        inherited_facts=['Archival Gram is positive definite.','Integral lattice minimum squared norm six.',
                        'Complete norm-six shell has exactly 52416000 vectors.'],
        coverage=['Ordinary split removes each distinct selected shell head and inserts both tail signs.',
            'All ordinary norms are six. In 49--53 tail norm two uses coefficients sqrt(3)/2 on both head and tail.',
            'In 54--56 tail norm eight uses head sqrt(3)/2 and tail sqrt(3)/4; pure tail sqrt(3)/2.',
            'Remaining shell pairs use lattice minimum; equator/ordinary distinct heads give <=3*sqrt(3)/2<3.',
            'Same-head opposite tails give three; same-line distinct heads use cap two; different lines use global head distinctness and exact tail separation.',
            'Ordinary/pure and pure/pure inequalities follow from checked tail norms and separation.',
            'Exceptional convention is (sqrt(A)*h,sqrt(6B)*z) at norm six; norm and every exceptional pair checked exactly.',
            'Exceptional heads are retired; equatorial products <=3*sqrt(A)<=3.',
            'Every exceptional/ordinary pair is bounded by checked linewise head maxima plus both tail signs, using exact quadratic-surd signs.',
            'Every exceptional/pure pair is checked by rational squaring, justified by both pure signs.',
            'Exact ordinary and combined exceptional tail rank certifies the claimed dimension.',
            'Norm six and off-diagonal products <=3 certify distinctness of all final points.'],
        scope='Exact constructions only; supplied comparator priority needs separate review. 56D omits public exceptions/reservations/retirements; 54D and 55D retain them.')

if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('--joint-sha256',default='5c8a756e695e6abee34d0db2527f93d0d5259234d9c73de061f25f3a15248f63')
    parser.add_argument('--save',action='store_true')
    args=parser.parse_args()
    if args.save: require(not (HERE/'exact.json').exists(),'receipt already exists')
    try: receipt=run(args.joint_sha256)
    except Exception as exc:
        print(json.dumps(dict(status='REJECT_OR_ERROR',reason=repr(exc)),indent=2)); raise
    serialized=json.dumps(receipt,indent=2)+'\n'
    if args.save:
        with (HERE/'exact.json').open('x',encoding='utf-8') as f: f.write(serialized)
    print(serialized,end='')


