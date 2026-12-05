"""Large owner-block replacements with both restored roots and independent tails."""
import argparse
from collections import Counter
import json
from multiprocessing import get_context
from pathlib import Path
import numpy as np
from ortools.sat.python import cp_model
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components


def near(removed):
    a=np.flatnonzero(removed)
    j=np.concatenate([TR.indices[TR.indptr[k]:TR.indptr[k+1]] for k in a]) if len(a) else np.empty(0,'i4')
    return np.bincount(j,minlength=len(V))


def positive(a,b):
    return ((b==0)&(a>0)) | ((b>0)&((a>=0)|(2*b*b>a*a))) | ((b<0)&(a>0)&(a*a>2*b*b))


def window(i):
    rng=np.random.default_rng(CLI.seed+i)
    mode=0 if CLI.neutral or CLI.exterior or CLI.restore or CLI.simplex or CLI.axis else i%4
    star=SEEDS[i%len(SEEDS)] if mode!=0 else -1
    roots=np.empty(0,'i4')
    if CLI.restore:
        nn=min(len(REST),int(rng.choice([1,1,1,1,2,2,3,4,8])))
        roots=rng.choice(REST,nn,replace=False)
        initial=np.flatnonzero(np.isin(OWNER,roots).any(1))
        must_d=np.empty(0,'i4');must_o=np.empty(0,'i4')
    elif star>=0:
        must_d=SD[star,SD[star]>=0];must_o=SO[star,SO[star]>=0]
        initial=np.concatenate([AD.indices[AD.indptr[k]:AD.indptr[k+1]] for k in must_d])
        if np.intersect1d(initial,must_o).size:raise AssertionError('incompatible star')
    else:
        k=int(rng.choice(OUT if CLI.exterior else FACES if CLI.simplex else AXIS if CLI.axis else PIVOTS if CLI.neutral else RAD));must_d=np.array([k]);must_o=np.empty(0,'i4')
        initial=AD.indices[AD.indptr[k]:AD.indptr[k+1]]
    released=np.zeros(len(O),bool);released[initial]=True
    if CLI.axis:
        # Open overlapping algebraic junctions as blocks. The one-lift
        # blocker toll is large even after the axial head has been paid.
        for _ in range(i%9):
            q=near(released)[AXIS];u=DEG[AXIS]-q
            opt=np.flatnonzero((q>0)&(u>0)&(released.sum()+u<=CLI.max_rows))
            if not len(opt):break
            j=opt[np.argmax(q[opt]/(1+u[opt])+rng.random(len(opt))*.6)]
            k=AXIS[j];released[AD.indices[AD.indptr[k]:AD.indptr[k+1]]]=True
    if CLI.restore and i%3==0:
        sub=COMP[roots];sub=sub[COMPSIZE[sub]<=CLI.cycle_cap]
        released|=np.isin(COMP[OWNER[:,0]],sub)
    if CLI.exterior:
        partners=OUT[CHARGE[OUT]==CHARGE[must_d[0]]]
        for k in partners[rng.permutation(len(partners))[:5]]:
            released[AD.indices[AD.indptr[k]:AD.indptr[k+1]]]=True
    if mode in (1,3):
        # Open all owner cycles touched by the star, except abnormally large
        # components. Those are allowed to open a bounded neighborhood.
        cs=COMP[OWNER[initial].ravel()]
        cs=np.unique(cs[COMPSIZE[cs]<=CLI.cycle_cap])
        released|=np.isin(COMP[OWNER[:,0]],cs)
    target=max(int(released.sum()),int(rng.choice(CLI.sizes)))
    for r in range(25):
        if released.sum()>=target:break
        q=near(released)
        nxt=DEG-q
        opt=np.flatnonzero((q>0)&(nxt>0)&(nxt<=target-released.sum()))
        if not len(opt):break
        rate=q[opt]/(1+nxt[opt])+rng.random(len(opt))*.6
        k=opt[np.argmax(rate)]
        chosen=AD.indices[AD.indptr[k]:AD.indptr[k+1]]
        released[chosen]=True
    free=np.flatnonzero(released);ids=np.flatnonzero(near(released)==DEG)
    used=OWNER[~released].ravel(); restore=np.setdiff1d(np.unique(OWNER[released]),used)
    assert len(restore)<=len(free)
    if len(restore)+len(ids)<=1 or len(free)>CLI.max_rows or len(ids)>CLI.max_donors:
        return 'screen',len(free),len(ids),len(restore),None

    f=np.c_[NUM[ids],TN[ids]].astype('f')
    if SQ is None:
        b=f@f.T>64.*DEN[ids,None]*DEN[ids]
    else:
        s=SQ[ids].astype('f');bound=64*DEN[ids,None].astype('i8')*DEN[ids]
        u=(f@f.T+2*(s@s.T)).astype('i8')-bound
        v=(f[:,24:]@s.T+s@f[:,24:].T).astype('i8');b=positive(u,v)
    ei,ej=np.where(np.triu(b,1))
    mod=cp_model.CpModel()
    xv=[mod.NewBoolVar('') for _ in free]
    yv=[mod.NewBoolVar('') for _ in ids]
    rv={int(k):mod.NewBoolVar('') for k in restore}
    if CLI.restore:
        assert all(k in rv for k in roots)
        mod.Add(sum(rv[k] for k in roots)>=1)
    paid={int(k):mod.NewBoolVar('') for k in np.unique(CHARGE[ids]) if k>=0}
    mapper=np.zeros(len(O),dtype='i4')-1;mapper[free]=np.arange(len(free))
    for a,h in zip(ei,ej):mod.AddBoolOr([yv[a].Not(),yv[h].Not()])
    for j,k in enumerate(ids):
        old_block=AD.indices[AD.indptr[k]:AD.indptr[k+1]]
        terms=[xv[mapper[h]].Not() for h in old_block]
        terms.extend(rv[h].Not() for h in NE[k] if h in rv)
        if CHARGE[k]>=0:terms.append(paid[CHARGE[k]])
        if terms:mod.AddBoolAnd(terms).OnlyEnforceIf(yv[j])
    for j,k in enumerate(free):
        terms=[rv[h].Not() for h in OWNER[k] if h in rv]
        if terms:mod.AddBoolAnd(terms).OnlyEnforceIf(xv[j])
    if star>=0 and mode!=2:
        for k in must_d:
            at=np.searchsorted(ids,k);assert ids[at]==k
            mod.Add(yv[at]==1)
        for k in must_o:
            if mapper[k]>=0:mod.Add(xv[mapper[k]]==1)
    if CLI.neutral or CLI.exterior or CLI.simplex or CLI.axis:
        k=int(np.searchsorted(ids,must_d[0]));assert ids[k]==must_d[0]
        mod.Add(yv[k]==1)
    if CLI.exterior and CLI.exterior_degree>1:
        paid_owner=CHARGE[must_d[0]]
        mod.Add(sum(yv[j] for j in np.flatnonzero(CHARGE[ids]==paid_owner))>=CLI.exterior_degree)
    mod.Add(sum(xv)+sum(yv)+sum(rv.values())-sum(paid.values())>=len(free)+FEE+(not CLI.neutral))
    for v in xv:mod.AddHint(v,1)
    for v in yv+list(rv.values())+list(paid.values()):mod.AddHint(v,0)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=CLI.seconds
    solver.parameters.num_search_workers=1
    solver.parameters.random_seed=(CLI.seed+i)%2147483647
    out=solver.Solve(mod);sol=None
    if out in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        ini=np.array([k for k,v in zip(free,xv) if not solver.BooleanValue(v)],dtype='i4')
        new=np.array([k for k,v in zip(ids,yv) if solver.BooleanValue(v)],dtype='i4')
        rr=np.array([k for k,v in rv.items() if solver.BooleanValue(v)],dtype='i4')
        sol=(ini,new,rr)
    return solver.StatusName(out),len(free),len(ids),len(restore),sol


def main():
    global CLI, AD, TR, DEG, O, OWNER, V, TN, DEN, NE, SD, SO, SEEDS, COMP, COMPSIZE, RAD,PIVOTS,CHARGE,OUT,REST,NUM,FACES,SQ,FEE,AXIS
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('bank',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--trials',type=int,default=300);p.add_argument('--workers',type=int,default=12)
    p.add_argument('--max-rows',type=int,default=650);p.add_argument('--max-donors',type=int,default=2600)
    p.add_argument('--sizes',nargs='+',type=int,default=[90,150,240,360,540]);p.add_argument('--cycle-cap',type=int,default=16)
    p.add_argument('--seed',type=int,default=139761);p.add_argument('--seconds',type=float,default=2.)
    p.add_argument('--neutral',action='store_true');p.add_argument('--max-answers',type=int,default=1)
    p.add_argument('--exterior',action='store_true')
    p.add_argument('--exterior-degree',type=int,default=1)
    p.add_argument('--restore',type=Path)
    p.add_argument('--simplex',action='store_true')
    p.add_argument('--axis',action='store_true')
    p.add_argument('--axis-toll',type=int,default=200)
    CLI=p.parse_args();z=np.load(CLI.bank)
    O,OWNER,V,TN,DEN,NE,SD,SO=[z[k] for k in ('old','old_owners','body','tn','den','owners','donor_star','old_star')]
    NUM=z['numerators'] if 'numerators' in z.files else V*DEN[:,None]
    FACES=np.flatnonzero(z['simplex']) if 'simplex' in z.files else np.empty(0,'i4')
    SQ=z['sqrt'] if 'sqrt' in z.files else None
    FEE=int(z['fee']) if 'fee' in z.files else 0
    DEG=np.diff(z['ip']);AD=csr_matrix((np.ones(int(DEG.sum()),'i1'),z['data'],z['ip']),shape=(len(V),len(O)))
    AXIS=np.flatnonzero((DEG<=CLI.axis_toll)&SQ.any(1)) if SQ is not None else np.empty(0,'i4')
    if CLI.axis:assert len(AXIS)>0
    CHARGE=z['charge'] if 'charge' in z.files else np.full(len(V),-1,dtype='i4')
    REST=np.flatnonzero(np.isin(z['units'],np.load(CLI.restore)['owners'])) if CLI.restore else np.empty(0,'i4')
    OUT=np.flatnonzero((CHARGE>=0)&(DEG<=CLI.sizes[0]//3))
    if CLI.exterior:assert len(OUT)>0
    TR=AD.T.tocsr();n=len(z['root'])
    i,j=OWNER.T
    _,COMP=connected_components(csr_matrix((np.ones(len(i),'i1'),(i,j)),shape=(n,n)),directed=False)
    COMPSIZE=np.bincount(COMP)
    toll=np.array([len(np.unique(np.concatenate([AD.indices[AD.indptr[k]:AD.indptr[k+1]] for k in s if k>=0]))) for s in SD])
    vals=np.random.default_rng(CLI.seed).random(len(SD))
    SEEDS=np.lexsort((vals,toll));RAD=np.flatnonzero(DEN>1)
    if len(RAD)==0:RAD=np.flatnonzero(DEG<=14)
    def key(B):return np.ascontiguousarray(B,dtype='i1').view('V24').ravel()
    PIVOTS=np.flatnonzero((DEG<=10)&~np.isin(key(V),key(O[:,:24])))
    print(json.dumps(dict(stars=len(SD),minimum_star_toll=int(toll.min()),median_star_toll=float(np.median(toll)),
                          rational_pivots=len(RAD),donors=len(V))),flush=True)
    counts=Counter();tot=0;found=0
    with get_context('fork').Pool(CLI.workers) as pool:
        for result in pool.imap_unordered(window,range(CLI.trials),chunksize=1):
            st,p,q,r,sol=result;tot+=1;counts[st]+=1
            if tot%25==0:print(tot,st,p,q,r,dict(counts),flush=True)
            if sol is not None:
                path=CLI.output if CLI.max_answers==1 else CLI.output.with_name(f'{CLI.output.stem}_{found}.npz')
                np.savez_compressed(path,removed=sol[0],added=sol[1],restored=sol[2])
                fee=len(np.unique(CHARGE[sol[1]][CHARGE[sol[1]]>=0]))
                print('gain',len(sol[1])+len(sol[2])-len(sol[0])-fee-FEE,flush=True)
                found+=1
                if found==CLI.max_answers:pool.terminate();break
    print('completed',tot,dict(counts),flush=True)


if __name__=='__main__':main()
