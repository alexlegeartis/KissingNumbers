"""Optimize signed insertions and count each Leech owner at its actual cost."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from ortools.sat.python import cp_model


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bank',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--workers',type=int,default=12)
    parser.add_argument('--seconds',type=int,default=120)
    parser.add_argument('--strict',action='store_true')
    args=parser.parse_args()
    D=json.loads(args.bank.read_text())
    m=cp_model.CpModel()
    x=[m.NewBoolVar(f'add{i}') for i in range(len(D['root']))]
    old=sorted(set(j for e in D['block'] for j in e) |
               set(j for e in D['incidence'].values() for j in e))
    y={i:m.NewBoolVar(f'remove{i}') for i in old}
    for i,c in enumerate(D['block']):
        for j in c:
            m.AddImplication(x[i],y[j])
    r=defaultdict(list)
    for i,e in enumerate(D['root']):
        for j in e:
            r[j].append(x[i])
    paid=[]
    refunded=[]
    occupied=set(D['occupied'])
    for j,c in r.items():
        if j in occupied:
            continue
        v=m.NewBoolVar(f'pay{j}')
        m.AddMaxEquality(v,c)
        paid.append(v)
    for j,c in D['incidence'].items():
        v=m.NewBoolVar(f'refund{j}')
        for k in c:
            m.AddImplication(v,y[k])
        for z in r[int(j)]:
            m.AddBoolOr([z.Not(),v.Not()])
        refunded.append((int(j),v))
    for i,j in zip(*D['incompatible']):
        m.AddBoolOr([x[i].Not(),x[j].Not()])
    scale=len(x)+1
    net=sum(x)-sum(y.values())-sum(paid)+sum(v for _,v in refunded)
    if args.strict:
        m.Add(net>=1)
    else:
        m.Maximize(scale*net+sum(x))
    for v in x+list(y.values())+paid+[v for _,v in refunded]:
        m.AddHint(v,0)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=args.seconds
    solver.parameters.num_search_workers=args.workers
    status=solver.Solve(m)
    print(solver.StatusName(status),solver.ObjectiveValue(),solver.BestObjectiveBound(),flush=True)
    args.output.write_text(json.dumps(dict(status=solver.StatusName(status))))
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        chosen=[D['selection'][i] for i,v in enumerate(x) if solver.Value(v)]
        removed=[i for i,v in y.items() if solver.Value(v)]
        refund=[i for i,v in refunded if solver.Value(v)]
        P=sum(solver.Value(v) for v in paid)
        gain=len(chosen)-len(removed)+len(refund)-P
        print('gain',gain,'added',len(chosen),'removed',len(removed),'paid',P,'refund',len(refund),flush=True)
        args.output.write_text(json.dumps(dict(gain=gain,chosen=chosen,removed=removed,refund=refund,
                                               status=solver.StatusName(status),
                                               objective=solver.ObjectiveValue(),bound=solver.BestObjectiveBound())))


if __name__=='__main__':
    main()
