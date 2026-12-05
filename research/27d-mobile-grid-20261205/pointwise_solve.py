"""Count each paid or restored root once in a signed-grid exchange."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from ortools.sat.python import cp_model


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bank',type=Path)
    parser.add_argument('--seconds',type=int,default=120)
    parser.add_argument('--workers',type=int,default=16)
    args=parser.parse_args()
    D=json.loads((args.bank/'model.json').read_text())
    m=cp_model.CpModel()
    b=[m.NewBoolVar(f'p{i}') for i in range(len(D['owners']))]
    y=[m.NewBoolVar(f'd{i}') for i in range(D['old'])]
    candidates=defaultdict(list)
    for i,r in enumerate(D['owners']):
        for j in r:
            candidates[j].append(b[i])
        for j in D['blocker'][D['ptr'][i]:D['ptr'][i+1]]:
            m.AddImplication(b[i],y[j])
    p=[]
    old=set(D['drop'])
    for j,c in candidates.items():
        if j not in old:
            v=m.NewBoolVar(f'pay{j}')
            m.AddMaxEquality(v,c)
            p.append((j,v))
    refund=[]
    for j,c in zip(D['drop'],D['refund']):
        v=m.NewBoolVar(f'refund{j}')
        for k in c:
            m.AddImplication(v,y[k])
        for k in candidates[j]:
            m.AddBoolOr([k.Not(),v.Not()])
        refund.append((j,v))
    for i,j in zip(*D['edges']):
        m.AddBoolOr([b[i].Not(),b[j].Not()])
    scale=len(b)+1
    gain=sum(b)-sum(y)-sum(v for _,v in p)+sum(v for _,v in refund)
    m.Maximize(scale*gain+sum(b))
    for v in b+y+[v for _,v in p]+[v for _,v in refund]:
        m.AddHint(v,0)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=args.seconds
    solver.parameters.num_search_workers=args.workers
    status=solver.Solve(m)
    print(solver.StatusName(status),solver.ObjectiveValue(),solver.BestObjectiveBound(),flush=True)
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        add=[i for i,v in enumerate(b) if solver.Value(v)]
        removed=[i for i,v in enumerate(y) if solver.Value(v)]
        paid=[int(i) for i,v in p if solver.Value(v)]
        back=[int(i) for i,v in refund if solver.Value(v)]
        result=dict(add=add,removed=removed,paid=paid,restore=back,gain=len(add)-len(removed)-len(paid)+len(back),
                    status=solver.StatusName(status),bound=int(solver.BestObjectiveBound()//scale))
        print({k:len(v) if isinstance(v,list) else v for k,v in result.items()},flush=True)
        (args.bank/'solution.json').write_text(json.dumps(result))


if __name__=='__main__':
    main()
