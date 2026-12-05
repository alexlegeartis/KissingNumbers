"""Optimize pointwise retention in a priced finite grid bank."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from ortools.sat.python import cp_model


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bank',type=Path)
    parser.add_argument('--workers',type=int,default=10)
    parser.add_argument('--old-only',action='store_true')
    parser.add_argument('--seconds',type=int,default=90)
    args=parser.parse_args()
    D=json.loads((args.bank/'graph.json').read_text())
    model=cp_model.CpModel()
    b=[model.NewBoolVar(f'p{i}') for i in range(D['nodes'])]
    for i,j in zip(*D['edges']):
        model.AddBoolOr([b[i].Not(),b[j].Not()])
    if args.old_only:
        for v in b[D['old']:]:
            model.Add(v==0)
    costs=defaultdict(list)
    for i,ids in enumerate(D.get('cost',[])):
        for j in ids:
            costs[j].append(b[i])
    paid={i:model.NewBoolVar(f'guard{i}') for i in costs}
    for i,c in costs.items():
        model.AddMaxEquality(paid[i],c)
    scale=D['nodes']+1
    model.Maximize(scale*(sum(b)-sum(paid.values()))+sum(b[D['old']:]))
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=args.seconds
    solver.parameters.num_search_workers=args.workers
    status=solver.Solve(model)
    print(solver.StatusName(status),solver.ObjectiveValue(),solver.BestObjectiveBound(),flush=True)
    if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        ids=[i for i,v in enumerate(b) if solver.Value(v)]
        lost=[i for i,v in paid.items() if solver.Value(v)]
        result=dict(keep=ids,n=len(ids),moved=sum(i>=D['old'] for i in ids),paid=lost,net=len(ids)-len(lost),
                    status=solver.StatusName(status),bound=int(solver.BestObjectiveBound()//scale))
        print({k:v if k!='paid' else len(v) for k,v in result.items() if k!='keep'},flush=True)
        (args.bank/('old_only.json' if args.old_only else 'solution.json')).write_text(json.dumps(result))


if __name__=='__main__':
    main()
