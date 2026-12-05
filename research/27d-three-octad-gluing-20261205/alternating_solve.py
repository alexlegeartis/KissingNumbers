"""Solve each exact matching-deficient component independently."""
import argparse
import json
from pathlib import Path
from ortools.sat.python import cp_model


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('input',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--seconds',type=int,default=60)
    parser.add_argument('--workers',type=int,default=10)
    args=parser.parse_args()
    result=[]
    for c in json.loads(args.input.read_text()):
        m=cp_model.CpModel()
        x=[m.NewBoolVar(f'x{i}') for i in c['source']]
        y=[m.NewBoolVar(f'y{i}') for i in c['old']]
        for i,t in enumerate(c['block']):
            for j in t:
                m.AddImplication(x[i],y[j])
        for i,j in zip(*c['peer']):
            m.AddBoolOr([x[i].Not(),x[j].Not()])
        m.Maximize(sum(x)-sum(y))
        for v in x+y:
            m.AddHint(v,0)
        s=cp_model.CpSolver()
        s.parameters.num_search_workers=args.workers
        s.parameters.max_time_in_seconds=args.seconds
        status=s.Solve(m)
        print(len(x),len(y),s.StatusName(status),s.ObjectiveValue(),s.BestObjectiveBound(),flush=True)
        entry=dict(status=s.StatusName(status),best=s.ObjectiveValue(),bound=s.BestObjectiveBound())
        if status in (cp_model.OPTIMAL,cp_model.FEASIBLE):
            entry.update(donors=[i for i,v in zip(c['source'],x) if s.Value(v)],
                         removed=[i for i,v in zip(c['old'],y) if s.Value(v)])
        result.append(entry)
    args.output.write_text(json.dumps(result))


if __name__=='__main__':
    main()
