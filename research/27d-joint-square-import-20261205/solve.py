"""Solve a priced whole-square bank. Requires OR-Tools."""
import argparse
from collections import defaultdict
from pathlib import Path
import json
from ortools.sat.python import cp_model


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('input',type=Path)
    p.add_argument('output',type=Path)
    p.add_argument('--seconds',type=int,default=90)
    p.add_argument('--workers',type=int,default=12)
    p.add_argument('--force',type=int,nargs='*')
    p.add_argument('--drop-aux',action='store_true')
    a=p.parse_args()
    bank=json.loads(a.input.read_text())
    node,state,old,block,aux,conf=[bank[k] for k in
        ('node','state','old','blockers','auxiliaries','incompatible')]
    m=cp_model.CpModel()
    x=[m.NewBoolVar(f'state{i}') for i in range(len(node))]
    by_node=defaultdict(list)
    by_old=defaultdict(set)
    by_aux=defaultdict(list)
    for i,(n,clash,guard) in enumerate(zip(node,block,aux)):
        by_node[n].append(i)
        for j in clash:
            by_old[j].add(i)
        if n<len(old):
            by_old[n].add(i)
        for j in guard:
            by_aux[j].append(i)
    for group in by_node.values():
        m.AddAtMostOne([x[k] for k in group])
    for i,j in zip(*conf):
        if node[i]!=node[j]:
            m.AddBoolOr([x[i].Not(),x[j].Not()])
    deleted, guards={},{}
    for j,c in by_old.items():
        deleted[j]=m.NewBoolVar(f'delete{j}')
        m.AddMaxEquality(deleted[j],[x[k] for k in sorted(c)])
    if not a.drop_aux:
        for j,c in by_aux.items():
            guards[j]=m.NewBoolVar(f'guard{j}')
            m.AddMaxEquality(guards[j],[x[k] for k in c])
    if a.force:
        for n in a.force:
            assert n in by_node
            m.AddExactlyOne([x[k] for k in by_node[n]])
    incoming=sum(x[k] for k,n in enumerate(node) if n>=len(old))
    net=4*(sum(x)-sum(deleted.values()))-sum(guards.values())
    scale=len(x)+1
    m.Maximize(scale*net+incoming)
    for k in x:
        m.AddHint(k,0)
    solver=cp_model.CpSolver()
    solver.parameters.max_time_in_seconds=a.seconds
    solver.parameters.num_search_workers=a.workers
    status=solver.Solve(m)
    print(solver.StatusName(status),solver.ObjectiveValue(),solver.BestObjectiveBound(),flush=True)
    if status not in (cp_model.OPTIMAL,cp_model.FEASIBLE):
        return
    keep=[k for k,v in enumerate(x) if solver.Value(v)]
    removed=[j for j,v in deleted.items() if solver.Value(v)]
    change=[j for j,v in guards.items() if solver.Value(v)]
    schedule=dict(enumerate(old))
    for j in removed:
        del schedule[j]
    schedule.update((node[k],state[k]) for k in keep)
    report=dict(count=196560+256+4*len(schedule)+(0 if a.drop_aux else 300-len(change)),
                square_count=len(schedule), selected_new_states=len(keep),
                imported=sum(n>=len(old) for n in schedule), removed=removed, auxiliary_losses=change,
                coordinates=schedule, net=4*(len(keep)-len(removed))-len(change),
                solver_status=solver.StatusName(status))
    print({k:v if k not in ('removed','auxiliary_losses') else len(v) for k,v in report.items()
           if k!='coordinates'},flush=True)
    a.output.write_text(json.dumps(report))


if __name__=='__main__':
    main()
