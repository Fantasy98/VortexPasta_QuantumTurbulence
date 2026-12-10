import csv,json,pathlib,math
S=pathlib.Path(__file__).resolve().parent
out={}
for run in (S/'runs').iterdir():
    path=run/'operations.csv'
    if not path.exists():continue
    rows=list(csv.DictReader(path.open()));by={}
    for r in rows:by.setdefault(r['step'],{})[r['stage']]=r
    budgets=[]
    for step,states in by.items():
        for label,a,b in [('cut','advected','reconnected'),('whole_refinement','reconnected','refined'),('coarsening','coarsening_before','coarsening_after'),('insertion','insertion_before','insertion_after')]:
            if a in states and b in states:
                x,y=states[a],states[b]
                budgets.append(dict(step=int(step),t=float(y['t_after']),operation=label,delta_H=float(y['H_over_Gamma2'])-float(x['H_over_Gamma2']),delta_energy=float(y['energy'])-float(x['energy']),delta_spline_length=float(y['length'])-float(x['length']),nodes_before=int(x['nodes']),nodes_after=int(y['nodes'])))
    polygon={}
    for r in rows:
        if 'polygon_length' in r:continue
        file=run/f'operation_{int(r["step"]):08d}_{r["stage"]}.csv'
        if not file.exists():continue
        loops={}
        for q in csv.DictReader(file.open()):loops.setdefault(q['loop'],[]).append(tuple(float(q[k]) for k in ['x','y','z']))
        polygon[file.name]=sum(math.dist(q[i],q[(i+1)%len(q)]) for q in loops.values() for i in range(len(q)))
    sums={}
    for label in ['cut','coarsening','insertion']:
        bs=[b for b in budgets if b['operation']==label]
        sums[label]={'count':len(bs),**{k:sum(b[k] for b in bs) for k in ['delta_H','delta_energy','delta_spline_length']},'max_abs_delta_H':max([abs(b['delta_H']) for b in bs],default=0.)}
    out[run.name]=dict(budgets=budgets,sums=sums,reconstructed_exact_node_polygon_lengths=polygon)
(S/'analysis/operation_budgets.json').write_text(json.dumps(out,indent=2)+'\n')
