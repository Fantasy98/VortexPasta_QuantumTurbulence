#!/usr/bin/env python3
import csv, json, pathlib
S=pathlib.Path(__file__).resolve().parent
def select():
    rows=[]
    for f in (S/'analysis').glob('benchmark_threads*.csv'): rows+=list(csv.DictReader(f.open()))
    candidates=[]
    groups=sorted({(int(r['threads']),int(r['mesh'])) for r in rows if r['kernel']=='KB' and int(r['quadrature'])==10})
    for th,mesh in groups:
        rs=[r for r in rows if int(r['threads'])==th and int(r['mesh'])==mesh and r['kernel']=='KB' and int(r['quadrature'])==10]
        if len(rs)!=5 or not all(r['pass']=='true' for r in rs):continue
        score=sum(4*float(r['velocity_median_seconds'])+float(r['both_median_seconds']) for r in rs)/len(rs)
        candidates.append(dict(threads=th,mesh=mesh,score_seconds=score,rule='mean over five fixed geometries of four velocity evaluations plus one velocity/streamfunction evaluation; all targets must pass on every state'))
    if not candidates: raise RuntimeError('No candidate passed all required fixed-state checks; do not launch dynamics')
    best=min(candidates,key=lambda x:x['score_seconds'])
    (S/'analysis/selection.json').write_text(json.dumps(dict(candidates=candidates,selected=best),indent=2))
    (S/'analysis/selected.toml').write_text(f'mesh = {best["mesh"]}\nthreads = {best["threads"]}\nrtol = 1e-8\n')
    return best
if __name__=='__main__': print(json.dumps(select(),indent=2))
