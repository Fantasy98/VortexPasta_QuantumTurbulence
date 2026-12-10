#!/usr/bin/env python3
"""Fresh-campaign bounded timing search; refuses existing benchmark results."""
import csv, json, os, pathlib, subprocess, time
from selection import select
S=pathlib.Path(__file__).resolve().parent
def main():
    assert not list((S/'analysis').glob('benchmark_threads*.csv')), 'Existing benchmarks preserved'
    start=time.time()
    def run(label,threads,meshes,limit):
        remaining=900-(time.time()-start)
        if remaining<25:raise RuntimeError('15-minute tuning allowance exhausted')
        env=os.environ.copy();env['BENCH_MESHES']=meshes
        subprocess.run(['python3',str(S/'monitor.py'),'--threads',str(threads),'--seconds',str(min(limit,remaining)),label,'benchmark.jl'],cwd=S,env=env,check=True)
    run('bench4',4,'32,48,64',650)
    rows=list(csv.DictReader((S/'analysis/benchmark_threads4.csv').open()))
    scored=[]
    for mesh in (32,48,64):
        rs=[r for r in rows if r['kernel']=='KB' and int(r['quadrature'])==10 and int(r['mesh'])==mesh]
        if len(rs)==5 and all(r['pass']=='true' for r in rs):
            scored.append((sum(4*float(r['velocity_median_seconds'])+float(r['both_median_seconds']) for r in rs),mesh))
    if not scored:raise RuntimeError('No passing four-thread candidate; stop and report')
    leaders=','.join(str(m) for _,m in sorted(scored)[:2])
    run('bench8',8,leaders,250)
    best=select()
    (S/'analysis/tuning_completion.json').write_text(json.dumps(dict(elapsed_seconds=time.time()-start,selection=best),indent=2))
if __name__=='__main__':main()
