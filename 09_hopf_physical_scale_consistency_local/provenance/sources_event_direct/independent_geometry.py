#!/usr/bin/env python3
"""Independent solid-angle and chord-limit checks; run sequentially under monitor.py."""
import os,sys,json,pathlib,time
os.environ['OPENBLAS_NUM_THREADS']='1';sys.dont_write_bytecode=True
import numpy as np
from geometric import check
from geometry_checks import dsegment,controls
S=pathlib.Path(__file__).resolve().parent
def stopped():
    return time.time()>float(os.environ.get('STUDY_DEADLINE','inf')) or pathlib.Path(os.environ.get('STUDY_STOP_FILE','/nonexistent')).exists()
def accepted_distance(file):
    a=np.genfromtxt(file,delimiter=',',names=True)
    p=np.column_stack([a[k][a['segment']==1] for k in ('x','y','z')]);q=np.column_stack([a[k][a['segment']==2] for k in ('x','y','z')])
    q=q-2*np.pi*np.round((q.mean(0)-p.mean(0))/(2*np.pi))
    out=[]
    for stride in (8,4,2,1):
        x=p[::stride];y=q[::stride]
        ds=dsegment(x[:-1,None,:]-y[None,:-1,:],np.diff(x,axis=0)[:,None,:],np.diff(y,axis=0)[None,:,:])
        out.append({'segments_per_curve':len(x)-1,'distance':float(ds.min())})
    return {'nested_polygon_minima':out,'last_change':abs(out[-1]['distance']-out[-2]['distance']),'method':'Independent constrained finite-segment minimization on nested samples of the exact accepted quintic segments; no installed closest-point routine.'}
def main():
    controls();out={'states':{},'accepted_distances':{}}
    dest=S/'analysis/independent_geometry.json'
    if dest.exists():out=json.loads(dest.read_text())
    targets=[]
    for name in ('gates_precut_original_fast','gates_precut_original_distance'):
        targets += list((S/'analysis'/name).glob('*_dense.csv'))
    for run in (S/'runs').iterdir():
        if not (run/'completion.toml').exists():continue
        cs=sorted(run.glob('curve_*_dense.csv'))
        targets+=cs[-1:]+list(run.glob('operation_*_advected_dense.csv'))+list(run.glob('operation_*_reconnected_dense.csv'))+list(run.glob('operation_*_refined_dense.csv'))
    for file in targets:
        if stopped():break
        key=str(file.relative_to(S))
        if key in out['states']:continue
        out['states'][key]=check(file)
        dest.write_text(json.dumps(out,indent=2))
        print(key,out['states'][key]['values'][-1]['H_centerline'],flush=True)
    for file in list((S/'runs').glob('*/accepted_segments_*.csv'))+list((S/'analysis').glob('gates_*/accepted_segments_*.csv')):
        if stopped():break
        key=str(file.relative_to(S));out['accepted_distances'][key]=accepted_distance(file)
        dest.write_text(json.dumps(out,indent=2))
    return out
if __name__=='__main__':main()
