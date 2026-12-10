#!/usr/bin/env python3
"""Independent solid-angle geometry on physical arclength samples."""
import json, os, pathlib, sys, time
sys.dont_write_bytecode=True
import numpy as np
from scipy.spatial import cKDTree
from geometric import check, curves
from geometry_checks import separation
S=pathlib.Path(__file__).resolve().parent

def hausdorff(a,b):
    def directed(p,q):
        nxt=np.roll(q,-1,axis=0);u=nxt-q
        tree=cKDTree((q+nxt)/2);_,idx=tree.query(p,k=4)
        w=p[:,None]-q[idx];v=u[idx]
        z=np.clip(np.sum(w*v,axis=-1)/np.sum(v*v,axis=-1),0,1)
        return float(np.max(np.min(np.linalg.norm(w-z[...,None]*v,axis=-1),axis=1)))
    return max(directed(a,b),directed(b,a))

def main():
    dest=S/'analysis/geometric_results.json'
    out={'states':{},'shape':{}}
    for f in sorted((S/'analysis/geometry').glob('*.csv')):
        if f.stem.endswith('_segments'):continue
        if time.time()>float(os.environ.get('STUDY_DEADLINE','inf')):break
        result=check(f)
        q=curves(f)
        result['separation_exclusion_0p2']=[separation([p[::stride] for p in q],exclude=.2) for stride in (8,4)]
        out['states'][f.stem]=result
        dest.write_text(json.dumps(out,indent=2));print(f.stem,result['values'][-1]['H_centerline'],result['finest_change'],flush=True)
    for label,na,nb in [('physical','physical_original_common','physical_inserted_common'),('baseline','baseline_original_common','baseline_inserted_common'),('timestep','physical_original_common','physical_original_halfdt_common')]:
        a=curves(S/'analysis/geometry'/f'{na}.csv')[0];b=curves(S/'analysis/geometry'/f'{nb}.csv')[0]
        out['shape'][label]={'sampled_hausdorff_4096':hausdorff(a[::2],b[::2]),'sampled_hausdorff_8192':hausdorff(a,b),'method':'symmetric point-to-segment distance at common physical arclength fractions; four nearest segment midpoints'}
    dest.write_text(json.dumps(out,indent=2))
if __name__=='__main__':main()
