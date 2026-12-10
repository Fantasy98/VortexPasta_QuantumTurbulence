"""Read-only independent frozen geometry, physical arclength and event checks."""
import os,sys,json,pathlib,time
sys.dont_write_bytecode=True
from continuous_geometry import Spline,compare_shape,event_minima,stopped
from geometric import check
S=pathlib.Path(__file__).resolve().parent
out={'geometric':{},'curvature':{},'events':{},'shape':{}}
for name in ['a_00','a_10','a_14','a_15','half_29','half_30','b_00','b_15','a_15_inserted']:
    if stopped():raise RuntimeError('Budget stop')
    out['geometric'][name]=check(S/'analysis/geometry'/f'{name}.csv')
    out['curvature'][name]=Spline(name).curvature()
    (S/'analysis/independent_geometry.json').write_text(json.dumps(out,indent=2))
    print(name,'geometric H',out['geometric'][name]['values'][-1]['H_centerline'],'sampling',out['geometric'][name]['finest_change'],flush=True)
for name in ['a_00','a_15','a_15_inserted']:
    for factor in [4,8]:
        if stopped():raise RuntimeError('Budget stop')
        out['events'][f'{name}_{factor}']=event_minima(name,factor)
        (S/'analysis/independent_geometry.json').write_text(json.dumps(out,indent=2))
        print(name,'screen',factor,out['events'][f'{name}_{factor}']['minima'],flush=True)
out['shape']['a_15_inserted']=compare_shape('a_15_inserted','a_15',continuous=True)
out['complete']=True
(S/'analysis/independent_geometry.json').write_text(json.dumps(out,indent=2))
