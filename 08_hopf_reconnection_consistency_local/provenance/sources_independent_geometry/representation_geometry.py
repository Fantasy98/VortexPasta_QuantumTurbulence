import pathlib,json,os,time
os.environ['OPENBLAS_NUM_THREADS']='1'
from geometric import check,curves
import numpy as np
S=pathlib.Path(__file__).resolve().parent
out={}
for state in ['approach','precut','postcut','evolved']:
    if time.time()>float(os.environ.get('STUDY_DEADLINE','inf')):break
    a=S/'analysis'/f'{state}_original_common.csv';b=S/'analysis'/f'{state}_inserted_common.csv'
    qa,qb=curves(a),curves(b)
    err=max(float(np.max(np.linalg.norm(x-y,axis=1))) for x,y in zip(qa,qb))
    assert err<1e-11
    result=check(a)
    result['common_sample_position_difference']=err
    result['note']='Identical original spline parameter samples for both representations; geometric integral evaluated once, because sample coordinates agree to roundoff.'
    out[state]=result
    (S/'analysis/representation_geometry.json').write_text(json.dumps(out,indent=2)+'\n')
    print(state,result['values'][-1],result['finest_change'],flush=True)
