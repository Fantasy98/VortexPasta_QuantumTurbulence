"""Analyze full declared common intervals, retaining raw signed diagnostics."""
import sys,json,tomllib
sys.dont_write_bytecode=True
import numpy as np
from analyze_frozen import S,Spline,curves,check,hausdorff,event_minima,stopped
from shape_peaks import peaks
def main():
    suffix=sys.argv[1] if len(sys.argv)>1 else 'one'
    names=sorted(p.name for p in (S/'runs').iterdir() if (p/'completion.toml').exists() and (p.name.endswith(('_one','_half')) if suffix=='one' else p.name.endswith('_'+suffix)))
    out=dict(states={},comparisons={},interval_kind=suffix)
    dest=S/'analysis'/f'{suffix}_comparison.json'
    for name in names:
        if stopped():break
        run=S/'runs'/name
        h=np.genfromtxt(run/'history.csv',delimiter=',',names=True);c=tomllib.loads((run/'completion.toml').read_text())
        g=check(S/'analysis/geometry'/f'{name}.csv')
        out['states'][name]=dict(completion=c,geometric=g,curvature=Spline(name).curvature(),native_H_initial=float(h['H_over_Gamma2'][0]),native_H_final=float(h['H_over_Gamma2'][-1]),native_H_change=float(h['H_over_Gamma2'][-1]-h['H_over_Gamma2'][0]),maximum_interpolation=float(h['interpolation_normal_L2'].max()),minimum_direct_approach=float(h['minimum_direct_approach'].min()),step_count=len(h)-1)
        dest.write_text(json.dumps(out,indent=2));print(name,g['values'][-1]['H_centerline'],flush=True)
    comparisons=[]
    if suffix=='one':
        for rep in ('resolved_a','resolved_b'):
            for policy in ('native','fixed'):comparisons.append((f'{rep}_{policy}_one',f'{rep}_{policy}_half'))
        for policy in ('native','fixed'):comparisons.append((f'resolved_a_{policy}_one',f'resolved_b_{policy}_one'))
        for rep in ('resolved_a','resolved_b'):comparisons.append((f'{rep}_native_one',f'{rep}_fixed_one'))
    else:
        for policy in ('native','fixed'):comparisons.append((f'resolved_a_{policy}_{suffix}',f'resolved_b_{policy}_{suffix}'))
        for rep in ('resolved_a','resolved_b'):comparisons.append((f'{rep}_native_{suffix}',f'{rep}_fixed_{suffix}'))
    for na,nb in comparisons:
        if na not in out['states'] or nb not in out['states']:continue
        ha=np.genfromtxt(S/'runs'/na/'history.csv',delimiter=',',names=True);hb=np.genfromtxt(S/'runs'/nb/'history.csv',delimiter=',',names=True)
        lo=max(ha['t'][0],hb['t'][0]);hi=min(ha['t'][-1],hb['t'][-1]);ts=np.unique(np.r_[ha['t'],hb['t']]);ts=ts[(ts>=lo)&(ts<=hi)]
        dif=np.interp(ts,hb['t'],hb['H_over_Gamma2'])-np.interp(ts,ha['t'],ha['H_over_Gamma2'])
        a=curves(S/'analysis/geometry'/f'{na}.csv')[0];b=curves(S/'analysis/geometry'/f'{nb}.csv')[0]
        ds=[hausdorff(a[::s],b[::s]) for s in (4,2,1)]
        ga=out['states'][na]['geometric']['values'][-1]['H_centerline'];gb=out['states'][nb]['geometric']['values'][-1]['H_centerline']
        out['comparisons'][na+'__'+nb]=dict(common_elapsed=float(hi-lo),requested_elapsed=out['states'][na]['completion']['requested_elapsed'],complete_common_interval=all(abs(out['states'][n]['completion']['achieved_elapsed']-out['states'][n]['completion']['requested_elapsed'])<1e-12 for n in (na,nb)),native_H_history_max_absolute=float(abs(dif).max()),native_H_endpoint_difference=float(dif[-1]),geometric_H_endpoint_difference=gb-ga,shape_distances_2048_4096_8192=ds,shape_sampling_change=abs(ds[-1]-ds[-2]),note='Endpoint shape/geometric comparison is at common time only if both achieved endpoints match; histories use common accepted-time union with linear comparison interpolation, no jump subtraction.')
        dest.write_text(json.dumps(out,indent=2))
    # Independent conservative continuous candidate screen on both native and
    # fixed-knot endpoints, irrespective of whether a longer interval passed.
    for name in names:
        if name.endswith('_half'):continue
        if stopped():break
        out['states'][name]['independent_events']={str(k):event_minima(name,k) for k in (4,8)}
        dest.write_text(json.dumps(out,indent=2))
    print(json.dumps(out['comparisons'],indent=2),flush=True)
if __name__=='__main__':main()
