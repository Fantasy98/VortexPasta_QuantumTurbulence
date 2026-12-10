import sys,json,tomllib
sys.dont_write_bytecode=True
import numpy as np
from analyze_frozen import S,curves,check,hausdorff,event_minima
def main():
    na='resolved_a_fixed_requested';nb='resolved_a_fixed_requested_halfdt'
    a,b=[curves(S/'analysis/geometry'/f'{n}.csv')[0] for n in (na,nb)]
    ca,cb=[tomllib.loads((S/'runs'/n/'completion.toml').read_text()) for n in (na,nb)]
    ga=json.loads((S/'analysis/requested_comparison.json').read_text())['states'][na]['geometric'];gb=check(S/'analysis/geometry'/f'{nb}.csv')
    ha,hb=[np.genfromtxt(S/'runs'/n/'history.csv',delimiter=',',names=True) for n in (na,nb)]
    lo=max(ha['t'][0],hb['t'][0]);hi=min(ha['t'][-1],hb['t'][-1]);ts=np.unique(np.r_[ha['t'],hb['t']]);ts=ts[(ts>=lo)&(ts<=hi)]
    dif=np.interp(ts,hb['t'],hb['H_over_Gamma2'])-np.interp(ts,ha['t'],ha['H_over_Gamma2'])
    ds=[hausdorff(a[::s],b[::s]) for s in (4,2,1)]
    out=dict(coarse=ca,fine=cb,common_elapsed=float(hi-lo),requested_elapsed=.02,native_history_max_absolute=float(abs(dif).max()),native_endpoint_difference=float(dif[-1]),same_endpoint=abs(ca['achieved_elapsed']-cb['achieved_elapsed'])<1e-12,shape_distances=ds,shape_sampling_change=abs(ds[-1]-ds[-2]),geometric_H_endpoint_difference=gb['values'][-1]['H_centerline']-ga['values'][-1]['H_centerline'],fine_geometry=gb,independent_events={str(k):event_minima(nb,k) for k in (4,8)},note='Same requested0.02 window; both stopped by unchanged encounter guard. History interpolation comparison includes interpolation error at half-step times, separately retain exact shared-time maximum below.')
    shared=[]
    for r in ha:
        ids=np.where(abs(hb['t']-r['t'])<1e-12)[0]
        if len(ids):shared.append(float(hb['H_over_Gamma2'][ids[0]]-r['H_over_Gamma2']))
    out['native_history_max_at_exact_common_steps']=max(map(abs,shared))
    (S/'analysis/timestep_control.json').write_text(json.dumps(out,indent=2));print(json.dumps({k:v for k,v in out.items() if k not in ('fine_geometry','independent_events','coarse','fine')},indent=2))
if __name__=='__main__':main()
