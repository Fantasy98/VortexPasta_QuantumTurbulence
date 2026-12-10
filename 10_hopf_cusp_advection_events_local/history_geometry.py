"""Independent geometry over every accepted common time, no window shortening."""
import sys,json,tomllib,csv
sys.dont_write_bytecode=True
import numpy as np
from analyze_frozen import S,curves,check,hausdorff,stopped
def main():
    index=tomllib.loads((S/'analysis/history_geometry_index.toml').read_text());out=dict(states={},common=[])
    dest=S/'analysis/history_geometry.json'
    for name,meta in sorted(index.items(),key=lambda p:(p[1]['step'],p[1]['run'])):
        if stopped():break
        out['states'][name]=dict(meta=meta,geometry=check(S/'analysis/geometry'/f'{name}.csv'))
        dest.write_text(json.dumps(out,indent=2));print(name,flush=True)
    for step in range(10000):
        names=[f'resolved_{r}_fixed_requested_checkpoint_{step:06d}' for r in ('a','b')]
        if not all(n in out['states'] for n in names):break
        aa,bb=[out['states'][n] for n in names]
        assert abs(aa['meta']['time']-bb['meta']['time'])<1e-12
        a,b=[curves(S/'analysis/geometry'/f'{n}.csv')[0] for n in names]
        ds=[hausdorff(a[::stride],b[::stride]) for stride in (2,1)]
        out['common'].append(dict(step=step,time=aa['meta']['time'],elapsed=aa['meta']['time']-.6219648108727406,geometric_H_a=aa['geometry']['values'][-1]['H_centerline'],geometric_H_b=bb['geometry']['values'][-1]['H_centerline'],geometric_difference=bb['geometry']['values'][-1]['H_centerline']-aa['geometry']['values'][-1]['H_centerline'],shape_distance=ds[-1],shape_sample_change=abs(ds[-1]-ds[-2])))
    out['summary']=dict(common_elapsed=out['common'][-1]['elapsed'],requested_elapsed=.02,common_samples=len(out['common']),max_geometric_H_difference=max(abs(r['geometric_difference']) for r in out['common']),max_shape_distance=max(r['shape_distance'] for r in out['common']),max_shape_sampling_change=max(r['shape_sample_change'] for r in out['common']),max_geometric_sampling_change=max(v['geometry']['finest_change'] for v in out['states'].values()),all_compact_checks=all(v['geometry']['compact_lift_checks_pass'] for v in out['states'].values()),note='Every accepted common time, including encounter endpoint. No pass claimed for the unachieved elapsed0.02 window. Interior 1024/2048/4096 samples, endpoints independently also4096/8192.')
    dest.write_text(json.dumps(out,indent=2))
    with (S/'analysis/geometric_history.csv').open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(out['common'][0]));w.writeheader();w.writerows(out['common'])
    print(json.dumps(out['summary'],indent=2),flush=True)
if __name__=='__main__':main()
