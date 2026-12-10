#!/usr/bin/env python3
"""Read-only solid-angle checks of samples exported from the actual quintic splines."""
import csv, itertools, json, pathlib, sys, time, os
sys.dont_write_bytecode=True
import numpy as np
S=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(S.parent/'03_topology_validation_20261014'))
from polygon_gauss import gauss_exact, triangle
from scipy.integrate import dblquad

def curves(file):
    a=np.genfromtxt(file,delimiter=',',names=True)
    return [np.column_stack([a[k][a['loop']==i] for k in ('x','y','z')]) for i in np.unique(a['loop'])]

def check(file):
    qs=[q[::int(os.environ.get("GEOMETRY_INPUT_STRIDE","1"))] for q in curves(file)]; vals=[]
    for stride in (4,2,1):
        ps=[q[::stride] for q in qs]
        wr=sum(gauss_exact(p,p,True) for p in ps)
        lk=sum(gauss_exact(p,q) for i,p in enumerate(ps) for q in ps[i+1:])
        vals.append(dict(nodes_per_loop=[len(p) for p in ps],writhe=wr,linking=lk,H_centerline=wr+2*lk))
    ps=[q[::max(1,len(q)//192)] for q in qs]
    image_max=0.
    for shift in itertools.product((-1,0,1),repeat=3):
        if shift==(0,0,0):continue
        for p in ps:
            for q in ps:image_max=max(image_max,abs(gauss_exact(p,q+2*np.pi*np.array(shift))))
    winding=[]
    for q in qs:
        ds=np.roll(q,-1,axis=0)-q; ds-=2*np.pi*np.round(ds/(2*np.pi))
        winding.append((ds.sum(axis=0)/(2*np.pi)).tolist())
    extent=np.ptp(np.vstack(qs),axis=0)
    return dict(file=str(file.relative_to(S)),values=vals,finest_change=abs(vals[-1]['H_centerline']-vals[-2]['H_centerline']),
        max_nearest_image_link=image_max,winding=winding,extent=extent.tolist(),
        compact_lift_checks_pass=bool(image_max<1e-5 and np.max(abs(np.array(winding)))<1e-8 and max(extent)<2*np.pi),
        assumptions='Continuous exported lift; zero winding; 26 nearest periodic images unlinked; total extent less than a box side excludes farther linked copies. Finite polygon sampling uncertainty retained.')

def main():
    a=np.array([0.,0.,0.]);u=np.array([1.,.2,.1]);b=np.array([.3,.4,.7]);v=np.array([-.2,1.,.3])
    fun=lambda t,s:np.dot(np.cross(u,v),a+s*u-b-t*v)/np.linalg.norm(a+s*u-b-t*v)**3/(4*np.pi)
    expected=dblquad(fun,0,1,lambda _:0,lambda _:1,epsabs=1e-12)[0]
    measured=-(triangle(a-b,a+u-b,a+u-b-v)+triangle(a-b,a+u-b-v,a-b-v))/(4*np.pi)
    assert abs(expected-measured)<1e-12
    dest=S/'analysis/geometric_checks.json'
    out=json.loads(dest.read_text()) if dest.exists() else dict(skew_control=dict(quadrature=expected,solid_angle=float(measured)),states={})
    for run in sorted((S/'runs').iterdir()):
        if not (run/'completion.toml').exists():continue
        dense=sorted(run.glob('curve_*_dense.csv'))
        selected=[dense[0],dense[-1]]+sorted(run.glob('operation_*_advected_dense.csv'))+sorted(run.glob('operation_*_refined_dense.csv'))+sorted(run.glob('geo_*_dense.csv'))
        for f in selected:
            key=str(f.relative_to(S))
            if key in out['states']:continue
            result=check(f);out['states'][key]=result
            dest.write_text(json.dumps(out,indent=2));print(key,result['values'][-1],flush=True)
if __name__=='__main__':main()
