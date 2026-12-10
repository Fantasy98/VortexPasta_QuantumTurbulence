"""Refine independent closest-spline distances near sampled shape-error peaks."""
import sys,json
sys.dont_write_bytecode=True
import numpy as np
from scipy.spatial import cKDTree
from scipy.optimize import minimize_scalar
from analyze_frozen import S,Spline,curves,stopped

def peaks(na,nb):
    sa=Spline(na);sb=Spline(nb)
    pa=curves(S/'analysis/geometry'/f'{na}.csv')[0];pb=curves(S/'analysis/geometry'/f'{nb}.csv')[0]
    values=[]
    for sp,sq,p,q in ((sa,sb,pa,pb),(sb,sa,pb,pa)):
        v=np.roll(q,-1,axis=0)-q;_,idx=cKDTree(q+v/2).query(p,k=6)
        w=p[:,None]-q[idx];u=v[idx];z=np.clip(np.sum(w*u,axis=-1)/np.sum(u*u,axis=-1),0,1)
        ds=np.min(np.linalg.norm(w-z[...,None]*u,axis=-1),axis=1)
        local=np.nonzero((ds>=np.roll(ds,1))&(ds>=np.roll(ds,-1)))[0]
        chosen=sorted(local,key=lambda i:ds[i],reverse=True)[:8]
        best=0.;records=[]
        for k in chosen:
            if ds[k]<1e-12:continue
            ta=sp.closest(p[(k-3)%len(p)])[1];tb=sp.closest(p[(k+3)%len(p)])[1]
            if tb<ta:continue
            def fun(t):return -sq.closest(sp.eval(t))[0]
            r=minimize_scalar(fun,bounds=(ta,tb),method='bounded',options={'xatol':1e-12})
            val=-r.fun;best=max(best,val)
            records.append(dict(parameter=float(r.x),distance=float(val),sample_distance=float(ds[k])))
        values.append(dict(directed_from=sp.name,to=sq.name,maximum=best,peaks=records))
    return dict(symmetric_continuous_peak=max(v['maximum'] for v in values),directions=values,method='Independent quintic point-distance stationary roots, optimized along the source curve around eight largest local polygon-distance maxima in each direction; no native closest-point implementation. A sampled peak search, not a certified global maximum.')

def main():
    names=['midpoint_zero_native','resolved_a_zero_native','resolved_b_zero_native','floor0p004_a_zero_native','floor0p004_b_zero_native']
    out={}
    for name in names:
        if stopped():break
        out[name]=peaks('source',name)
        (S/'analysis/continuous_shape_peaks.json').write_text(json.dumps(out,indent=2))
        print(name,out[name]['symmetric_continuous_peak'],flush=True)
if __name__=='__main__':main()
