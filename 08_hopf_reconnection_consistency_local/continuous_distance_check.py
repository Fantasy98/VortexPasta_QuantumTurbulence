#!/usr/bin/env python3
"""Independent bounded minimization of each accepted quintic segment pair.

Reconstruct each single degree-five polynomial from its exported exact samples;
verify the residual at all129 samples. This is a read-only evaluation check, not a
refit of any evolving filament, checkpoint, or knot-insertion test.
"""
import os,sys,pathlib,json,csv
os.environ['OPENBLAS_NUM_THREADS']='1';sys.dont_write_bytecode=True
import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import minimize,minimize_scalar
S=pathlib.Path(__file__).resolve().parent
def main():
    out={}
    for file in (S/'runs').glob('*/accepted_segments_*.csv'):
        a=np.genfromtxt(file,delimiter=',',names=True);polys=[];errs=[]
        for k in [1,2]:
            rows=a[a['segment']==k];z=rows['zeta'];ps=[Polynomial.fit(z,rows[c],5) for c in ['x','y','z']]
            errs.append(max(float(np.max(abs(p(z)-rows[c]))) for p,c in zip(ps,['x','y','z'])));polys.append(ps)
        assert max(errs)<2e-13,errs
        p,q=polys
        def point(ps,t):return np.array([f(t) for f in ps])
        shift=2*np.pi*np.round((point(q,.5)-point(p,.5))/(2*np.pi))
        def obj(z):
            d=point(p,z[0])-point(q,z[1])+shift;return float(d@d)
        def jac(z):
            d=point(p,z[0])-point(q,z[1])+shift
            return 2*np.array([d@point([f.deriv() for f in p],z[0]),-d@point([f.deriv() for f in q],z[1])])
        candidates=[]
        for x in [0.,.25,.5,.75,1.]:
            for y in [0.,.25,.5,.75,1.]:
                r=minimize(obj,[x,y],jac=jac,bounds=[(0,1),(0,1)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-13,'maxiter':500})
                candidates.append((r.fun,r.x.tolist(),str(r.message)))
        for fixed in [0.,1.]:
            for dim in [0,1]:
                z=lambda t:[fixed,t] if dim==0 else [t,fixed]
                r=minimize_scalar(lambda t:obj(z(t)),bounds=(0,1),method='bounded',options={'xatol':1e-14})
                candidates.append((r.fun,z(r.x),'explicit boundary minimization'))
        for x in [0.,1.]:
            for y in [0.,1.]:candidates.append((obj([x,y]),[x,y],'corner'))
        val,z,msg=min(candidates,key=lambda x:x[0]);u=point([f.deriv() for f in p],z[0]);v=point([f.deriv() for f in q],z[1])
        out[str(file.relative_to(S))]={'distance':float(np.sqrt(val)),'zeta':z,'angle_degrees':float(np.degrees(np.arccos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1,1)))),'polynomial_reconstruction_max_residual':max(errs),'candidate_count':len(candidates),'method':'25 bounded optimizer starts plus four independent boundary optimizations and four corners on reconstructed original quintic segment polynomials','minimum_method':msg,'gradient_at_minimum':jac(z).tolist(),'qualification':'Numerical multistart and nested-polygon cross-check; not a formal global polynomial minimum proof. No evolving geometry modified.'}
    (S/'analysis/continuous_distance_check.json').write_text(json.dumps(out,indent=2))
    with (S/'analysis/continuous_distance_parameters.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['run','segment_file','zeta_i','zeta_j','independent_distance'])
        for k,v in out.items():w.writerow([k.split('/')[1],k,*v['zeta'],v['distance']])
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
