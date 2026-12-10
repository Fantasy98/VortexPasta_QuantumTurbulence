#!/usr/bin/env python3
"""Independent per-segment polynomial reconstruction and curvature extrema."""
import json,pathlib,sys
sys.dont_write_bytecode=True
import numpy as np
from numpy.polynomial import polynomial as P
S=pathlib.Path(__file__).resolve().parent
a=np.genfromtxt(S/'analysis/geometry/shared_initial_segments.csv',delimiter=',',names=True)
maximum=0.;sampled={k:0. for k in (8,16,32,64)};fit_error=0.;records=[]
for segment in np.unique(a['segment']):
    r=a[a['segment']==segment];z=r['zeta'];xyz=np.column_stack([r[k] for k in ('x','y','z')]);origin=xyz[0]
    co=np.polynomial.polynomial.polyfit(z,xyz-origin,5)
    fit_error=max(fit_error,float(abs(P.polyval(z,co).T-(xyz-origin)).max()))
    d=P.polyder(co);dd=P.polyder(d)
    cross=[P.polysub(P.polymul(d[:,1],dd[:,2]),P.polymul(d[:,2],dd[:,1])),P.polysub(P.polymul(d[:,2],dd[:,0]),P.polymul(d[:,0],dd[:,2])),P.polysub(P.polymul(d[:,0],dd[:,1]),P.polymul(d[:,1],dd[:,0]))]
    numerator=np.array([0.]);metric=np.array([0.])
    for c in cross:numerator=P.polyadd(numerator,P.polymul(c,c))
    for c in d.T:metric=P.polyadd(metric,P.polymul(c,c))
    stationary=P.polysub(P.polymul(P.polyder(numerator),metric),3*P.polymul(numerator,P.polyder(metric)))
    roots=P.polyroots(stationary);zs=[0.,1.]+[float(x.real) for x in roots if abs(x.imag)<1e-7 and 0<x.real<1]
    def curvature(x):return np.sqrt(np.maximum(0,P.polyval(x,numerator)))/P.polyval(x,metric)**1.5
    values=curvature(np.array(zs));idx=int(np.argmax(values));m=float(values[idx]);maximum=max(maximum,m)
    records.append(dict(segment=int(segment),zeta=zs[idx],kappa_max=m))
    for n in sampled:sampled[n]=max(sampled[n],float(curvature(np.arange(n)/n).max()))
out=dict(maximum_curvature=maximum,sampled_maxima=sampled,max_polynomial_fit_residual=fit_error,max_h_kappa={str(h):h*maximum for h in (.004,.008,.016)},method='Degree-five segment reconstructed from six exact spline evaluations; all real roots in[0,1] of derivative of squared curvature, plus endpoints. Floating polynomial-root computation, not a rigorous interval bound.',largest=sorted(records,key=lambda x:x['kappa_max'],reverse=True)[:8])
(S/'analysis/continuous_scale_audit.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
