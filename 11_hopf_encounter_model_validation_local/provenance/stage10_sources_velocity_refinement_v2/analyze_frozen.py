"""Independent continuous quintic geometry; no native closest-point routines."""
import os,sys,json,pathlib,math,time
sys.dont_write_bytecode=True
import numpy as np
from numpy.polynomial import polynomial as P
from scipy.spatial import cKDTree
from scipy.optimize import minimize, minimize_scalar
from geometric import check,curves
S=pathlib.Path(__file__).resolve().parent
L=2*np.pi
def stopped():
    return time.time()>float(os.environ.get('STUDY_DEADLINE','inf')) or pathlib.Path(os.environ.get('STUDY_STOP_FILE','/nonexistent')).exists()

class Spline:
    def __init__(self,name):
        self.name=name
        a=np.genfromtxt(S/'analysis/geometry'/f'{name}_segments.csv',delimiter=',',names=True)
        self.co=[];self.ts=[];self.ends=[];self.residual=0.
        for i in np.unique(a['segment']):
            r=a[a['segment']==i];xyz=np.column_stack([r[k] for k in ['x','y','z']]);origin=xyz[0]
            co=P.polyfit(r['zeta'],xyz-origin,5);co[0]+=origin
            self.residual=max(self.residual,float(abs(P.polyval(r['zeta'],co).T-xyz).max()))
            self.co.append(co);self.ts.append(r['t0'][0]);self.ends.append(r['t1'][0])
        self.co=np.array(self.co);self.ts=np.array(self.ts);self.ends=np.array(self.ends);self.dt=self.ends-self.ts
        self.period=self.ends[-1]-self.ts[0]
        self.sample_t=np.concatenate([t+d*np.arange(16)/16 for t,d in zip(self.ts,self.dt)])
        self.sample_x=np.array([self.eval(t) for t in self.sample_t]);self.tree=cKDTree(self.sample_x)
    def eval(self,t,d=0):
        t=(t-self.ts[0])%self.period+self.ts[0];i=min(np.searchsorted(self.ts,t,side='right')-1,len(self.co)-1)
        return P.polyval((t-self.ts[i])/self.dt[i],P.polyder(self.co[i],d))/self.dt[i]**d
    def closest(self,x):
        _,inds=self.tree.query(x,k=4);segments=set()
        for k in np.atleast_1d(inds):
            i=int(k)//16
            segments.update([(i-1)%len(self.co),i,(i+1)%len(self.co)])
        best=(float('inf'),0.)
        for i in segments:
            # Every stationary point of squared point-to-quintic distance,
            # plus endpoints. Independent of native clipped Newton iterations.
            co=self.co[i].copy();co[0]-=x;der=P.polyder(co);poly=np.zeros(1)
            for c,d in zip(co.T,der.T):poly=P.polyadd(poly,P.polymul(c,d))
            roots=P.polyroots(poly);zs=[0.,1.]+[r.real for r in roots if abs(r.imag)<1e-7 and 0<r.real<1]
            vals=np.linalg.norm(P.polyval(zs,co).T,axis=1);k=int(np.argmin(vals))
            if vals[k]<best[0]:best=(float(vals[k]),float(self.ts[i]+zs[k]*self.dt[i]))
        return best
    def curvature(self):
        records=[]
        for i,co in enumerate(self.co):
            d=P.polyder(co);dd=P.polyder(d)
            cross=[P.polysub(P.polymul(d[:,1],dd[:,2]),P.polymul(d[:,2],dd[:,1])),P.polysub(P.polymul(d[:,2],dd[:,0]),P.polymul(d[:,0],dd[:,2])),P.polysub(P.polymul(d[:,0],dd[:,1]),P.polymul(d[:,1],dd[:,0]))]
            num=np.zeros(1);met=np.zeros(1)
            for c in cross:num=P.polyadd(num,P.polymul(c,c))
            for c in d.T:met=P.polyadd(met,P.polymul(c,c))
            eq=P.polysub(P.polymul(P.polyder(num),met),3*P.polymul(num,P.polyder(met)))
            roots=P.polyroots(eq);zs=[0.,1.]+[r.real for r in roots if abs(r.imag)<1e-7 and 0<r.real<1]
            ks=np.sqrt(np.maximum(0,P.polyval(zs,num)))/P.polyval(zs,met)**1.5;k=int(np.argmax(ks))
            nodes,weights=np.polynomial.legendre.leggauss(20);length=np.sum(weights*np.linalg.norm(P.polyval((nodes+1)/2,d).T,axis=1))/2
            records.append(dict(segment=i+1,zeta=float(zs[k]),kappa=float(ks[k]),length=float(length),kappa_length=float(ks[k]*length)))
        return dict(maximum=max(r['kappa'] for r in records),kappa_length_max=max(r['kappa_length'] for r in records),violations=sum(r['kappa_length']>.5 for r in records),fit_residual=self.residual,segments=records)

def hausdorff(p,q):
    def directed(a,b):
        v=np.roll(b,-1,axis=0)-b;tree=cKDTree(b+v/2);_,idx=tree.query(a,k=6)
        w=a[:,None]-b[idx];u=v[idx];z=np.clip(np.sum(w*u,axis=-1)/np.sum(u*u,axis=-1),0,1)
        return float(np.min(np.linalg.norm(w-z[...,None]*u,axis=-1),axis=1).max())
    return max(directed(p,q),directed(q,p))

def compare_shape(name,reference='source',continuous=True):
    a=curves(S/'analysis/geometry'/f'{reference}.csv')[0];b=curves(S/'analysis/geometry'/f'{name}.csv')[0]
    vals=[hausdorff(a[::s],b[::s]) for s in (4,2,1)]
    out=dict(arclength_sample_counts=[2048,4096,8192],symmetric_polygon_distances=vals,sampling_change=abs(vals[-1]-vals[-2]))
    if continuous:
        sa=Spline(reference);sb=Spline(name);vv=[]
        for stride in (32,16):
            vv.append(max(max(sb.closest(x)[0] for x in a[::stride]),max(sa.closest(x)[0] for x in b[::stride])))
        out.update(continuous_target_sample_counts=[256,512],continuous_spline_distances=vv,continuous_sampling_change=abs(vv[-1]-vv[-2]),continuous_method='Point-to-quintic stationary roots, candidate intervals around four nearest dense-sample points; symmetric physical-arclength samples. Not certified global Hausdorff.')
    return out

def event_minima(name,factor=4):
    f=Spline(name);controls=[];bounds=[];params=[];arcs=[];lengths=[];total=0.
    # Bernstein convex-hull bounds cover each entire polynomial subinterval.
    # Their floating point construction is padded, but not formal interval arithmetic.
    for i,co in enumerate(f.co):
        for k in range(factor):
            aa=k/factor;bb=(k+1)/factor
            power=np.zeros_like(co)
            for j in range(6):
                for h in range(j+1):power[h]+=co[j]*math.comb(j,h)*aa**(j-h)*(bb-aa)**h
            bez=np.array([sum(power[j]*math.comb(h,j)/math.comb(5,j) for j in range(h+1)) for h in range(6)])
            lo=bez.min(0)-1e-11;hi=bez.max(0)+1e-11
            bounds.append((lo,hi));params.append((f.ts[i]+aa*f.dt[i],f.ts[i]+bb*f.dt[i]))
            nodes,weights=np.polynomial.legendre.leggauss(10)
            ell=np.sum(weights*np.linalg.norm(P.polyval((nodes+1)/2,P.polyder(power)).T,axis=1))/2
            arcs.append(total+ell/2);lengths.append(ell);total+=ell
    bounds=np.array(bounds);params=np.array(params);arcs=np.array(arcs);lengths=np.array(lengths)
    centers=bounds.mean(1);radii=(bounds[:,1]-bounds[:,0])/2;candidates=[]
    for i in range(len(params)):
        delta=centers[i]-centers[i+1:];delta-=L*np.round(delta/L)
        low=np.linalg.norm(np.maximum(0,np.abs(delta)-radii[i]-radii[i+1:]),axis=1)
        da=np.abs(arcs[i]-arcs[i+1:]);da=np.minimum(da,total-da)
        # Only prune if the entire pair is inside the excluded arclength neighborhood.
        keep=(low<.065)&(da+(lengths[i]+lengths[i+1:])/2>=.2)
        candidates.extend((i,int(j)) for j in np.nonzero(keep)[0]+i+1)
    results=[];attempts=0
    for i,j in candidates:
        if stopped():raise RuntimeError('Resource deadline')
        lo=np.array([params[i,0],params[j,0]]);dt=np.array([params[i,1]-params[i,0],params[j,1]-params[j,0]])
        def fun(z):
            t=lo+dt*z;x=f.eval(t[0])-f.eval(t[1]);x-=L*np.round(x/L)
            return .5*np.dot(x,x),np.array([np.dot(x,f.eval(t[0],1)),-np.dot(x,f.eval(t[1],1))])*dt
        r=minimize(fun,[.5,.5],jac=True,bounds=[(0,1),(0,1)],method='L-BFGS-B',options={'ftol':1e-15,'gtol':1e-13,'maxiter':80});attempts+=1
        t=lo+dt*r.x
        # Global periodic parameter evaluation checks stationarity across boundaries.
        for it in range(20):
            x=f.eval(t[0])-f.eval(t[1]);x-=L*np.round(x/L);u=f.eval(t[0],1);v=f.eval(t[1],1)
            grad=np.array([np.dot(x,u),-np.dot(x,v)])
            hess=np.array([[u@u+x@f.eval(t[0],2),-u@v],[-u@v,v@v-x@f.eval(t[1],2)]])
            if np.max(np.abs(grad))<1e-12:break
            if np.linalg.eigvalsh(hess).min()<=0:break
            step=np.linalg.solve(hess,grad)
            if np.max(np.abs(step))>.1:break
            t-=step
        dist=np.linalg.norm(x);stationarity=float(abs(grad).max());mineig=float(np.linalg.eigvalsh(hess).min())
        if dist>=.065 or stationarity>1e-8 or mineig<=0:continue
        # Arc coordinates from the dense parameter/arc map are only used for
        # exclusion/deduplication; minima themselves use exact polynomial curves.
        smid=params.mean(1);st=np.interp(t,smid,arcs);da=abs(st[0]-st[1]);gap=min(da,total-da)
        if gap<.2:continue
        t=np.sort((t-f.ts[0])%f.period+f.ts[0])
        if any(np.max(np.abs(t-np.array(e['parameters'])))<1e-6 for e in results):continue
        results.append(dict(parameters=t.tolist(),distance=float(dist),distance_core_radii=float(dist/.001),tangent_cosine=float(u@v/np.linalg.norm(u)/np.linalg.norm(v)),stationarity_residual=stationarity,hessian_min_eigenvalue=mineig,arclength_positions=st.tolist(),arclength_gap=float(gap)))
    return dict(factor=factor,subintervals=len(params),conservative_candidates=len(candidates),optimized_pairs=attempts,minima=sorted(results,key=lambda x:x['distance']),method='Padded Bernstein bounding boxes under nearest periodic image; subinterval bounded optimization plus continuous cross-boundary stationary/Hessian check; physical arclength exclusion 0.2 and parameter deduplication. Floating bounds/optimization are not a certified all-minima algorithm.')

def main():
    import tomllib
    reconstruction=tomllib.loads((S/'analysis/reconstruction.toml').read_text())
    result=dict(shape={},curvature={},geometric={})
    names=['source','floor0p008_a','floor0p008_b','floor0p004_a','floor0p004_b','resolved_a','resolved_b','resolved_a_zero_native','resolved_b_zero_native']
    names += [n for n in reconstruction if n.endswith('_native')]
    for name in names:
        if stopped():break
        result['curvature'][name]=Spline(name).curvature()
        if name!='source':result['shape'][name]=compare_shape(name,continuous=name.endswith('_native'))
        if name=='source' or name.endswith('_native'):
            result['geometric'][name]=check(S/'analysis/geometry'/f'{name}.csv')
        (S/'analysis/frozen_geometry.json').write_text(json.dumps(result,indent=2))
        print(name, result['shape'].get(name),flush=True)
    events={}
    for factor in (4,8):
        events[str(factor)]=event_minima('source',factor)
        (S/'analysis/initial_events.json').write_text(json.dumps(events,indent=2));print('events',factor,events[str(factor)],flush=True)
    # CSV is consumed by the Julia direct field and installed-rule audit.
    with (S/'analysis/event_targets.csv').open('w') as out:
        out.write('state,parameter_a,parameter_b\n')
        for r in events['8']['minima']:out.write('source,'+','.join(map(str,r['parameters']))+'\n')
if __name__=='__main__':main()
