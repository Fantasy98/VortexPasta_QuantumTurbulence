#!/usr/bin/env python3
"""Independent exact segment distances on periodic spline polygon samples."""
import os,sys,pathlib,itertools,json,time
os.environ['OPENBLAS_NUM_THREADS']='1';sys.dont_write_bytecode=True
import numpy as np
S=pathlib.Path(__file__).resolve().parent
sys.path.insert(0,str(S))
from geometric import curves,check
L=2*np.pi

def dsegment(w,u,v):
    a=np.sum(u*u,axis=-1);b=np.sum(u*v,axis=-1);c=np.sum(v*v,axis=-1)
    d=np.sum(u*w,axis=-1);e=np.sum(v*w,axis=-1)
    norm=lambda x:np.linalg.norm(x,axis=-1)
    out=np.minimum.reduce([norm(w-np.clip(e/c,0,1)[...,None]*v),norm(w+u-np.clip((e+b)/c,0,1)[...,None]*v),norm(w+np.clip(-d/a,0,1)[...,None]*u),norm(w-v+np.clip((b-d)/a,0,1)[...,None]*u)])
    den=a*c-b*b;valid=den>np.finfo(float).eps*a*c
    ss=np.divide(b*e-c*d,den,out=np.zeros_like(den),where=valid);tt=np.divide(a*e-b*d,den,out=np.zeros_like(den),where=valid)
    ok=valid&(ss>=0)&(ss<=1)&(tt>=0)&(tt<=1)
    interior=norm(w+ss[...,None]*u-tt[...,None]*v)
    return np.where(ok,np.minimum(out,interior),out)

def separation(qs,exclude=L/6):
    best=np.inf
    shifts=[np.zeros(3)]+[L*np.array(s) for s in itertools.product((-1,0,1),repeat=3) if s!=(0,0,0)]
    for li,p in enumerate(qs):
        u=np.roll(p,-1,axis=0)-p;u-=L*np.round(u/L);ell=np.linalg.norm(u,axis=1)
        arc=np.cumsum(ell)-ell/2;tot=ell.sum()
        for lj in range(li,len(qs)):
            q=qs[lj];v=np.roll(q,-1,axis=0)-q;v-=L*np.round(v/L);fl=np.linalg.norm(v,axis=1)
            for start in range(0,len(p),96):
                pp=p[start:start+96,None,:];uu=u[start:start+96,None,:]
                mask=np.ones((len(pp),len(q)),dtype=bool)
                if li==lj:
                    da=np.abs(arc[start:start+96,None]-arc[None,:]);da=np.minimum(da,tot-da)
                    gap=da-(ell[start:start+96,None]+ell[None,:])/2
                    mask=gap>=exclude
                mid=pp+uu/2-(q[None]+v[None]/2);mid-=L*np.round(mid/L)
                for shift in shifts:
                    # Folded midpoint differences lie in [-L/2,L/2]^3.
                    # Every noncentral image center is at least L/2 away;
                    # subtract the two segment half-lengths for a rigorous bound.
                    if np.any(shift) and best+(ell[start:start+96].max()+fl.max())/2<L/2:continue
                    delta=mid-shift
                    lower=np.linalg.norm(delta,axis=-1)-(ell[start:start+96,None]+fl[None,:])/2
                    use=mask&(lower<best)
                    if not np.any(use):continue
                    w=delta-uu/2+v[None]/2
                    us=np.broadcast_to(uu,w.shape)[use];vs=np.broadcast_to(v[None],w.shape)[use]
                    best=min(best,float(np.min(dsegment(w[use],us,vs))))
    return best

def controls():
    p=np.zeros(3);u=np.array([1.,0,0]);v=np.array([0.,2,0])
    for q,vel,expected in [(np.array([0.,1,0]),u,1.),(np.array([2.,1,0]),u,np.sqrt(2)),(np.array([.5,-1,0]),v,0.),(np.array([.5,-1,1]),v,1.)]:
        assert abs(dsegment(p-q,u,vel)-expected)<1e-12
        assert abs(dsegment(q-p,vel,u)-expected)<1e-12
    # Nearest endpoint alone fails for some boundary-crossing segments; 27-image search covers them.
    p=np.array([[.02,0,0],[.02,.1,0],[.1,.1,0],[.1,0,0]])
    q=p+np.array([L-.1,0,0])
    d=separation([p,q]);assert abs(d-.02)<1e-12,d
    return True

def main():
    controls();out={}
    dest=S/'analysis/geometry_distance_checks.json'
    if dest.exists():out=json.loads(dest.read_text())
    for arg in sys.argv[1:]:
        if time.time()>float(os.environ.get("STUDY_DEADLINE","inf")) or pathlib.Path(os.environ.get("STUDY_STOP_FILE","/nonexistent")).exists():break
        f=pathlib.Path(arg).resolve();qs=curves(f)
        # Dense files contain 12 samples/original interval. Nested strides 4,2 give 3/6 samples.
        ds=[separation([q[::k] for q in qs]) for k in (4,2)]
        key=str(f.relative_to(S));out[key]=dict(distances=ds,sampling_difference=abs(ds[1]-ds[0]),physical_arclength_exclusion=L/6,periodic_images='27 surrounding nearest midpoint image; exact constrained segment minimization',interpretation='sampled-spline polygon distances, not exact continuous spline minima')
        dest.write_text(json.dumps(out,indent=2)+'\n');print(key,out[key],flush=True)
if __name__=='__main__':main()
