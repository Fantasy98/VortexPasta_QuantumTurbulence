# Retained Stage 09 polygon screen; continuous/direct confirmation is mandatory.
function closest_segments(w,u,v)
    a=dot(u,u);b=dot(u,v);c=dot(v,v);d=dot(u,w);e=dot(v,w)
    candidates=((0.,clamp(e/c,0.,1.)),(1.,clamp((e+b)/c,0.,1.)),
                (clamp(-d/a,0.,1.),0.),(clamp((b-d)/a,0.,1.),1.))
    best=(Inf,0.,0.)
    for (s,t) in candidates
        r=norm(w+s*u-t*v);r<best[1] && (best=(r,s,t))
    end
    den=a*c-b*b
    if den>eps()*a*c
        s=(b*e-c*d)/den;t=(a*e-b*d)/den
        if 0<=s<=1 && 0<=t<=1
            r=norm(w+s*u-t*v);r<best[1] && (best=(r,s,t))
        end
    end
    best
end

function event_monitor(fs,vs;factor=2,candidates_io=nothing)
    @assert length(fs)==1 "Topology changed in prescribed-cut experiment"
    f=fs[1];vf=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)))
    copyto!(nodes(vf),vs[1]);Filaments.update_coefficients!(vf;knots=knots(f))
    xs=[f(i,z/factor) for i in eachindex(f) for z=0:factor-1]
    vv=[vf(i,z/factor) for i in eachindex(f) for z=0:factor-1]
    us=[xs[mod1(i+1,length(xs))]-xs[i] for i in eachindex(xs)]
    lens=norm.(us);arc=cumsum(lens).-lens/2;total=sum(lens)
    best=Inf;relevant=0;near=0;approachmin=Inf
    function stationary(r,dirs,k,z,sgn)
        # Require a local minimum across neighboring polyline intervals, not
        # merely a minimum constrained to one arbitrary knot interval.
        n=length(dirs);tol=1e-10*norm(r)
        dl=sgn*dot(r,dirs[z<1e-8 ? mod1(k-1,n) : k])/norm(dirs[z<1e-8 ? mod1(k-1,n) : k])
        dr=sgn*dot(r,dirs[z>1-1e-8 ? mod1(k+1,n) : k])/norm(dirs[z>1-1e-8 ? mod1(k+1,n) : k])
        dl<=tol && dr>=-tol
    end
    for i in eachindex(xs),j=i+1:length(xs)
        da=abs(arc[i]-arc[j]);gap=min(da,total-da)-(lens[i]+lens[j])/2
        gap>=.2 || continue
        w=xs[i]-xs[j];w-=BOX*round.(w/BOX)
        lower=norm(w+(us[i]-us[j])/2)-(lens[i]+lens[j])/2
        lower<max(.08,best) || continue
        dist,s,t=closest_segments(w,us[i],us[j]);best=min(best,dist)
        if dist<.06
            near+=1
            dv=(1-s)*vv[i]+s*vv[mod1(i+1,length(vv))]-(1-t)*vv[j]-t*vv[mod1(j+1,length(vv))]
            approach=dot(w+s*us[i]-t*us[j],dv);approachmin=min(approachmin,approach)
            ca=dot(us[i],us[j])/(lens[i]*lens[j])
            r=w+s*us[i]-t*us[j]
            if approach< -1e-8 && ca<.97 && stationary(r,us,i,s,1) && stationary(r,us,j,t,-1)
                relevant+=1
                if candidates_io!==nothing
                    ii=div(i-1,factor)+1;zi=(mod(i-1,factor)+s)/factor
                    jj=div(j-1,factor)+1;zj=(mod(j-1,factor)+t)/factor
                    println(candidates_io,join((factor,ii,zi,jj,zj,dist,approach,ca,gap),','))
                end
            end
        end
    end
    (;distance=best,relevant,near,approachmin)
end
