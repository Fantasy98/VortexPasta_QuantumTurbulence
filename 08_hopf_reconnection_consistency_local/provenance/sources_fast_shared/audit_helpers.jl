function insert_midpoints(fs)
    out=deepcopy(fs)
    @assert 2sum(length,out)<=1024
    for f in out
        for i in reverse(eachindex(f));Filaments.insert_node!(f,i,0.5);end
        Filaments.update_after_changing_nodes!(f;removed=false)
    end
    out
end
function shared_shape_error(fs,gs)
    maximum(norm(f(t)-g(t)) for (f,g) in zip(fs,gs) for i in eachindex(f) for z in (0.,.125,.25,.5,.75,.875) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],))
end
function shared_velocity(fs,gs,a,b)
    dv2=0.;ref2=0.;dn2=0.;rn2=0.;dt2=0.;maxn=0.
    for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f)
        t=knots(f)[i];j=findfirst(k->abs(knots(g)[k]-t)<1e-12,eachindex(g))
        @assert j!==nothing
        tangent=normalize(f[i,Derivative(1)])
        dv=b.vs[l][j]-a.vs[l][i];v=a.vs[l][i]
        dn=dv-dot(dv,tangent)*tangent;vn=v-dot(v,tangent)*tangent
        dv2+=sum(abs2,dv);ref2+=sum(abs2,v);dn2+=sum(abs2,dn);rn2+=sum(abs2,vn);dt2+=dot(dv,tangent)^2;maxn=max(maxn,norm(dn))
    end
    (;vrel=sqrt(dv2/ref2),normal_rel=sqrt(dn2/rn2),tangent_rel_total=sqrt(dt2/ref2),max_normal=maxn)
end
function evaluate_audit(fs,p;frac=.2)
    a=fresh_fields(fs,p)
    h=Diagnostics.helicity(fs,a.vs,p;quad=GaussLegendre(10))/GAMMA^2
    h16=Diagnostics.helicity(fs,a.vs,p;quad=GaussLegendre(16))/GAMMA^2
    hn=Diagnostics.helicity(fs,a.vs,p;quad=nothing)/GAMMA^2
    lia=map(similar∘nodes,fs)
    BiotSavart.compute_on_nodes!((velocity=lia,),a.cache,fs;LIA=Val(:only))
    hl=Diagnostics.helicity(fs,lia,p;quad=GaussLegendre(16))/GAMMA^2
    hln=Diagnostics.helicity(fs,lia,p;quad=nothing)/GAMMA^2
    ls=[minimum(BiotSavart._compute_subsegment_lengths(f,i,GaussLegendre(16),BiotSavart.lia_integration_limits(frac))) for f in fs for i in eachindex(f)]
    ks=[maximum(f(i,z,CurvatureScalar()) for z in (0.,.25,.5,.75,1.)) for f in fs for i in eachindex(f)]
    (;a...,h,h16,hn,hl,hln,local_core_min=minimum(ls)/CORE,local_curvature_max=maximum(ls.*ks))
end
function export_common(file,fs,gs;factor=12)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f),j=0:factor-1
            t=(1-j/factor)*knots(f)[i]+j/factor*knots(f)[i+1]
            println(io,join((l,(i-1)*factor+j+1,g(t)...),','))
        end
    end
end
