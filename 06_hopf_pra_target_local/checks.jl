# Frozen state audits and independent continuation/refinement checks; no trajectory sweep.
include("dynamics.jl")
function evaluate(fs,p)
    setup=@timed a=fresh_fields(fs,p)
    warm=Float64[]
    for _=1:3
        push!(warm,@elapsed BiotSavart.compute_on_nodes!((velocity=a.vs,streamfunction=a.psi),a.cache,fs))
    end
    d=field_diagnostics(fs,a.vs,a.psi,p)
    (;a...,d,setup=setup.time,warm=median(warm))
end
function relvel(a,b)
    sqrt(sum(sum(abs2,v-w) for (vs,ws) in zip(a.vs,b.vs) for (v,w) in zip(vs,ws))/sum(sum(abs2,v) for vs in b.vs for v in vs))
end
function fieldchecks(files,tag)
    geomio=open(joinpath(STUDY,"analysis","geometry_scales_"*tag*".csv"),"w")
    println(geomio,"file,nodes,kappa_ds_4,kappa_ds_16,a_kappa_4,a_kappa_16,min_spacing,min_integrated_lia_over_a,kelvin_period,polygon_length")
    io=open(joinpath(STUDY,"analysis","field_"*tag*".csv"),"w")
    println(io,"file,nodes,mesh,H,H_q16,H_ref,H_tighter,v_L2,H_error,E_relative,ref_v_uncertainty,ref_H_uncertainty,ref_E_uncertainty,H_LIA_interpolated,H_LIA_nodal,setup_seconds,both_warm_seconds,pass")
    for file in files
        stopped() && break
        fs=deserialize(file);s=deepcopy(fs)
        ks=[maximum(f(i,j/n,CurvatureScalar()) for f in fs for i in eachindex(f) for j=0:n-1) for n in (4,16)]
        kds=[maximum(f(i,j/n,CurvatureScalar())*norm(f[i+1]-f[i]) for f in fs for i in eachindex(f) for j=0:n-1) for n in (4,16)]
        ds=minimum(norm(f[i+1]-f[i]) for f in fs for i in eachindex(f))
        localmin=minimum(minimum(BiotSavart._compute_subsegment_lengths(f,i,GaussLegendre(16),BiotSavart.lia_integration_limits(.2))) for f in fs for i in eachindex(f))/CORE
        println(geomio,join((file,sum(length,fs),kds...,(CORE.*ks)...,ds,localmin,BiotSavart.kelvin_wave_period(kbparams(),ds),sum(norm(f[i+1]-f[i]) for f in fs for i in eachindex(f))),','));flush(geomio)
        r=evaluate(fs,kbparams(64;rtol=1e-10,q=12));rr=evaluate(fs,kbparams(64;rtol=1e-12,q=16,support=8))
        for mesh in (32,48)
            b=evaluate(fs,kbparams(mesh));p=kbparams(mesh)
            dq=field_diagnostics(fs,b.vs,b.psi,p;q=16)
            localvs=map(similar∘nodes,fs)
            BiotSavart.compute_on_nodes!((velocity=localvs,),b.cache,fs;LIA=Val(:only))
            hl=Diagnostics.helicity(fs,localvs,p;quad=GaussLegendre(10))/GAMMA^2
            hn=Diagnostics.helicity(fs,localvs,p;quad=nothing)/GAMMA^2
            ev=relvel(b,r);eh=abs(b.d.H-r.d.H);ee=abs(b.d.E/r.d.E-1)
            println(io,join((file,sum(length,fs),mesh,b.d.H,dq.H,r.d.H,rr.d.H,ev,eh,ee,relvel(r,rr),abs(r.d.H-rr.d.H),abs(r.d.E/rr.d.E-1),hl,hn,b.setup,b.warm,ev<=1e-7&&eh<=1e-5&&ee<=1e-6),','));flush(io)
        end
        @assert all(nodes(f)==nodes(g)&&knots(f)==knots(g) for (f,g) in zip(fs,s))
        dense_write(joinpath(STUDY,"analysis","geo_"*tag*"_"*basename(file)*".csv"),fs;factor=12)
        println("field checked ",file);flush(stdout);GC.gc()
    end
    close(io);close(geomio)
end
function refinementcheck(file)
    fs=deserialize(file);out=Dict{String,Any}()
    c=BoundedCurvature(RefineBasedOnCurvature(0.5,0.2;ℓ_min=0.016,ℓ_max=0.06871543986413674),0.016,0.06871543986413674,6)
    # Test repeated INSERTIONS alone, comparing at identical original spline parameters.
    for (l,f0) in enumerate(fs)
        f=deepcopy(f0);ts=[(1-z)*knots(f)[i]+z*knots(f)[i+1] for i in eachindex(f) for z in (0.,0.125,0.25,0.5,0.75,0.875)]
        vals=f.(ts);passes=[]
        for pass=1:6
            a,r,loss=Filaments.refine!(f,CurvaturePhase(c,:insert))
            err=maximum(norm(f(t)-x) for (t,x) in zip(ts,vals))
            push!(passes,Dict("pass"=>pass,"added"=>a,"removed"=>r,"shape_error"=>err,"polygon_loss"=>loss,"nodes"=>length(f)))
            @assert r==0 && err<1e-10
            a==0&&break
        end
        out[string(l)]=passes
    end
    save_toml(joinpath(STUDY,"analysis","insertion_shape_check.toml"),out)
    # Segment distance symmetry and endpoint/parallel/skew controls.
    p=Vec3(0.,0.,0.);u=Vec3(1.,0.,0.)
    @assert segment_distance(p,u,Vec3(0.,1.,0.),u)==1
    @assert segment_distance(p,u,Vec3(2.,1.,0.),u)≈sqrt(2)
    @assert segment_distance(p,u,Vec3(0.5,-1.,0.),Vec3(0.,2.,0.))<1e-14
    @assert segment_distance(p,u,Vec3(0.5,-1.,1.),Vec3(0.,2.,0.))≈1
    println("insertion and segment-distance checks passed")
end
if ARGS[1]=="field"
    fieldchecks(ARGS[3:end],ARGS[2])
elseif ARGS[1]=="refinement"
    refinementcheck(ARGS[2])
end
