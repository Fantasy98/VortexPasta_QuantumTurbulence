include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")
const TS=VortexPasta.Timestepping
const T0=.6219648108727406
const HMAX=1.4*2sin(π/128)
const SPEC=PhysicalLocal(.004)

function arc_location(f,s,lengths)
    s=mod(s,sum(lengths)); cs=[0.;cumsum(lengths)]
    j=min(searchsortedlast(cs,s),length(f)); rem=s-cs[j]
    lo=0.;hi=1.;z=rem/lengths[j]
    for k=1:40
        err=arcpart(f,j,0.,z,GaussLegendre(20))-rem
        abs(err)<2e-13 && break
        if err>0;hi=z;else;lo=z;end
        metric=(knots(f)[j+1]-knots(f)[j])*norm(f(j,z,Derivative(1)))
        zz=z-err/metric;z=lo<zz<hi ? zz : (lo+hi)/2
    end
    (1-z)*knots(f)[j]+z*knots(f)[j+1]
end
arclengths(f)=[arcpart(f,j,0.,1.,GaussLegendre(20)) for j in eachindex(f)]
function export_geometry(name,fs;n=8192)
    dir=joinpath(STUDY,"analysis/geometry")
    open(joinpath(dir,name*".csv"),"w") do io
        println(io,"loop,node,x,y,z")
        for (l,f) in enumerate(fs)
            ls=arclengths(f)
            for k=0:n-1
                t=arc_location(f,k*sum(ls)/n,ls)
                println(io,join((l,k+1,f(t)...),','))
            end
        end
    end
    open(joinpath(dir,name*"_segments.csv"),"w") do io
        println(io,"loop,segment,zeta,t0,t1,x,y,z")
        for (l,f) in enumerate(fs),i in eachindex(f),z in range(0,1;length=6)
            println(io,join((l,i,z,knots(f)[i],knots(f)[i+1],f(i,z)...),','))
        end
    end
end
function shape_same_parameter(fs,gs)
    [maximum(norm(f(t,Derivative(d))-g(t,Derivative(d))) for (f,g) in zip(fs,gs) for i in eachindex(f) for z in (0.,.125,.25,.375,.5,.625,.75,.875) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],)) for d=0:2]
end
function velocity_spline(f,v)
    g=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)))
    copyto!(nodes(g),v);Filaments.update_coefficients!(g;knots=knots(f));g
end
function insert_times(fs,times)
    gs=deepcopy(fs);g=only(gs)
    for t in sort(unique(times);rev=true)
        i=clamp(searchsortedlast(collect(knots(g))[1:length(g)],t),1,length(g))
        z=(t-knots(g)[i])/(knots(g)[i+1]-knots(g)[i])
        if 1e-10<z<1-1e-10
            Filaments.insert_node!(g,i,z)
            Filaments.update_after_changing_nodes!(g;removed=false)
        end
    end
    @assert sum(length,gs)<=1024
    gs
end
function direct_targets(fs,times,p=kbparams())
    gs=insert_times(fs,times);a=physical_fields(gs,p,SPEC);g=only(gs)
    ids=[argmin(abs.(collect(knots(g))[1:length(g)].-t)) for t in times]
    @assert maximum(norm(g[i]-only(fs)(t)) for (i,t) in zip(ids,times))<1e-10
    (;velocities=[a.vs[1][i] for i in ids],shape_error=shape_same_parameter(fs,gs),nodes=length(g))
end
function mesh_stats(fs;floor=.008)
    ks=Float64[];kds=Float64[];ds=Float64[];arc=Float64[]
    for f in fs,i in eachindex(f)
        k=maximum(f(i,z,CurvatureScalar()) for z in range(0,1;length=65))
        d=norm(f[i+1]-f[i]);ell=arcpart(f,i,0.,1.,GaussLegendre(20))
        push!(ks,k);push!(kds,k*ell);push!(ds,d);push!(arc,ell)
    end
    Dict("nodes"=>sum(length,fs),"kappa_max"=>maximum(ks),"kappa_arclength_max"=>maximum(kds),"target_violations"=>count(>(.5),kds),"ds_min"=>minimum(ds),"ds_max"=>maximum(ds),"arc_min"=>minimum(arc),"below_floor"=>count(<(floor*(1-1e-10)),ds))
end
function pre_refine(fs;floor=.008,target=.5,seed=false)
    gs=deepcopy(fs);actions=Int[]
    # Alternate representation adds only local quarter/three-quarter knots,
    # not a global doubling. Both then use the same geometric criterion.
    if seed
        f=only(gs);ts=Float64[]
        for i in eachindex(f)
            k=maximum(f(i,z,CurvatureScalar()) for z in range(0,1;length=17))
            if k>4 && minimum(norm(f(i,b)-f(i,a)) for (a,b) in ((0.,.25),(.25,.75),(.75,1.)))>=floor
                append!(ts,[(1-z)*knots(f)[i]+z*knots(f)[i+1] for z in (.25,.75)])
            end
        end
        gs=insert_times(gs,ts)
    end
    for pass=1:12
        added=0
        for f in gs
            todo=Int[]
            for i in eachindex(f)
                k=maximum(f(i,z,CurvatureScalar()) for z in range(0,1;length=65))
                ell=arcpart(f,i,0.,1.,GaussLegendre(20));m=f(i,.5)
                if (k*ell>target || ell>HMAX) && min(norm(m-f[i]),norm(f[i+1]-m))>=floor
                    push!(todo,i)
                end
            end
            @assert sum(length,gs)+length(todo)<=1024
            for i in reverse(todo);Filaments.insert_node!(f,i,.5);end
            !isempty(todo) && Filaments.update_after_changing_nodes!(f;removed=false)
            added+=length(todo)
        end
        push!(actions,added);added==0 && break
    end
    gs,actions
end
function interp_metrics(fs,a,times,reference;subset=1:length(times))
    f=only(fs);vf=velocity_spline(f,a.vs[1]);dn=Float64[];rn=Float64[];dt=Float64[];rt=Float64[];rv=Float64[]
    for k in subset
        t=times[k];v=reference[k];d=vf(t)-v;u=normalize(f(t,Derivative(1)))
        push!(dn,norm(d-dot(d,u)*u));push!(rn,norm(v-dot(v,u)*u))
        push!(dt,abs(dot(d,u)));push!(rt,abs(dot(v,u)));push!(rv,norm(v))
    end
    Dict("normal_relative_L2"=>norm(dn)/norm(rn),"normal_max_absolute"=>maximum(dn),"normal_max_over_peak"=>maximum(dn)/maximum(rn),"tangent_relative_L2"=>norm(dt)/norm(rt),"tangent_relative_total"=>norm(dt)/norm(rv),"tangent_max_absolute"=>maximum(dt),"targets"=>length(subset))
end
