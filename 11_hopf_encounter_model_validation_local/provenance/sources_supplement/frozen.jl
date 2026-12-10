include("study_helpers.jl")
include("event_helpers.jl")
include("gate_helpers.jl")
periodic11(r)=r-BOX*round.(r/BOX)
# Near stationarity, squared-distance line search can stagnate at roundoff.
# Polish the tiny Newton correction using the gradient, retaining Hessian checks.
function polished_minimum(f,ta,tb)
    m=continuous_minimum(f,ta,tb)
    if m!==nothing;ta=m.ta;tb=m.tb;end
    for k=1:8
        r=periodic11(f(ta)-f(tb));u=f(ta,Derivative(1));v=f(tb,Derivative(1))
        grad=[dot(r,u),-dot(r,v)]
        H=[dot(u,u)+dot(r,f(ta,Derivative(2))) -dot(u,v);-dot(u,v) dot(v,v)-dot(r,f(tb,Derivative(2)))]
        @assert eigmin(Symmetric(H))>0
        step=H\grad
        maximum(abs,grad)<1e-13 && break
        @assert maximum(abs,step)<1e-5
        ta-=step[1];tb-=step[2]
    end
    continuous_minimum(f,ta,tb)
end
function scoord(f,t,ls=arclengths(f))
    i=clamp(searchsortedlast(collect(knots(f))[1:length(f)],t),1,length(f))
    z=(t-knots(f)[i])/(knots(f)[i+1]-knots(f)[i])
    sum(ls[1:i-1])+arcpart(f,i,0.,z,GaussLegendre(20))
end
function local_insert(fs,m)
    f=only(fs);ls=arclengths(f);cs=cumsum(ls).-ls/2;total=sum(ls)
    centers=[scoord(f,t,ls) for t in (m.ta,m.tb)]
    ts=[(knots(f)[i]+knots(f)[i+1])/2 for i in eachindex(f) if any(min(abs(cs[i]-c),total-abs(cs[i]-c))<.06 for c in centers)]
    insert_times(fs,ts)
end
function restored_init(fs,p)
    it=init(VortexFilamentProblem(deepcopy(fs),(T0,T0+1e-5),p),RK4();dt=1e-5,refinement=Filaments.NoRefinement(),reconnect=RC.NoReconnections(),adaptivity=AdaptBasedOnVelocity(.0006)|MaximumTimestep(.001)|AdaptBasedOnSegmentLength(.25),fold_periodic=false)
    before=shape_same_parameter(fs,it.fs)
    for (f,g) in zip(it.fs,fs);copyto!(f,g);end
    # No stepping or accepted-step map; recompute corrected fields explicitly.
    a=physical_fields(it.fs,p,SPEC)
    for (v,w) in zip(it.vs,a.vs);copyto!(nodes(v),w);Filaments.update_coefficients!(v;knots=knots(only(it.fs)));end
    native=[TS.estimate_timestep(c,it) for c in it.adaptivity.criteria]
    chord=minimum(norm(f[i+1]-f[i]) for f in it.fs for i in eachindex(f))
    actual=.25BiotSavart.kelvin_wave_period(p,chord)
    after=shape_same_parameter(fs,it.fs)
    @assert after[1]<1e-10
    # Frozen insertion can violate the native knot-based Kelvin criterion.
    # Retain signed restrictions; never evolve these diagnostic grids.
    Dict("initializer_parameter_errors"=>before,"restored_errors"=>after,"native_restrictions"=>native,"actual_chord_kelvin_bound"=>actual,"note"=>"Frozen geometry only; no time integration. Corrected field recomputed after restore.")
end
function evaluate(fs,m,p,spec)
    gs=insert_times(fs,[m.ta,m.tb]);g=only(gs);a=physical_fields(gs,p,spec)
    ids=[argmin(abs.(collect(knots(g))[1:length(g)].-t)) for t in (m.ta,m.tb)]
    @assert maximum(norm(g[i]-only(fs)(t)) for (i,t) in zip(ids,(m.ta,m.tb)))<1e-10
    r=periodic11(g[ids[1]]-g[ids[2]]);dv=a.vs[1][ids[1]]-a.vs[1][ids[2]];D=dot(r,dv)
    d=field_diagnostics(gs,a.vs,a.psi,p)
    err=shape_same_parameter(fs,gs)
    (;D,rate=D/norm(r),r,dv,nodes=length(g),errors=err,H=d.H,E=d.E,L=d.L)
end
function local_assumptions(f,m,h)
    ls=arclengths(f);kmax=maximum(f(i,z,CurvatureScalar()) for i in eachindex(f) for z in range(0,1;length=65))
    variations=Float64[];ks=Float64[]
    for t in (m.ta,m.tb)
        s=scoord(f,t,ls);u=f(t,Derivative(1));v=f(t,Derivative(2));b=cross(u,v)/norm(u)^3
        bins=[begin tt=arc_location(f,s+ds,ls);u=f(tt,Derivative(1));v=f(tt,Derivative(2));cross(u,v)/norm(u)^3 end for ds in range(-h,h;length=65)]
        push!(variations,maximum(norm(bb-b) for bb in bins));push!(ks,norm(b))
    end
    (;kmax,hk=h*kmax,variation=maximum(variations),relative=maximum(variations./max.(ks,eps())),target_kappa=ks)
end
function neighborhood_rows(io,name,rep,fs,m)
    f=only(fs);ls=arclengths(f);sa=scoord(f,m.ta,ls);sb=scoord(f,m.tb,ls);tot=sum(ls)
    gap=min(abs(sa-sb),tot-abs(sa-sb));@assert gap>.2
    for ell in (.004,.020)
        ts=[arc_location(f,s+z*ell,ls) for s in (sa,sb) for z in (-1,1)]
        am,ap,bm,bp=f.(ts);shift=BOX*round.((f(m.ta)-f(m.tb))/BOX);bm+=shift;bp+=shift
        before_chord=norm(ap-am)+norm(bp-bm);after=norm(bp-am)+norm(ap-bm)
        println(io,join((name,rep,ell,sa,sb,gap,4ell,before_chord,after,after<before_chord,after<4ell,ts...,am...,ap...,bm...,bp...),','));flush(io)
        open(joinpath(STUDY,"analysis",name*"_"*rep*"_neighborhood_"*string(ell)*".csv"),"w") do out
            println(out,"branch,arc_offset,x,y,z")
            for (branch,s) in enumerate((sa,sb)),ds in range(-ell,ell;length=129)
                x=f(arc_location(f,s+ds,ls));branch==2 && (x+=shift)
                println(out,join((branch,ds,x...),','))
            end
        end
    end
end
function shell_checks(fs,p)
    f=only(fs);spec=PhysicalLocal(.004;q=20,panels=8);ls=arclengths(f);vmax=0.;pmax=0.;count=0
    for i in eachindex(f)
        min(ls[mod1(i-1,length(f))],ls[i])>.004 || continue
        v,w=node_correction(f,i,p,spec,ls);vr,wr=shell_reference(f,i,p,spec)
        vmax=max(vmax,norm(v-vr));pmax=max(pmax,norm(w-wr));count+=1
    end
    Dict("eligible_nodes"=>count,"max_velocity_difference"=>vmax,"max_streamfunction_difference"=>pmax,"scope"=>"Signed shell versus full local accounting, wherever h fits adjacent intervals; same approximation, no physical reference")
end
function main()
    @assert Threads.nthreads()==4 && BLAS.get_num_threads()==1
    table=readdlm(joinpath(STUDY,"inputs/states.csv"),',';skipstart=1);p=kbparams();summary=isfile(joinpath(STUDY,"analysis/states.toml")) ? TOML.parsefile(joinpath(STUDY,"analysis/states.toml")) : Dict{String,Any}();gates=isfile(joinpath(STUDY,"analysis/gates.toml")) ? TOML.parsefile(joinpath(STUDY,"analysis/gates.toml")) : Dict{String,Any}();resuming=!isempty(summary)
    save_toml(joinpath(STUDY,"analysis/environment.toml"),merge(identity(),Dict("R"=>1.,"L"=>BOX,"Gamma"=>GAMMA,"a"=>CORE,"Delta"=>DELTA,"source_q"=>10,"near_q"=>10,"diagnostic_q"=>10,"mesh"=>32,"rtol"=>1e-8,"NUFFT_sigma"=>1.5,"NUFFT_support"=>6,"integrator"=>"RK4 (no evolution)","h_values"=>[.004,.005,.006])))
    open(joinpath(STUDY,"analysis/fields.csv"),resuming ? "a" : "w") do io
    open(joinpath(STUDY,"analysis/neighborhoods.csv"),resuming ? "a" : "w") do nio
        !resuming && println(io,"state,time,elapsed,representation,h,q,panels,nodes,distance,D,rate,rate_R_over_Gamma,tangent_cosine,stationarity,hessian_min,rx,ry,rz,dvx,dvy,dvz,kappa_a,kappa_b,kappa_max,h_kappa_max,binormal_variation,binormal_relative_variation,position_error,d1_error,d2_error,H_over_Gamma2,energy,length,wall_seconds")
        !resuming && println(nio,"state,representation,half_length,arc_a,arc_b,arc_gap,removed_arclength,old_chord_length,exchange_chord_length,chord_decreases,arc_decreases,ta_minus,ta_plus,tb_minus,tb_plus,amx,amy,amz,apx,apy,apz,bmx,bmy,bmz,bpx,bpy,bpz")
        for row in eachrow(table)
            stopped() && error("Budget stop before completed matrix")
            name=string(row[1]);haskey(summary,name) && continue;cp=deserialize(joinpath(STUDY,"inputs",name*".jls"));fs=cp.fs;f=only(fs)
            @assert abs(cp.time.t-Float64(row[4]))<1e-14 && cp.time.nstep==Int(row[3])
            @assert cp.configuration==TOML.parsefile(joinpath(STUDY,"inputs",name*"_config.toml"))
            @assert cp.exact_coefficients_and_knots && cp.configuration["policy"]=="fixed" && cp.configuration["h"]==.004
            @assert cp.configuration["manifest_sha256"]==identity()["manifest_sha256"]
            if name in ("a_00","b_00")
                saved=deserialize(joinpath(STUDY,"inputs",name=="a_00" ? "resolved_a.jls" : "resolved_b.jls"))
                @assert shape_same_parameter(fs,saved)[1]<1e-12
            end
            m=polished_minimum(f,Float64(row[5]),Float64(row[6]));@assert m!==nothing && m.residual<1e-10
            inserted=local_insert(fs,m);errs=shape_same_parameter(fs,inserted)
            kerr=maximum(abs(f(t,CurvatureScalar())-only(inserted)(t,CurvatureScalar())) for i in eachindex(f) for z in range(0,1;length=9) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],))
            @assert errs[1]<1e-10 && errs[2]<1e-9 && errs[3]<1e-7 && kerr<1e-7
            info=Dict{String,Any}("time"=>cp.time.t,"elapsed"=>cp.time.t-T0,"step"=>cp.time.nstep,"time_contents"=>repr(cp.time),"stats_contents"=>repr(cp.stats),"source_configuration"=>cp.configuration,"distance"=>m.distance,"minimum_parameters"=>[m.ta,m.tb],"same_parameter_geometry_errors"=>errs,"curvature_error"=>kerr,"nodes"=>length(f),"inserted_nodes"=>length(only(inserted)))
            for (rep,gs) in (("saved",fs),("inserted",inserted))
                info[rep*"_initialization"]=restored_init(gs,p)
                mm=polished_minimum(only(gs),m.ta,m.tb);@assert mm!==nothing
                info[rep*"_minimum_shift"]=max(norm(only(gs)(mm.ta)-f(m.ta)),norm(only(gs)(mm.tb)-f(m.tb)))
                neighborhood_rows(nio,name,rep,gs,mm)
                for h in (.004,.005,.006)
                    assumptions=local_assumptions(only(gs),mm,h)
                    # q10 is the baseline affected-region comparison. All h use tight q20.
                    variants=h==.004 ? [(10,4),(20,8)] : [(20,8)]
                    ds=Float64[]
                    for (q,panels) in variants
                        stopped() && error("Budget stop during field matrix")
                        wall=@elapsed result=evaluate(gs,mm,p,PhysicalLocal(h;q,panels));push!(ds,result.D)
                        println(io,join((name,cp.time.t,cp.time.t-T0,rep,h,q,panels,result.nodes,mm.distance,result.D,result.rate,result.rate/GAMMA,mm.cosine,mm.residual,mm.mineig,result.r...,result.dv...,assumptions.target_kappa...,assumptions.kmax,assumptions.hk,assumptions.variation,assumptions.relative,result.errors...,result.H,result.E,result.L,wall),','));flush(io)
                    end
                    if length(ds)==2 && abs(ds[2]-ds[1])>2.6e-5
                        wall=@elapsed result=evaluate(gs,mm,p,PhysicalLocal(h;q=24,panels=16))
                        println(io,join((name,cp.time.t,cp.time.t-T0,rep,h,24,16,result.nodes,mm.distance,result.D,result.rate,result.rate/GAMMA,mm.cosine,mm.residual,mm.mineig,result.r...,result.dv...,assumptions.target_kappa...,assumptions.kmax,assumptions.hk,assumptions.variation,assumptions.relative,result.errors...,result.H,result.E,result.L,wall),','));flush(io)
                    end
                end
                if name in ("a_00","a_15","b_15")
                    a=physical_fields(gs,p,PhysicalLocal(.004;q=20,panels=8))
                    gates[name*"_"*rep]=audit_rules(name*"_"*rep,gs,a)
                    save_toml(joinpath(STUDY,"analysis/gates.toml"),gates)
                end
            end
            if name in ("a_00","a_15");info["shell"]=shell_checks(fs,p);end
            export_geometry(name,fs)
            if name=="a_15";export_geometry(name*"_inserted",inserted);serialize(joinpath(STUDY,"inputs/a_15_inserted.jls"),inserted);end
            summary[name]=info;save_toml(joinpath(STUDY,"analysis/states.toml"),summary)
            println("completed ",name," distance=",m.distance," exact representation errors=",errs);flush(stdout)
        end
    end
    end
    save_toml(joinpath(STUDY,"analysis/frozen_complete.toml"),Dict("complete"=>true,"states"=>length(summary),"ended_epoch"=>time(),"evolved"=>false,"mutations"=>0,"bridge_constructed"=>false))
end
if abspath(PROGRAM_FILE)==@__FILE__; main(); end
