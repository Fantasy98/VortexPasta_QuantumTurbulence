const LOAD_START=time()
include("common.jl")
using Serialization
const LOAD_SECONDS=time()-LOAD_START
const RUN_DIR=Ref("")
const CURRENT=Ref{Any}(nothing)
const CUT_IO=Ref{Any}(nothing)
const AUDIT_IO=Ref{Any}(nothing)
periodic(d)=d.-BOX.*round.(d./BOX)

# Robust clamped finite-segment distance: interior stationary point and four edges.
function segment_distance(p,u,q,v)
    w=p-q; a=dot(u,u); b=dot(u,v); c=dot(v,v); d=dot(u,w); e=dot(v,w)
    a>0 && c>0 || error("degenerate segment")
    best=minimum((norm(w-clamp(e/c,0.,1.)*v),norm(w+u-clamp((e+b)/c,0.,1.)*v),
                  norm(w+clamp(-d/a,0.,1.)*u),norm(w-v+clamp((b-d)/a,0.,1.)*u)))
    den=a*c-b*b
    if den>eps()*a*c
        s=(b*e-c*d)/den;t=(a*e-b*d)/den
        if 0<=s<=1 && 0<=t<=1;best=min(best,norm(w+s*u-t*v));end
    end
    best
end
function dense_write(file,fs;factor=12)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,f) in enumerate(fs),i in eachindex(f),j=0:factor-1
            println(io,join((l,(i-1)*factor+j+1,f(i,j/factor)...),','))
        end
    end
end
function save_geometry(stem,fs)
    write_curves(joinpath(RUN_DIR[],stem*".csv"),fs)
    serialize(joinpath(RUN_DIR[],stem*".jls"),fs)
    dense_write(joinpath(RUN_DIR[],stem*"_dense.csv"),fs)
end
function audit_state(iter,fs,stage; save=true)
    f=deepcopy(fs); p=iter.prob.p
    field=fresh_fields(f,p) # Independent buffers and recomputed field on this geometry.
    d=field_diagnostics(f,field.vs,field.psi,p)
    println(AUDIT_IO[],join((iter.t,iter.t+iter.dt,iter.nstep,stage,d.H,d.E,d.L,length(f),sum(length,f),iter.stats.reconnection_count,sum(norm(g[i+1]-g[i]) for g in f for i in eachindex(g)),iter.stats.reconnection_length_loss,iter.stats.refinement_length_loss),','));flush(AUDIT_IO[])
    save && save_geometry(@sprintf("operation_%08d_%s",iter.nstep,stage),f)
end
function export_cut_segments(iter,f,g,i,j;method)
    best=Filaments.find_min_distance(f,g,i,j;periods=(BOX,BOX,BOX),maxiter=50,rtol=1e-12)
    tx=f(i,best.ζx,Derivative(1));ty=g(j,best.ζy,Derivative(1))
    path=joinpath(RUN_DIR[],"accepted_geometry.csv");new=!isfile(path)
    open(path,"a") do io
        new&&println(io,"method,step,t_before,t_after,curved_distance,angle_degrees,zeta_i,zeta_j")
        println(io,join((method,iter.nstep,iter.t,iter.t+iter.dt,norm(best.d⃗),acosd(clamp(dot(tx,ty)/(norm(tx)*norm(ty)),-1.,1.)),best.ζx,best.ζy),','))
    end
    open(joinpath(RUN_DIR[],@sprintf("accepted_segments_%08d.csv",iter.nstep)),"w") do io
        println(io,"segment,zeta,x,y,z")
        for (k,h,idx) in ((1,f,i),(2,g,j)),z in range(0,1;length=129)
            println(io,join((k,z,h(idx,z)...),','))
        end
    end
end
function record_event(xs,is,js,Ls,before,after)
    iter=CURRENT[]
    x=xs[is[1]];y=x+periodic(xs[js[1]]-x)
    u=periodic(xs[is[2]]-x);v=periodic(xs[js[2]]-xs[js[1]])
    cosang=clamp(dot(u,v)/(norm(u)*norm(v)),-1.,1.)
    kappas=Float64[]
    for target in (x,y)
        best=Inf;k=NaN
        for f in iter.fs,i in eachindex(f)
            dist=norm(periodic(f[i]-target))
            if dist<best;best=dist;k=f[i,CurvatureScalar()];end
        end
        push!(kappas,k)
    end
    println(CUT_IO[],join((iter.t,iter.t+iter.dt,iter.nstep,is...,js...,cosang,acosd(cosang),norm(u),norm(v),segment_distance(x,u,y,v),kappas...,kappas[1]*norm(u),kappas[2]*norm(v),before,after),','));flush(CUT_IO[])
    function locate(target)
        candidates=[(norm(periodic(f[i]-target)),l,i) for (l,f) in enumerate(iter.fs) for i in eachindex(f)]
        best=argmin(first,candidates);@assert best[1]<1e-10
        best[2],best[3]
    end
    li,ii=locate(x);lj,jj=locate(y)
    export_cut_segments(iter,iter.fs[li],iter.fs[lj],ii,jj;method="fast")
end
function record_distance_event(a,b,info)
    iter=CURRENT[]
    f=a.f;g=b.f;i=a.i;j=b.i
    x=f[i];y=x+periodic(g[j]-x);u=periodic(f[i+1]-f[i]);v=periodic(g[j+1]-g[j])
    tx=f(i,info.ζx,Derivative(1));ty=g(j,info.ζy,Derivative(1));ca=clamp(dot(tx,ty)/(norm(tx)*norm(ty)),-1.,1.)
    ki=f(i,info.ζx,CurvatureScalar());kj=g(j,info.ζy,CurvatureScalar())
    println(CUT_IO[],join((iter.t,iter.t+iter.dt,iter.nstep,i,i+1,j,j+1,ca,acosd(ca),norm(u),norm(v),segment_distance(x,u,y,v),ki,kj,ki*norm(u),kj*norm(v),info.length_before,info.length_after),','));flush(CUT_IO[])
    export_cut_segments(iter,f,g,i,j;method="distance")
    refined=Filaments.find_min_distance(f,g,i,j;periods=(BOX,BOX,BOX),maxiter=30,rtol=1e-10)
    path=joinpath(RUN_DIR[],"curved_cuts.csv");new=!isfile(path)
    open(path,"a") do io
        new&&println(io,"t_before,t_after,step,distance_default,distance_tight,zeta_i,zeta_j,angle_degrees")
        println(io,join((iter.t,iter.t+iter.dt,iter.nstep,norm(info.d⃗),norm(refined.d⃗),info.ζx,info.ζy,acosd(ca)),','))
    end
end
include("refinement.jl")
include("instrumentation.jl")
function diagrow(iter)
    fs=iter.fs;p=iter.prob.p;quad=GaussLegendre(10)
    ds=[norm(f[i+1]-f[i]) for f in fs for i in eachindex(f)]
    ks=[f[i,CurvatureScalar()] for f in fs for i in eachindex(f)]
    imp=Diagnostics.vortex_impulse(iter;quad)
    kdense=maximum(f(i,z,CurvatureScalar())*norm(f[i+1]-f[i]) for f in fs for i in eachindex(f) for z in (0.,0.25,0.5,0.75))
    # Same Gauss-integrated local subsegments used by the installed field operator.
    frac=iter.prob.p.shortrange.lia_segment_fraction
    lims=BiotSavart.lia_integration_limits(frac)
    local_min=minimum(minimum(BiotSavart._compute_subsegment_lengths(f,i,quad,lims)) for f in fs for i in eachindex(f))/CORE
    kw=BiotSavart.kelvin_wave_period(p,minimum(ds))
    [iter.t,GAMMA*iter.t,iter.nstep,iter.dt,length(fs),sum(length,fs),minimum(ds),mean(ds),maximum(ds),maximum(ks),
     Diagnostics.filament_length(iter;quad),Diagnostics.kinetic_energy(iter;quad),imp...,
     Diagnostics.helicity(iter;quad)/GAMMA^2,maximum(ks.*ds),CORE*maximum(ks),frac*minimum(ds)/CORE,
     NaN,iter.stats.reconnection_count,iter.stats.reconnection_length_loss,iter.stats.refinement_length_loss,
     iter.stats.filaments_removed_count,iter.stats.filaments_removed_length,kdense,local_min,kw,(VortexPasta.Timestepping.estimate_timestep(c,iter) for c in iter.adaptivity.criteria)...,argmin([VortexPasta.Timestepping.estimate_timestep(c,iter) for c in iter.adaptivity.criteria])]
end
function run()
    casefile=abspath(ARGS[1]);input=TOML.parsefile(casefile)
    name=length(ARGS)>=2 ? ARGS[2] : input["name"]
    n=input["nodes_per_ring"];dtfactor=input["dtfactor"];drec=input["drec"]
    tend=length(ARGS)>=4 ? parse(Float64,ARGS[4]) : input["requested_end_time"]
    resume=length(ARGS)>=3 ? ARGS[3] : ""
    kind=get(input,"reconnection_method","fast")
    @assert kind in ("fast","distance")
    passes=kind=="fast" ? 2 : 1
    intervention=get(input,"restart_mode","exact")=="intervention" && !isempty(resume) && abspath(resume)==abspath(input["branch_source"])
    @assert n<=256 && Threads.nthreads()==4 && input["mesh"]==32
    for (key,expected) in Dict("rtol"=>1e-8,"quadrature"=>10,"near_singularity_quadrature"=>10,"diagnostic_quadrature"=>10,"dt_max_base"=>0.001,"kelvin_period_factor_base"=>0.25,"displacement_factor"=>0.15,"cos_max"=>0.97,"reconnection_passes"=>passes,"reconnection_velocity_test"=>true,"decrease_length"=>true,"fold_periodic"=>false,"julia_threads"=>4,"fftw_threads"=>4,"blas_threads"=>1,"node_guard"=>1024)
        @assert input[key]==expected "Unsupported baseline setting: $key"
    end
    @assert input["radius"]==RADIUS && input["Gamma"]==GAMMA && input["a"]==CORE && input["Delta"]==DELTA && input["box_side"]==BOX
    dir=joinpath(STUDY,"runs",name);ispath(dir) && error("Preserving existing run $dir")
    mkdir(dir);RUN_DIR[]=dir
    selected=Dict("mesh"=>input["mesh"]);p=kbparams(input["mesh"];frac=input["lia_segment_fraction"])
    fs=initial_n(n);ds0=minimum(norm(f[i+1]-f[i]) for f in fs for i in eachindex(f))
    hmin=input["hmin_ratio"]*ds0;hmax=input["hmax_ratio"]*ds0
    model=copy(input);delete!(model,"name");delete!(model,"requested_end_time")
    restart=nothing
    if !isempty(resume)
        restart=deserialize(resume)
        source_fs=deepcopy(restart.fs)
        if !intervention;@assert restart.model==model "Continuation cannot change model/discretization policy";end
        @assert tend>restart.time.t
        if intervention && get(input,"insert_midpoints",false)
            basefs=deepcopy(restart.fs);newfs=deepcopy(basefs)
            @assert 2sum(length,newfs)<=1024
            for f in newfs
                for i in reverse(eachindex(f));Filaments.insert_node!(f,i,0.5);end
                Filaments.update_after_changing_nodes!(f;removed=false)
            end
            shapeerr=maximum(norm(f(t)-g(t)) for (f,g) in zip(basefs,newfs) for i in eachindex(f) for z in (0.,.25,.5,.75) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],))
            @assert shapeerr<1e-11
            restart=merge(restart,(;fs=newfs))
            save_toml(joinpath(dir,"insertion_intervention.toml"),Dict("shape_error"=>shapeerr,"nodes_before"=>sum(length,basefs),"nodes_after"=>sum(length,newfs),"same_physical_spacing_ceiling"=>hmax))
        end
    end
    refinement=make_refinement(input,hmin,hmax)
    cfg=merge(identity(),input,Dict("name"=>name,"nodes_per_ring"=>n,"requested_end_time"=>tend,"mesh"=>selected["mesh"],
      "rtol"=>1e-8,"quadrature"=>10,"diagnostic_quadrature"=>10,"nufft_support"=>6,"oversampling"=>1.5,
      "Gamma"=>GAMMA,"a"=>CORE,"Delta"=>DELTA,"Ls"=>[BOX,BOX,BOX],"hmin"=>hmin,"hmax"=>hmax,
      "dt_max"=>0.001dtfactor,"kelvin_period_factor"=>0.25dtfactor,"displacement_cap"=>0.15min(drec,hmin)*dtfactor,
      "drec"=>drec,"cos_max"=>0.97,"reconnection_threads"=>kind=="fast" ? 1 : Threads.nthreads(),"reconnection_passes"=>passes,"controlled_restart_intervention"=>intervention,
      "reconnection_velocity_test"=>true,"decrease_length"=>true,"fold_periodic"=>false,
      "scheme"=>"RK4","spline"=>"QuinticSplineMethod","flow"=>"full periodic Biot-Savart; no forcing or dissipation",
      "load_seconds"=>LOAD_SECONDS,"geometry_sampling_factor"=>12,"diagnostics_every_step"=>true,
      "separation_exclusion"=>"computed offline on selected states with physical arclength exclusion; NaN in step table"))
    save_toml(joinpath(dir,"config.toml"),cfg)
    for f in ("common.jl","dynamics.jl","instrumentation.jl","refinement.jl");cp(joinpath(STUDY,f),joinpath(dir,f));end
    prob=restart===nothing ? VortexFilamentProblem(fs,tend,p) :
        VortexFilamentProblem(restart.fs,(restart.time.t,tend),p,(;time=deepcopy(restart.time),stats=deepcopy(restart.stats)))
    init_time=@timed iter=init(prob,RK4();dt=0.001dtfactor,
       refinement=refinement,reconnect=kind=="fast" ? ReconnectFast(drec;nthreads=1,max_passes=2,use_velocity=true) : ReconnectBasedOnDistance(drec;max_passes=1,use_velocity=true,decrease_length=true),
       adaptivity=AdaptBasedOnVelocity(0.15min(drec,hmin)*dtfactor)|MaximumTimestep(0.001dtfactor)|AdaptBasedOnSegmentLength(0.25dtfactor),fold_periodic=false)
    CURRENT[]=iter
    if restart!==nothing
        err=maximum(norm(f(i,z)-g(i,z)) for (f,g) in zip(iter.fs,restart.fs) for i in eachindex(f) for z in (0.,0.25,0.5,0.75))
        init_knots_equal=all(knots(f)==knots(g) for (f,g) in zip(iter.fs,restart.fs))
        @assert iter.t==restart.time.t && iter.nstep==restart.time.nstep && iter.time.nrejected==restart.time.nrejected
        for (f,g) in zip(iter.fs,restart.fs);copyto!(f,g);end
        # Refresh fields on the exact stored spline, then undo initializer changes
        # to both current and previous timestep. Clock/counters never reset.
        VortexPasta.Timestepping.finalise_step!(iter;force_computation_of_fields=true)
        computed_dt=iter.dt
        for k in propertynames(iter.time);setproperty!(iter.time,k,getproperty(restart.time,k));end
        @assert all(getproperty(iter.stats,k)==getproperty(restart.stats,k) for k in propertynames(iter.stats))
        # init recomputes next dt; restore the saved next-step value for exact continuation.
        iter.time.dt=intervention ? min(restart.time.dt,computed_dt) : restart.time.dt
        h=Diagnostics.helicity(iter;quad=GaussLegendre(10))/GAMMA^2
        if !intervention;@assert abs(h-restart.H)<1e-10;end
        basefield=fresh_fields(source_fs,p)
        open(joinpath(dir,"initial_common_fields.csv"),"w") do io
            println(io,"loop,node,t,x,y,z,shape_difference,normal_velocity_difference,tangential_velocity_difference,velocity_difference")
            for (l,(f,g)) in enumerate(zip(source_fs,iter.fs)),i in eachindex(f)
                t=knots(f)[i];j=findfirst(k->abs(knots(g)[k]-t)<1e-12,eachindex(g));@assert j!==nothing
                tangent=normalize(f[i,Derivative(1)]);dv=iter.quantities.vs[l][j]-basefield.vs[l][i]
                normal=dv-dot(dv,tangent)*tangent
                println(io,join((l,i,t,f[i]...,norm(f(t)-g(t)),norm(normal),dot(dv,tangent),norm(dv)),','))
            end
        end
        save_toml(joinpath(dir,"resume_checks.toml"),Dict("source"=>abspath(resume),"initializer_spline_difference"=>err,"initializer_knots_equal"=>init_knots_equal,"spline_max_difference"=>maximum(norm(f(i,z)-g(i,z)) for (f,g) in zip(iter.fs,restart.fs) for i in eachindex(f) for z in (0.,.25,.5,.75)),"H_difference"=>h-restart.H,"time"=>iter.t,"step"=>iter.nstep,"counters_equal"=>true,"knots_equal"=>true,"dt_used"=>iter.dt,"recomputed_dt"=>computed_dt,"source_dt"=>restart.time.dt,"controlled_intervention"=>intervention))
    end
    function checkpoint(path)
        save_checkpoint(path*".vtkhdf",iter)
        serialize(path*".jls",(;fs=deepcopy(iter.fs),time=deepcopy(iter.time),stats=deepcopy(iter.stats),model,H=Diagnostics.helicity(iter;quad=GaussLegendre(10))/GAMMA^2))
    end
    @assert FFTW_LOCAL.get_num_threads()==Threads.nthreads()
    cfg["fftw_threads_after_planning"]=FFTW_LOCAL.get_num_threads()
    save_toml(joinpath(dir,"config.toml"),cfg)
    open(joinpath(dir,"solver.txt"),"w") do io;show(io,iter);end
    diag=open(joinpath(dir,"diagnostics.csv"),"w")
    println(diag,"t,tstar,step,dt,loops,nodes,ds_min,ds_mean,ds_max,kappa_max,length,energy,Ix,Iy,Iz,H_over_Gamma2,kappa_ds_max,a_kappa_max,lia_cutoff_over_a,min_nonlocal_segment_distance,reconnections,reconnection_length_loss,refinement_length_loss,removed_loops,removed_length,kappa_ds_between_max,lia_integrated_min_over_a,kelvin_period_at_min_spacing,dt_velocity_bound,dt_max_bound,dt_kelvin_bound,active_dt_criterion")
    cuts=open(joinpath(dir,"cuts.csv"),"w");CUT_IO[]=cuts
    println(cuts,"t_before,t_after,step,i1,i2,j1,j2,cos_angle,angle_degrees,segment_i,segment_j,cut_segment_distance,kappa_i,kappa_j,kappa_ds_i,kappa_ds_j,length_before,length_after")
    audits=open(joinpath(dir,"operations.csv"),"w");AUDIT_IO[]=audits
    println(audits,"t_before,t_after,step,stage,H_over_Gamma2,energy,length,loops,nodes,reconnections,polygon_length,cut_polygon_loss_counter,refinement_polygon_loss_counter")
    snaps=open(joinpath(dir,"snapshots.csv"),"w");println(snaps,"t,tstar,step,file")
    open(joinpath(dir,"refinement_actions.csv"),"w") do io;println(io,"t_before,t_after,step,phase,added,removed,polygon_length_loss,total_nodes");end
    startstep=iter.nstep
    status="running";reason="";started=time();first_step=0.;step_times=Float64[];dts=Float64[]
    nextdiag=0.;nextsnap=0.;nextcheck=0.;event=false;lastdiag=-1;lastsnap=-1
    function output_diag()
        println(diag,join(diagrow(iter),','));flush(diag);lastdiag=iter.nstep
    end
    function snapshot()
        stem=@sprintf("curve_%08d",iter.nstep);save_geometry(stem,iter.fs)
        println(snaps,join((iter.t,GAMMA*iter.t,iter.nstep,stem*".csv"),','));flush(snaps);lastsnap=iter.nstep
    end
    try
        while true
            near=true
            if iter.t>=nextdiag || near || event || iter.t>=tend
                output_diag();nextdiag=iter.t+0.01
            end
            if iter.t>=nextsnap || event || iter.t>=tend
                snapshot();nextsnap=iter.t+input["snapshot_interval"]
            end
            if iter.t>=nextcheck || event
                checkpoint(joinpath(dir,@sprintf("checkpoint_%08d",iter.nstep)));nextcheck=iter.t+input["checkpoint_interval"]
            end
            if iter.nstep-startstep>=parse(Int,get(ENV,"STUDY_MAX_STEPS","9223372036854775807"));status="checkpointed";reason="declared short restart validation step limit";break;end
            if iter.t>=tend;status="complete";reason="reached requested t=$tend";break;end
            if stopped();status="checkpointed";reason="resource/time stop";break;end
            if sum(length,iter.fs)>=input["node_guard"];status="checkpointed";reason="1024 node guard";break;end
            if isempty(iter.fs);status="stopped";reason="no filaments remain";break;end
            oldrec=iter.stats.reconnection_count
            iter.time.dt=min(iter.dt,tend-iter.t)
            useddt=iter.dt
            timing=@elapsed step!(iter)
            if iter.nstep==startstep+1;first_step=timing;else;push!(step_times,timing);push!(dts,useddt);end
            event=iter.stats.reconnection_count!=oldrec
            if iter.nstep-startstep in (101,501) || (event && iter.nstep-startstep>101)
                cycle=(time()-started)/max(1,iter.nstep-startstep)
                recentdt=minimum(dts[max(1,end-199):end])
                projected=(tend-iter.t)/recentdt*max(median(step_times[max(1,end-199):end]),cycle)*1.5
                remaining=parse(Float64,get(ENV,"STUDY_DEADLINE","Inf"))-time()
                pilot=Dict("at_time"=>iter.t,"steps"=>iter.nstep,"median_step_seconds"=>median(step_times),"minimum_observed_dt"=>minimum(dts),"projected_remaining_seconds_1p5_margin"=>projected,"available_seconds"=>remaining,"mean_cycle_including_output_seconds"=>cycle,"recent_min_dt"=>recentdt)
                save_toml(joinpath(dir,@sprintf("pilot_%08d.toml",iter.nstep)),pilot)
                println(name," pilot ",pilot);flush(stdout)
                if iter.nstep-startstep>=501 && projected>remaining-input["pilot_reserve_seconds"];status="checkpointed";reason="pilot predicts remaining run exceeds invocation/campaign budget";break;end
            end
            if iter.nstep%500==0
                @printf("%s t=%.6f step=%d nodes=%d rec=%d wall=%.1fs\n",name,iter.t,iter.nstep,sum(length,iter.fs),iter.stats.reconnection_count,time()-started);flush(stdout)
            end
        end
    catch e
        status="failed";reason=sprint(showerror,e)
        open(joinpath(dir,"failure.txt"),"w") do io;showerror(io,e,catch_backtrace());end
        rethrow()
    finally
        lastdiag!=iter.nstep && output_diag()
        lastsnap!=iter.nstep && snapshot()
        checkpoint(joinpath(dir,"final"))
        save_toml(joinpath(dir,"completion.toml"),Dict("status"=>status,"reason"=>reason,"final_time"=>iter.t,
          "requested_final_time"=>tend,"steps"=>iter.nstep,"nodes"=>sum(length,iter.fs),"reconnections"=>iter.stats.reconnection_count,
          "init_seconds"=>init_time.time,"init_compile_seconds"=>init_time.compile_time,"first_step_seconds"=>first_step,
          "median_warm_step_seconds"=>isempty(step_times) ? NaN : median(step_times),"dynamics_seconds"=>time()-started))
        open(joinpath(dir,"timings.txt"),"w") do io;show(io,iter.to);end
        close(diag);close(cuts);close(audits);close(snaps)
    end
    println(name,": ",status," t=",iter.t)
end
if abspath(PROGRAM_FILE) == @__FILE__
    run()
end
