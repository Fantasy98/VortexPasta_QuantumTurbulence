const LOAD_START=time()
include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")
const RUN_DIR=Ref("")
const AUDIT_IO=Ref{Any}(nothing)
const OPERATOR=Ref{Union{Nothing,PhysicalLocal{typeof(GaussLegendre(10))}}}(nothing)
include("refinement.jl")

function current_fields(fs,p)
    OPERATOR[]===nothing ? fresh_fields(fs,p) : physical_fields(fs,p,OPERATOR[])
end
function audit_state(iter,fs,stage;save=false)
    a=current_fields(fs,iter.prob.p);d=field_diagnostics(fs,a.vs,a.psi,iter.prob.p)
    println(AUDIT_IO[],join((iter.t,iter.t+iter.dt,iter.nstep,stage,d.H,d.E,d.L,length(fs),sum(length,fs)),','));flush(AUDIT_IO[])
end

# Runtime hooks in this process only. Retain the complete periodic operator and
# every installed RK4/adaptivity safeguard; no installed file is changed.
@eval VortexPasta.Timestepping begin
function _update_values_at_nodes!(::Val{:full},term::FastBiotSavartTerm,
    fields::NamedTuple{Names,NTuple{N,V}},fs::VectorOfFilaments,t::Real,iter::VortexFilamentSolver) where {Names,N,V<:VectorOfVectors}
    @assert !iter.LIA
    BiotSavart.compute_on_nodes!(fields,iter.cache_bs,fs)
    if Main.OPERATOR[]!==nothing
        Main.correct_local!(fields,iter.cache_bs,fs,Main.OPERATOR[])
    end
    add_external_fields!(fields,iter,fs,t,iter.to)
    apply_forcing!(fields,iter,fs,t,iter.to)
    nothing
end
function after_advection!(iter::VortexFilamentSolver)
    # Deliberately prescribed-cut isolation. Additional event monitor is in the
    # driver. This method must NOT be used for a full pre-cut Hopf trajectory.
    @assert iter.reconnect isa VortexPasta.Reconnections.NullReconnectionCache
    if iter.nstep%iter.step_refinement==0
        loss=Main.refine_curvature_stages!(iter,fields_to_resize(iter),false)
        iter.stats.refinement_length_loss+=loss
    end
    nothing
end
end

function dense_write(file,fs;factor=24)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,f) in enumerate(fs),i in eachindex(f),j=0:factor-1
            println(io,join((l,(i-1)*factor+j+1,f(i,j/factor)...),','))
        end
    end
end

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

function row(iter)
    fs=iter.fs;p=iter.prob.p;quad=GaussLegendre(10)
    ds=[norm(f[i+1]-f[i]) for f in fs for i in eachindex(f)]
    km=maximum(f(i,z,CurvatureScalar()) for f in fs for i in eachindex(f) for z in (0.,.125,.25,.375,.5,.625,.75,.875))
    kd=maximum(f(i,z,CurvatureScalar())*norm(f[i+1]-f[i]) for f in fs for i in eachindex(f) for z in (0.,.25,.5,.75))
    dt=[VortexPasta.Timestepping.estimate_timestep(c,iter) for c in iter.adaptivity.criteria]
    h=OPERATOR[]===nothing ? NaN : OPERATOR[].h
    [iter.t,iter.t-.6219648108727406,GAMMA*iter.t,iter.nstep,iter.dt,sum(length,fs),minimum(ds),maximum(ds),km,kd,
     Diagnostics.helicity(iter;quad)/GAMMA^2,Diagnostics.kinetic_energy(iter;quad),Diagnostics.filament_length(iter;quad),
     h/CORE,h*km,CORE*km,BiotSavart.kelvin_wave_period(p,minimum(ds)),dt...,argmin(dt),iter.time.nrejected,iter.stats.refinement_length_loss]
end

function run()
    input=TOML.parsefile(ARGS[1]);name=length(ARGS)>=2 ? ARGS[2] : input["name"]
    dir=joinpath(STUDY,"runs",name);@assert !ispath(dir);mkdir(dir);RUN_DIR[]=dir
    p=kbparams();OPERATOR[]=input["operator"]=="physical" ? PhysicalLocal(input["half_length"]) : nothing
    source=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"))
    fs=input["insert_midpoints"] ? insert_midpoints(source) : deepcopy(source)
    @assert shared_shape_error(source,fs)<1e-11
    t0=input["initial_time"];tend=input["requested_end_time"];factor=input["dtfactor"]
    hmin=.65*2sin(π/128);hmax=1.4*2sin(π/128)
    ref=make_refinement(input,hmin,hmax)
    cp(ARGS[1],joinpath(dir,"case.toml"));save_toml(joinpath(dir,"config.toml"),merge(identity(),input,Dict("hmax"=>hmax,"hmin_adaptivity"=>hmin,"displacement_cap"=>.15min(.06,hmin)*factor,"clock_note"=>"Geometry-only prescribed post-cut start; new time/counters and recomputed timestep, not exact continuation")))
    for f in ("common.jl","physical_local.jl","dynamics.jl","refinement.jl","audit_helpers.jl");cp(joinpath(STUDY,f),joinpath(dir,f));end
    audit=open(joinpath(dir,"operations.csv"),"w");AUDIT_IO[]=audit
    println(audit,"t_before,t_after,step,stage,H_over_Gamma2,energy,length,loops,nodes")
    open(joinpath(dir,"refinement_actions.csv"),"w") do io;println(io,"t_before,t_after,step,phase,added,removed,polygon_length_loss,total_nodes");end
    prob=VortexFilamentProblem(deepcopy(fs),(t0,tend),p)
    init_seconds=@elapsed iter=init(prob,RK4();dt=.001factor,refinement=ref,reconnect=VortexPasta.Reconnections.NoReconnections(),
        adaptivity=AdaptBasedOnVelocity(.15min(.06,hmin)*factor)|MaximumTimestep(.001factor)|AdaptBasedOnSegmentLength(.25factor),fold_periodic=false)
    init_error=shared_shape_error(fs,iter.fs)
    for (f,g) in zip(iter.fs,fs);copyto!(f,g);end
    VortexPasta.Timestepping.finalise_step!(iter;force_computation_of_fields=true)
    @assert iter.t==t0 && iter.nstep==0 && iter.time.nrejected==0
    save_toml(joinpath(dir,"initialization.toml"),Dict("initializer_shape_error"=>init_error,"restored_shape_error"=>shared_shape_error(fs,iter.fs),"new_dt"=>iter.dt,"initial_time"=>iter.t,"initial_step"=>iter.nstep,"inserted_below_floor_count"=>sum(norm(f[i+1]-f[i])<.016 for f in fs for i in eachindex(f)),"exact_spline_restored"=>all(knots(f)==knots(g) && Filaments.coefficients(f)==Filaments.coefficients(g) for (f,g) in zip(fs,iter.fs))))
    diag=open(joinpath(dir,"diagnostics.csv"),"w")
    println(diag,"t,elapsed_native,tstar,step,dt,nodes,ds_min,ds_max,kappa_between_max,kappa_ds_max,H_over_Gamma2,energy,length,h_over_a,h_kappa_max,a_kappa_max,kelvin_period,dt_velocity_bound,dt_max_bound,dt_kelvin_bound,active_dt_criterion,rejected_steps,refinement_polygon_loss")
    monitors=open(joinpath(dir,"event_monitor.csv"),"w");println(monitors,"t,step,nonlocal_distance,close_pairs,approach_min,relevant_pairs,sample_factor,arclength_exclusion")
    function checkpoint(stem)
        serialize(joinpath(dir,stem*".jls"),(;fs=deepcopy(iter.fs),time=deepcopy(iter.time),stats=deepcopy(iter.stats),model=input,H=Diagnostics.helicity(iter;quad=GaussLegendre(10))/GAMMA^2))
        dense_write(joinpath(dir,stem*"_dense.csv"),iter.fs)
    end
    checkpoint("initial");started=time();times=Float64[];status="running";reason="";peaknodes=sum(length,iter.fs);nextsave=t0+.005
    try
        while true
            println(diag,join(row(iter),','));flush(diag)
            if true
                m=event_monitor(iter.fs,iter.quantities.vs;factor=8)
                println(monitors,join((iter.t,iter.nstep,m.distance,m.near,m.approachmin,m.relevant,8,.2),','));flush(monitors)
                if m.relevant>0
                    # Tighten geometry sampling before deciding to stop.
                    mm=event_monitor(iter.fs,iter.quantities.vs;factor=16)
                    println(monitors,join((iter.t,iter.nstep,mm.distance,mm.near,mm.approachmin,mm.relevant,16,.2),','));flush(monitors)
                    if mm.relevant>0;status="checkpointed";reason="additional approaching close event relevant; isolation no longer justified";break;end
                end
            end
            if iter.t>=nextsave
                checkpoint(@sprintf("sample_%04d",round(Int,(iter.t-t0)/.005)));nextsave+=.005
            end
            if iter.t>=tend;status="complete";reason="declared endpoint reached";break;end
            if stopped();status="checkpointed";reason="resource/time stop";break;end
            if sum(length,iter.fs)>=1024;status="checkpointed";reason="node guard";break;end
            iter.time.dt=min(iter.dt,tend-iter.t,nextsave-iter.t)
            push!(times,@elapsed step!(iter));peaknodes=max(peaknodes,sum(length,iter.fs))
            if iter.nstep in (50,150)
                cycle=(time()-started)/iter.nstep;forecast=(tend-iter.t)/iter.dt*cycle*1.5
                save_toml(joinpath(dir,@sprintf("pilot_%04d.toml",iter.nstep)),Dict("time"=>iter.t,"wall_including_output"=>time()-started,"cycle_seconds"=>cycle,"forecast_remaining_seconds_1p5"=>forecast,"remaining_invocation_seconds"=>parse(Float64,ENV["STUDY_DEADLINE"])-time()))
                println(name," t=",iter.t," nodes=",sum(length,iter.fs)," projected remaining=",forecast);flush(stdout)
                if iter.nstep>=150 && forecast>parse(Float64,ENV["STUDY_DEADLINE"])-time();status="checkpointed";reason="pilot forecast exceeds remaining budget";break;end
            end
        end
    catch e
        status="failed";reason=sprint(showerror,e);rethrow()
    finally
        checkpoint("final")
        save_toml(joinpath(dir,"completion.toml"),Dict("status"=>status,"reason"=>reason,"final_time"=>iter.t,"requested_end_time"=>tend,"steps"=>iter.nstep,"peak_nodes"=>peaknodes,"init_seconds"=>init_seconds,"load_setup_seconds"=>started-LOAD_START,"dynamics_seconds"=>time()-started,"median_step_seconds"=>isempty(times) ? NaN : median(times)))
        close(diag);close(audit);close(monitors)
    end
    println(name," ",status," t=",iter.t," ",reason)
end
if abspath(PROGRAM_FILE)==@__FILE__
    run()
end
