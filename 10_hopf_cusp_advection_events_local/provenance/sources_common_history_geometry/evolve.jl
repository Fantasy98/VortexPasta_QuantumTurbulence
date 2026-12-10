include("study_helpers.jl")
include("event_helpers.jl")
const POLICY=Ref("native")
const RUN=Ref("")
const CURRENT=Ref{Any}(nothing)
const OPS=Ref{Any}(nothing)

function operation(fs,stage)
    iter=CURRENT[];iter===nothing && return
    a=physical_fields(fs,iter.prob.p,SPEC);d=field_diagnostics(fs,a.vs,a.psi,iter.prob.p)
    println(OPS[],join((iter.t,iter.t+iter.dt,iter.nstep+1,stage,d.H,d.E,d.L,sum(length,fs)),','));flush(OPS[])
    serialize(joinpath(RUN[],"operation_"*lpad(iter.nstep+1,6,'0')*"_"*stage*".jls"),deepcopy(fs))
end

# Runtime hooks in this study process only. RK4 substep reconstruction is unchanged.
@eval VortexPasta.Timestepping begin
function _update_values_at_nodes!(::Val{:full},term::FastBiotSavartTerm,
    fields::NamedTuple{Names,NTuple{N,V}},fs::VectorOfFilaments,t::Real,iter::VortexFilamentSolver) where {Names,N,V<:VectorOfVectors}
    @assert !iter.LIA
    BiotSavart.compute_on_nodes!(fields,iter.cache_bs,fs)
    Main.correct_local!(fields,iter.cache_bs,fs,Main.SPEC)
    add_external_fields!(fields,iter,fs,t,iter.to)
    apply_forcing!(fields,iter,fs,t,iter.to)
    nothing
end
function _advect_filaments!(fs,::Nothing,vL,dt)
    base=deepcopy(fs)
    Main.operation(fs,"before")
    # Use exactly the installed substep path to isolate nodal advection with
    # unchanged base knots, including its coefficient update.
    _advect_filaments!(fs,base,vL,dt)
    Main.operation(fs,"advected_fixed_knots")
    if Main.POLICY[]=="native"
        # This is the same accepted-step refit as installed advect.jl.
        foreach(Filaments.update_coefficients!,fs)
    end
    Main.operation(fs,"accepted_reconstruction")
    fs
end
end

function initialization(fs,duration)
    p=kbparams();prob=VortexFilamentProblem(deepcopy(fs),(T0,T0+duration),p)
    iter=init(prob,RK4();dt=.001,refinement=Filaments.NoRefinement(),reconnect=VortexPasta.Reconnections.NoReconnections(),adaptivity=AdaptBasedOnVelocity(.0006)|MaximumTimestep(.001)|AdaptBasedOnSegmentLength(.25),fold_periodic=false)
    initerr=shape_same_parameter(fs,iter.fs)
    for (f,g) in zip(iter.fs,fs);copyto!(f,g);end
    TS.finalise_step!(iter;force_computation_of_fields=true)
    @assert shape_same_parameter(fs,iter.fs)[1]<1e-12
    @assert iter.time.nrejected==0 && iter.nstep==0 && iter.t==T0
    (;iter,initerr)
end
function bounds(iter)
    native=[TS.estimate_timestep(c,iter) for c in iter.adaptivity.criteria]
    actual_spacing=minimum(norm(f[i+1]-f[i]) for f in iter.fs for i in eachindex(f))
    actual_kelvin=.25BiotSavart.kelvin_wave_period(iter.prob.p,actual_spacing)
    @assert all(>(0),native) && actual_kelvin>0 "Nonpositive Kelvin/step bound; no continuation"
    (;native,actual_spacing,actual_kelvin,allowed=min(native...,actual_kelvin))
end
function live_interpolation(fs,a,centers_fraction;n=128)
    f=only(fs);ls=arclengths(f)
    times=[arc_location(f,s,ls) for c in centers_fraction*sum(ls) for s in range(c-.25,c+.25;length=n÷2+1)[1:end-1]]
    rr=direct_targets(fs,times)
    interp_metrics(fs,a,times,rr.velocities)
end
function checkpoint(iter,name,config)
    serialize(joinpath(RUN[],name*".jls"),(;fs=deepcopy(iter.fs),time=deepcopy(iter.time),stats=deepcopy(iter.stats),configuration=config,geometry_only_start=true,exact_coefficients_and_knots=true))
end
function run_case(input)
    name=input["name"];dir=joinpath(STUDY,"runs",name);@assert !ispath(dir);mkdir(dir);RUN[]=dir
    POLICY[]=input["policy"];CURRENT[]=nothing
    fs=deserialize(joinpath(STUDY,"inputs",input["representation"]*".jls"))
    vr=TOML.parsefile(joinpath(STUDY,"analysis/velocity_refinement.toml"))[input["representation"]]
    @assert vr["validation_512"]["normal_relative_L2"]<.01 && vr["mesh"]["kappa_arclength_max"]<=.5
    duration=input["duration"];dtcap=input["step_cap"]
    initialized=initialization(fs,duration);iter=initialized.iter;initial_bounds=bounds(iter)
    config=merge(identity(),input,Dict("h"=>.004,"a"=>.001,"floor"=>.004,"ceiling"=>HMAX,"displacement_cap"=>.0006,"refinement"=>"none, frozen mesh","coarsening"=>false,"topology"=>"NoReconnections, encounter stop","initialization_shape_errors"=>initialized.initerr,"restored_shape_errors"=>shape_same_parameter(fs,iter.fs),"initial_native_bounds"=>initial_bounds.native,"initial_actual_chord_kelvin_bound"=>initial_bounds.actual_kelvin,"initial_allowable_dt"=>initial_bounds.allowed))
    save_toml(joinpath(dir,"config.toml"),config)
    seed_data=readdlm(joinpath(STUDY,"analysis/event_targets.csv"),',';skipstart=1)
    seeds=[(Float64(r[2]),Float64(r[3])) for r in eachrow(seed_data)]
    targets=deserialize(joinpath(STUDY,"inputs/targets.jls"));centers_fraction=targets.centers/sum(arclengths(only(fs)))
    operations=open(joinpath(dir,"operations.csv"),"w");OPS[]=operations
    println(operations,"t_before,t_after,step,stage,H_over_Gamma2,energy,length,nodes")
    history=open(joinpath(dir,"history.csv"),"w")
    println(history,"t,elapsed,step,dt_used,dt_next,dt_velocity,dt_max,dt_kelvin,dt_actual_chord_kelvin,nodes,kappa_ds_max,ds_min,H_over_Gamma2,energy,length,interpolation_normal_L2,rejected,minimum_distance,minimum_direct_approach")
    events=Dict{String,Any}();reason="complete";step_walls=Float64[];full_step_walls=Float64[];last_dt=0.
    function observe()
        b=bounds(iter);a=physical_fields(iter.fs,iter.prob.p,SPEC);d=field_diagnostics(iter.fs,a.vs,a.psi,iter.prob.p)
        mesh=mesh_stats(iter.fs;floor=.004);im=live_interpolation(iter.fs,a,centers_fraction)
        e=confirm_events(iter.fs,a,seeds)
        events[string(iter.nstep)]=Dict("time"=>iter.t,"minima"=>e.minima,"screen"=>e.screen,"interpolation"=>im)
        # Track minima by physical arclength at each state, never a raw old knot.
        empty!(seeds);append!(seeds,[(m["parameter_a"],m["parameter_b"]) for m in e.minima])
        md=isempty(e.minima) ? Inf : minimum(m["distance"] for m in e.minima)
        ap=isempty(e.minima) ? Inf : minimum(m["direct_approach_dot"] for m in e.minima)
        println(history,join((iter.t,iter.t-T0,iter.nstep,last_dt,iter.dt,b.native...,b.actual_kelvin,mesh["nodes"],mesh["kappa_arclength_max"],mesh["ds_min"],d.H,d.E,d.L,im["normal_relative_L2"],iter.time.nrejected,md,ap),','));flush(history)
        save_toml(joinpath(dir,"events.toml"),events)
        checkpoint(iter,"checkpoint_"*lpad(iter.nstep,6,'0'),config)
        any(m["guard"] for m in e.minima) && return "approaching_encounter"
        mesh["kappa_arclength_max"]>.5 && return "geometry_resolution"
        im["normal_relative_L2"]>.01 && return "velocity_interpolation_resolution"
        im["normal_max_over_peak"]>.03 && return "velocity_interpolation_peak"
        mesh["below_floor"]>0 && return "spacing_floor"
        "continue"
    end
    checkpoint(iter,"initial",config);reason=observe()
    CURRENT[]=iter
    while iter.t<T0+duration-1e-14 && reason=="continue"
        full_step_start=time()
        if stopped();reason="resource_limit";break;end
        # Before the accepted refit, carry seed arclength fractions to the new
        # parameterization after it. Neighborhood centers use actual curve arc.
        f=only(iter.fs);ls=arclengths(f)
        function frac(t)
            i=clamp(searchsortedlast(collect(knots(f))[1:length(f)],t),1,length(f));z=(t-knots(f)[i])/(knots(f)[i+1]-knots(f)[i])
            (sum(ls[1:i-1])+arcpart(f,i,0.,z,GaussLegendre(20)))/sum(ls)
        end
        seed_fractions=[(frac(ta),frac(tb)) for (ta,tb) in seeds]
        b=bounds(iter);iter.time.dt=min(dtcap,b.allowed,T0+duration-iter.t)
        before=iter.t;wall=@elapsed TS.step!(iter);push!(step_walls,wall);last_dt=iter.t-before
        fnew=only(iter.fs);lsnew=arclengths(fnew)
        seeds[:]=[(arc_location(fnew,aa*sum(lsnew),lsnew),arc_location(fnew,bb*sum(lsnew),lsnew)) for (aa,bb) in seed_fractions]
        reason=observe()
        push!(full_step_walls,time()-full_step_start)
        println(name," step=",iter.nstep," elapsed=",iter.t-T0," reason=",reason);flush(stdout)
    end
    reason=="continue" && (reason="complete")
    checkpoint(iter,"final",config);CURRENT[]=nothing
    export_geometry(name,iter.fs)
    close(history);close(operations)
    save_toml(joinpath(dir,"completion.toml"),Dict("reason"=>reason,"requested_elapsed"=>duration,"achieved_elapsed"=>iter.t-T0,"steps"=>iter.nstep,"rejected"=>iter.time.nrejected,"step_wall_seconds"=>step_walls,"full_step_with_output_events_seconds"=>full_step_walls,"mean_step_seconds"=>isempty(step_walls) ? 0. : sum(step_walls)/length(step_walls),"fixed_step_requested"=>dtcap,"native_final_time"=>iter.t))
end
function main()
    for file in ARGS
        stopped() && break
        input=TOML.parsefile(file);run_case(input)
    end
end
main()
