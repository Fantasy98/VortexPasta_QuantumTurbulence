include("dynamics.jl")
function restored(state,p,input,tend)
    ds0=2sin(pi/input["nodes_per_ring"])
    hmin=input["hmin_ratio"]*ds0;hmax=input["hmax_ratio"]*ds0
    dtf=input["dtfactor"];drec=input["drec"]
    iter=init(VortexFilamentProblem(state.fs,(state.time.t,tend),p,(;time=deepcopy(state.time),stats=deepcopy(state.stats))),RK4();
        dt=.001dtf,refinement=make_refinement(input,hmin,hmax),reconnect=ReconnectFast(drec;nthreads=1,max_passes=2,use_velocity=true),
        adaptivity=AdaptBasedOnVelocity(.15min(drec,hmin)*dtf)|MaximumTimestep(.001dtf)|AdaptBasedOnSegmentLength(.25dtf),fold_periodic=false)
    for (f,g) in zip(iter.fs,state.fs);copyto!(f,g);end
    VortexPasta.Timestepping.finalise_step!(iter;force_computation_of_fields=true)
    for k in propertynames(iter.time);setproperty!(iter.time,k,getproperty(state.time,k));end
    iter
end
function main()
    state=deserialize(ARGS[1]);input=TOML.parsefile(ARGS[2]);p=kbparams()
    dir=joinpath(STUDY,"analysis","restart_test");mkpath(dir);RUN_DIR[]=dir
    CUT_IO[]=open(joinpath(dir,"cuts.csv"),"w");AUDIT_IO[]=open(joinpath(dir,"operations.csv"),"w")
    a=restored(state,p,input,state.time.t+.1);CURRENT[]=a
    for _=1:3;step!(a);end
    mid=(;fs=deepcopy(a.fs),time=deepcopy(a.time),stats=deepcopy(a.stats))
    serialize(joinpath(dir,"roundtrip.jls"),mid)
    b=restored(deserialize(joinpath(dir,"roundtrip.jls")),p,input,state.time.t+.1)
    dh=abs(Diagnostics.helicity(a;quad=GaussLegendre(10))-Diagnostics.helicity(b;quad=GaussLegendre(10)))/GAMMA^2
    for _=1:5
        CURRENT[]=a;step!(a)
        CURRENT[]=b;step!(b)
    end
    diff=maximum(norm(f(i,z)-g(i,z)) for (f,g) in zip(a.fs,b.fs) for i in eachindex(f) for z in (0.,.25,.5,.75))
    tdiff=abs(a.t-b.t);hdiff=abs(Diagnostics.helicity(a;quad=GaussLegendre(10))-Diagnostics.helicity(b;quad=GaussLegendre(10)))/GAMMA^2
    @assert diff<1e-10 && tdiff<1e-13 && hdiff<1e-10
    @assert all(getproperty(a.stats,k)==getproperty(b.stats,k) for k in propertynames(a.stats))
    timediffs=Dict(string(k)=>getproperty(a.time,k)-getproperty(b.time,k) for k in propertynames(a.time))
    @assert a.nstep==b.nstep && a.time.nrejected==b.time.nrejected
    @assert maximum(abs,values(timediffs))<1e-13
    save_toml(joinpath(STUDY,"analysis","exact_restart_test.toml"),Dict("source"=>ARGS[1],"first_H_difference"=>dh,"after_5_step_H_difference"=>hdiff,"after_5_step_spline_difference"=>diff,"clock_difference"=>tdiff,"all_counters_equal"=>true,"time_field_differences"=>timediffs,"all_time_fields_within_1e13"=>true,"passed"=>true))
    println("exact continuation test passed: spline difference=",diff," H=",hdiff)
end
main()
