const LOAD_START=time()
include("common.jl")
using Serialization
const LOAD_SECONDS=time()-LOAD_START
const RUN_DIR=Ref("")
const CURRENT=Ref{Any}(nothing)
const CUT_IO=Ref{Any}(nothing)
const AUDIT_IO=Ref{Any}(nothing)
periodic(d)=d.-BOX.*round.(d./BOX)

# Exact closest distance between straight segments, including clamped endpoints.
function segment_distance(p,u,q,v)
    w=p-q; a=dot(u,u);b=dot(u,v);c=dot(v,v);d=dot(u,w);e=dot(v,w)
    den=a*c-b*b
    s=den>eps()*a*c ? clamp((b*e-c*d)/den,0.,1.) : 0.
    t=clamp((b*s+e)/c,0.,1.);s=clamp((b*t-d)/a,0.,1.)
    t=clamp((b*s+e)/c,0.,1.)
    norm(w+s*u-t*v)
end
function separation(fs)
    best=Inf
    # Exclude nearby portions on the same loop by one-sixth of its node count.
    for (l,f) in enumerate(fs), m=l:length(fs)
        g=fs[m]
        for i in eachindex(f),j in eachindex(g)
            if l==m && (j<=i || min(j-i,length(f)-(j-i))<=length(f)÷6);continue;end
            p=f[i];u=periodic(f[i+1]-p);q=p+periodic(g[j]-p);v=periodic(g[j+1]-g[j])
            best=min(best,segment_distance(p,u,q,v))
        end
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
function audit_state(iter,fs,stage)
    f=deepcopy(fs); p=iter.prob.p
    field=fresh_fields(f,p) # Independent buffers and recomputed field on this geometry.
    d=field_diagnostics(f,field.vs,field.psi,p)
    println(AUDIT_IO[],join((iter.t,iter.t+iter.dt,iter.nstep,stage,d.H,d.E,d.L,length(f),sum(length,f),iter.stats.reconnection_count),','));flush(AUDIT_IO[])
    save_geometry(@sprintf("operation_%08d_%s",iter.nstep,stage),f)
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
end
include("instrumentation.jl")
function diagrow(iter)
    fs=iter.fs;p=iter.prob.p;quad=GaussLegendre(10)
    ds=[norm(f[i+1]-f[i]) for f in fs for i in eachindex(f)]
    ks=[f[i,CurvatureScalar()] for f in fs for i in eachindex(f)]
    imp=Diagnostics.vortex_impulse(iter;quad)
    [iter.t,GAMMA*iter.t,iter.nstep,iter.dt,length(fs),sum(length,fs),minimum(ds),mean(ds),maximum(ds),maximum(ks),
     Diagnostics.filament_length(iter;quad),Diagnostics.kinetic_energy(iter;quad),imp...,
     Diagnostics.helicity(iter;quad)/GAMMA^2,maximum(ks.*ds),CORE*maximum(ks),0.2minimum(ds)/CORE,
     separation(fs),iter.stats.reconnection_count,iter.stats.reconnection_length_loss,iter.stats.refinement_length_loss,
     iter.stats.filaments_removed_count,iter.stats.filaments_removed_length]
end
function run()
    name=ARGS[1];n=parse(Int,ARGS[2]);dtfactor=length(ARGS)>2 ? parse(Float64,ARGS[3]) : 1.
    drec=length(ARGS)>3 ? parse(Float64,ARGS[4]) : 0.08
    tend=1.2
    dir=joinpath(STUDY,"runs",name);ispath(dir) && error("Preserving existing run $dir")
    mkdir(dir);RUN_DIR[]=dir
    selected=TOML.parsefile(joinpath(STUDY,"analysis","selected.toml"))
    p=kbparams(selected["mesh"])
    fs=initial_n(n);ds0=minimum(norm(f[i+1]-f[i]) for f in fs for i in eachindex(f))
    hmin=0.65ds0;hmax=1.4ds0
    cfg=merge(identity(),Dict("name"=>name,"nodes_per_ring"=>n,"requested_end_time"=>tend,"mesh"=>selected["mesh"],
      "rtol"=>1e-8,"quadrature"=>10,"diagnostic_quadrature"=>10,"nufft_support"=>6,"oversampling"=>1.5,
      "Gamma"=>GAMMA,"a"=>CORE,"Delta"=>DELTA,"Ls"=>[BOX,BOX,BOX],"hmin"=>hmin,"hmax"=>hmax,
      "dt_max"=>0.001dtfactor,"kelvin_period_factor"=>0.25dtfactor,"displacement_cap"=>0.15min(drec,hmin)*dtfactor,
      "drec"=>drec,"cos_max"=>0.97,"reconnection_threads"=>1,"reconnection_passes"=>2,
      "reconnection_velocity_test"=>true,"decrease_length"=>true,"fold_periodic"=>false,
      "scheme"=>"RK4","spline"=>"QuinticSplineMethod","flow"=>"full periodic Biot-Savart; no forcing or dissipation",
      "load_seconds"=>LOAD_SECONDS,"geometry_sampling_factor"=>12,"diagnostics_every_step"=>get(ENV,"DIAGNOSTICS_EVERY_STEP","0")=="1",
      "separation_exclusion"=>"one-sixth of loop node count; straight segments; nearest periodic image"))
    save_toml(joinpath(dir,"config.toml"),cfg)
    for f in ("common.jl","dynamics.jl","instrumentation.jl");cp(joinpath(STUDY,f),joinpath(dir,f));end
    init_time=@timed iter=init(VortexFilamentProblem(fs,tend,p),RK4();dt=0.001dtfactor,
       refinement=RefineBasedOnSegmentLength(hmin,hmax),reconnect=ReconnectFast(drec;nthreads=1,max_passes=2,use_velocity=true),
       adaptivity=AdaptBasedOnVelocity(0.15min(drec,hmin)*dtfactor)|MaximumTimestep(0.001dtfactor)|AdaptBasedOnSegmentLength(0.25dtfactor),fold_periodic=false)
    CURRENT[]=iter
    @assert FFTW_LOCAL.get_num_threads()==Threads.nthreads()
    cfg["fftw_threads_after_planning"]=FFTW_LOCAL.get_num_threads()
    save_toml(joinpath(dir,"config.toml"),cfg)
    open(joinpath(dir,"solver.txt"),"w") do io;show(io,iter);end
    diag=open(joinpath(dir,"diagnostics.csv"),"w")
    println(diag,"t,tstar,step,dt,loops,nodes,ds_min,ds_mean,ds_max,kappa_max,length,energy,Ix,Iy,Iz,H_over_Gamma2,kappa_ds_max,a_kappa_max,lia_cutoff_over_a,min_nonlocal_segment_distance,reconnections,reconnection_length_loss,refinement_length_loss,removed_loops,removed_length")
    cuts=open(joinpath(dir,"cuts.csv"),"w");CUT_IO[]=cuts
    println(cuts,"t_before,t_after,step,i1,i2,j1,j2,cos_angle,angle_degrees,segment_i,segment_j,cut_segment_distance,kappa_i,kappa_j,kappa_ds_i,kappa_ds_j,length_before,length_after")
    audits=open(joinpath(dir,"operations.csv"),"w");AUDIT_IO[]=audits
    println(audits,"t_before,t_after,step,stage,H_over_Gamma2,energy,length,loops,nodes,reconnections")
    snaps=open(joinpath(dir,"snapshots.csv"),"w");println(snaps,"t,tstar,step,file")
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
            near=(0.56<=iter.t<=0.69) || get(ENV,"DIAGNOSTICS_EVERY_STEP","0")=="1"
            if iter.t>=nextdiag || near || event || iter.t>=tend
                output_diag();nextdiag=iter.t+0.01
            end
            if iter.t>=nextsnap || event || iter.t>=tend
                snapshot();nextsnap=iter.t+0.15
            end
            if iter.t>=nextcheck || event
                save_checkpoint(joinpath(dir,@sprintf("checkpoint_%08d.vtkhdf",iter.nstep)),iter);nextcheck=iter.t+0.3
            end
            if iter.t>=tend;status="complete";reason="reached requested t=1.2";break;end
            if stopped();status="checkpointed";reason="resource/time stop";break;end
            if sum(length,iter.fs)>=1024;status="checkpointed";reason="1024 node guard";break;end
            if isempty(iter.fs);status="stopped";reason="no filaments remain";break;end
            oldrec=iter.stats.reconnection_count
            iter.time.dt=min(iter.dt,tend-iter.t)
            useddt=iter.dt
            timing=@elapsed step!(iter)
            if iter.nstep==1;first_step=timing;else;push!(step_times,timing);push!(dts,useddt);end
            event=iter.stats.reconnection_count!=oldrec
            if iter.nstep in (101,501) || (event && iter.nstep>101)
                projected=(tend-iter.t)/minimum(dts)*median(step_times)*1.5
                remaining=parse(Float64,get(ENV,"STUDY_DEADLINE","Inf"))-time()
                pilot=Dict("at_time"=>iter.t,"steps"=>iter.nstep,"median_step_seconds"=>median(step_times),"minimum_observed_dt"=>minimum(dts),"projected_remaining_seconds_1p5_margin"=>projected,"available_seconds"=>remaining)
                save_toml(joinpath(dir,@sprintf("pilot_%08d.toml",iter.nstep)),pilot)
                println(name," pilot ",pilot);flush(stdout)
                if projected>remaining;status="checkpointed";reason="pilot predicts remaining run exceeds invocation/campaign budget";break;end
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
        save_checkpoint(joinpath(dir,"final.vtkhdf"),iter)
        save_toml(joinpath(dir,"completion.toml"),Dict("status"=>status,"reason"=>reason,"final_time"=>iter.t,
          "requested_final_time"=>tend,"steps"=>iter.nstep,"nodes"=>sum(length,iter.fs),"reconnections"=>iter.stats.reconnection_count,
          "init_seconds"=>init_time.time,"init_compile_seconds"=>init_time.compile_time,"first_step_seconds"=>first_step,
          "median_warm_step_seconds"=>isempty(step_times) ? NaN : median(step_times),"dynamics_seconds"=>time()-started))
        open(joinpath(dir,"timings.txt"),"w") do io;show(io,iter.to);end
        close(diag);close(cuts);close(audits);close(snaps)
    end
    println(name,": ",status," t=",iter.t)
end
run()
