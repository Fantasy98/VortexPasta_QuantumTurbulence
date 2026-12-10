const LOAD_START=time()
include("common.jl")
const LOAD_SECONDS=time()-LOAD_START
function evaluate(fs,p)
    # New cache and output buffers for every configuration; geometry never advances.
    setup=@timed cache=BiotSavart.init_cache(p)
    @assert FFTW_LOCAL.get_num_threads()==Threads.nthreads()
    vs=map(similar∘nodes,fs);psi=map(similar∘nodes,fs)
    warm=@timed BiotSavart.compute_on_nodes!((velocity=vs,streamfunction=psi),cache,fs)
    tv=Float64[]; tb=Float64[]
    for _=1:3
        push!(tv,@elapsed BiotSavart.compute_on_nodes!((velocity=vs,),cache,fs))
        push!(tb,@elapsed BiotSavart.compute_on_nodes!((velocity=vs,streamfunction=psi),cache,fs))
    end
    d=field_diagnostics(fs,vs,psi,p)
    dq=field_diagnostics(fs,vs,psi,p;q=16)
    (;vs,psi,d,cache_bytes=Base.summarysize(cache),setup=setup.time,setup_compile=setup.compile_time,warm=warm.time,warm_compile=warm.compile_time,
      tv=median(tv),tb=median(tb),diagnostic_Hdiff=abs(d.H-dq.H),diagnostic_Ediff=abs(d.E/dq.E-1))
end
function errors(a,b)
    dif=[norm(v-w) for (vs,ws) in zip(a.vs,b.vs) for (v,w) in zip(vs,ws)]
    den=sum(sum(abs2,v) for vs in b.vs for v in vs)
    (sqrt(sum(abs2,dif)/den),maximum(dif),abs(a.d.H-b.d.H),abs(a.d.E/b.d.E-1))
end
function main()
    tag=get(ENV,"BENCH_TAG","threads$(Threads.nthreads())")
    save_toml(joinpath(STUDY,"analysis","environment_$tag.toml"),merge(identity(),Dict("load_seconds"=>LOAD_SECONDS)))
    states=[(s,read_curves(joinpath(STUDY,"frozen",s*".csv"))) for s in ("initial64","pre_event","post_event","later")]
    push!(states,("initial128",initial_n(128)))
    if !isempty(ARGS)
        states=[(basename(f),read_curves(f)) for f in ARGS]
    end
    meshes=parse.(Int,split(get(ENV,"BENCH_MESHES","32,48,64"),','))
    out=open(joinpath(STUDY,"analysis","benchmark_$tag.csv"),"w")
    println(out,"state,kernel,mesh,rtol,quadrature,support,threads,nodes,setup_seconds,setup_compile_seconds,first_eval_seconds,first_eval_compile_seconds,velocity_median_seconds,both_median_seconds,relative_velocity_L2,max_nodal_velocity_error,abs_Hdiff,relative_Ediff,H,E,diagnostic_q10_q16_Hdiff,diagnostic_q10_q16_Ediff,pass")
    for (name,fs) in states
        stopped() && break
        original=deepcopy(fs)
        println("REFERENCE ",name);flush(stdout)
        ref=evaluate(fs,kbparams(64;rtol=1e-10,q=12))
        save_toml(joinpath(STUDY,"analysis","reference_$(tag)_$(name).toml"),
          Dict("setup_seconds"=>ref.setup,"setup_compile_seconds"=>ref.setup_compile,"first_eval_seconds"=>ref.warm,
          "first_eval_compile_seconds"=>ref.warm_compile,"velocity_seconds"=>ref.tv,"both_seconds"=>ref.tb,
          "cache_bytes"=>ref.cache_bytes,"H"=>ref.d.H,"energy"=>ref.d.E,"effective_fftw_threads"=>FFTW_LOCAL.get_num_threads()))
        configs=[("KB",m,1e-8,10,6) for m in meshes]
        if Threads.nthreads()==4
            push!(configs,("Gaussian",64,0.0,12,6))
            name in ("initial64","post_event") && push!(configs,("KB",64,1e-12,16,8))
        end
        for (kernel,m,tol,q,support) in configs
            stopped() && break
            a=evaluate(fs,kbparams(m;rtol=tol,q,support,kernel))
            e=errors(a,ref); pass=e[1]<=1e-7 && e[3]<=1e-5 && e[4]<=1e-6
            println(out,join((name,kernel,m,tol,q,support,Threads.nthreads(),sum(length,fs),a.setup,a.setup_compile,a.warm,a.warm_compile,a.tv,a.tb,e...,a.d.H,a.d.E,a.diagnostic_Hdiff,a.diagnostic_Ediff,pass),','));flush(out)
            @printf("%s %s %d q%d: v=%.3g H=%.3g E=%.3g time=%.4gs pass=%s\n",name,kernel,m,q,e[1],e[3],e[4],a.tv,pass);flush(stdout)
            @assert all(nodes(f)==nodes(g) for (f,g) in zip(fs,original))
            GC.gc()
        end
    end
    close(out)
end
main()
