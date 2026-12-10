include("common.jl")
function export_dense(file,fs;factor=24)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,f) in enumerate(fs),i in eachindex(f),j=0:factor-1
            println(io,join((l,(i-1)*factor+j+1,f(i,j/factor)...),','))
        end
    end
end
function main()
    io=open(joinpath(STUDY,"analysis","diagnostic_checks.csv"),"w")
    println(io,"run,state,nodes,H_selected,H_reference,H_tighter_reference,H_no_diagnostic_quad,H_LIA_interpolated,H_LIA_nodal,velocity_ref_tight_L2,H_ref_tight_difference,E_ref_tight_relative,cache_bytes,cache_setup_seconds,cache_setup_compile_seconds,first_eval_seconds,first_eval_compile_seconds")
    checkpoints=Dict{String,Any}()
    for name in ("control64","fine128","halfdt128")
        dir=joinpath(STUDY,"runs",name)
        isfile(joinpath(dir,"completion.toml")) || continue
        files=sort(filter(f->startswith(f,"curve_")&&endswith(f,".jls"),readdir(dir)))
        final=deserialize(joinpath(dir,last(files)))
        cp=load_checkpoint(joinpath(dir,"final.vtkhdf"),Float64,QuinticSplineMethod())
        difference=maximum(norm(x-y) for (f,g) in zip(final,cp.fs) for (x,y) in zip(nodes(f),nodes(g)))
        completion=TOML.parsefile(joinpath(dir,"completion.toml"))
        @assert difference<1e-12 && cp.time.t==completion["final_time"] && cp.time.nstep==completion["steps"]
        @assert cp.stats.reconnection_count==completion["reconnections"]
        checkpoints[name]=Dict("max_coordinate_difference"=>difference,"time"=>cp.time.t,"step"=>cp.time.nstep,"reconnections"=>cp.stats.reconnection_count,"refinement_length_loss"=>cp.stats.refinement_length_loss)
        selected=[last(files); sort(filter(f->startswith(f,"operation_")&&endswith(f,"refined.jls"),readdir(dir)))]
        for f in selected
            stopped() && break
            fs=deserialize(joinpath(dir,f));original=deepcopy(fs)
            p=kbparams();base=fresh_fields(fs,p);d=field_diagnostics(fs,base.vs,base.psi,p)
            noquad=Diagnostics.helicity(fs,base.vs,p;quad=nothing)/GAMMA^2
            localvs=map(similar∘nodes,fs)
            BiotSavart.compute_on_nodes!((velocity=localvs,),base.cache,fs;LIA=Val(:only))
            hl=Diagnostics.helicity(fs,localvs,p;quad=GaussLegendre(10))/GAMMA^2
            hln=Diagnostics.helicity(fs,localvs,p;quad=nothing)/GAMMA^2
            pr=kbparams(64;rtol=1e-10,q=12);r=fresh_fields(fs,pr);dr=field_diagnostics(fs,r.vs,r.psi,pr)
            pt=kbparams(64;rtol=1e-12,q=16,support=8)
            setup=@timed cache=BiotSavart.init_cache(pt)
            @assert FFTW_LOCAL.get_num_threads()==Threads.nthreads()
            vt=map(similar∘nodes,fs);psi=map(similar∘nodes,fs)
            warm=@timed BiotSavart.compute_on_nodes!((velocity=vt,streamfunction=psi),cache,fs)
            dt=field_diagnostics(fs,vt,psi,pt)
            errs=[norm(v-w) for (vs,ws) in zip(r.vs,vt) for (v,w) in zip(vs,ws)]
            rel=sqrt(sum(abs2,errs)/sum(sum(abs2,v) for vs in vt for v in vs))
            println(io,join((name,f,sum(length,fs),d.H,dr.H,dt.H,noquad,hl,hln,rel,abs(dr.H-dt.H),abs(dr.E/dt.E-1),Base.summarysize(cache),setup.time,setup.compile_time,warm.time,warm.compile_time),','));flush(io)
            @assert all(nodes(a)==nodes(b) for (a,b) in zip(fs,original))
            export_dense(joinpath(dir,"geo_"*replace(f,".jls"=>"_dense.csv")),fs)
            println("checked ",name," ",f," H=",d.H," LIA numerical H=",hl," reference_error=",rel);flush(stdout)
            GC.gc()
        end
    end
    close(io);save_toml(joinpath(STUDY,"analysis","checkpoint_checks.toml"),checkpoints)
    p=kbparams();splitting=p.splitting
    save_toml(joinpath(STUDY,"analysis","selected_full.toml"),merge(identity(),Dict("mesh"=>collect(splitting.Ns),"rtol"=>splitting.rtol,"beta"=>splitting.β,"rcut"=>splitting.rcut,"cell_list_cutoff_limit"=>BiotSavart.max_cutoff_distance(CellListsBackend(CPU(),2),BOX),"Gamma"=>GAMMA,"a"=>CORE,"Delta"=>DELTA,"Ls"=>[BOX,BOX,BOX],"quadrature"=>10,"diagnostic_quadrature"=>10,"near_singularity_quadrature"=>10,"nufft_support"=>6,"oversampling"=>1.5,"fftw_planning"=>"MEASURE","lia_segment_fraction"=>0.2)))
end
main()
