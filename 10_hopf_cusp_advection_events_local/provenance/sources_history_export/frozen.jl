include("study_helpers.jl")
function main()
    source=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"));f=only(source);p=kbparams()
    @assert length(f)==278
    export_geometry("source",source)
    ls=arclengths(f);cs=[0.;cumsum(ls)]
    # Fixed physical neighborhoods around the two retained continuous curvature maxima.
    centers=[cs[i]+arcpart(f,i,0.,.9414898025083022,GaussLegendre(20)) for i in (120,259)]
    times=[arc_location(f,s,ls) for c in centers for s in range(c-.25,c+.25;length=129)[1:end-1]]
    direct_seconds=@elapsed ref=direct_targets(source,times,p)
    serialize(joinpath(STUDY,"inputs/targets.jls"),(;times,centers,velocities=ref.velocities))
    save_toml(joinpath(STUDY,"analysis/targets.toml"),Dict("centers_arclength"=>centers,"half_width"=>.25,"count"=>length(times),"direct_nodes"=>ref.nodes,"shape_errors"=>ref.shape_error,"direct_wall_seconds"=>direct_seconds))
    results=Dict{String,Any}()
    reps=Dict("original"=>source,"midpoint"=>insert_midpoints(source))
    for floor in (.008,.004),seed in (false,true)
        name="floor"*replace(string(floor),"."=>"p")*(seed ? "_b" : "_a")
        gs,actions=pre_refine(source;floor,seed)
        reps[name]=gs;serialize(joinpath(STUDY,"inputs",name*".jls"),gs)
        seconds=@elapsed a=physical_fields(gs,p,SPEC)
        metrics=Dict("mesh"=>mesh_stats(gs;floor),"insertions_per_pass"=>actions,"same_parameter_shape_errors"=>shape_same_parameter(source,gs),"full"=>interp_metrics(gs,a,times,ref.velocities),"half"=>interp_metrics(gs,a,times,ref.velocities;subset=1:2:length(times)),"field_wall_seconds"=>seconds,"diagnostics"=>Dict(pairs(field_diagnostics(gs,a.vs,a.psi,p))))
        results[name]=metrics
        export_geometry(name,gs)
        open(joinpath(STUDY,"analysis",name*"_velocity.csv"),"w") do io
            println(io,"parameter,arclength_relative,x,y,z,vx,vy,vz,ix,iy,iz,kappa")
            vf=velocity_spline(only(gs),a.vs[1])
            for (k,t) in enumerate(times)
                println(io,join((t,-.25+mod(k-1,128)*.5/128,f(t)...,ref.velocities[k]...,vf(t)...,f(t,CurvatureScalar())),','))
            end
        end
        println(name," ",metrics);flush(stdout)
        save_toml(joinpath(STUDY,"analysis/resolution.toml"),results)
        stopped() && error("Resource deadline")
    end
    # Evaluate the actual accepted-step update with identically zero velocity,
    # then the installed RK-substep path preserving base knots. No refinement.
    audits=Dict{String,Any}()
    for name in ("original","midpoint","floor0p008_a","floor0p008_b","floor0p004_a","floor0p004_b")
        fs=reps[name];base=physical_fields(fs,p,SPEC);db=field_diagnostics(fs,base.vs,base.psi,p)
        for policy in ("native","fixed")
            gs=deepcopy(fs);zeros=map(f->fill(zero(eltype(f)),length(f)),fs)
            if policy=="native";TS.advect_filaments!(gs,zeros,0.)
            else;TS.advect_filaments!(gs,zeros,0.;fbase=fs);end
            a=physical_fields(gs,p,SPEC);d=field_diagnostics(gs,a.vs,a.psi,p)
            key=name*"_zero_"*policy
            knot_change=maximum(abs.(collect(knots(only(gs)))-collect(knots(only(fs)))))
            audits[key]=Dict("node_change"=>maximum(norm(g[i]-f[i]) for (f,g) in zip(fs,gs) for i in eachindex(f)),"knot_change"=>knot_change,"coefficients_equal"=>Filaments.coefficients(only(gs))==Filaments.coefficients(only(fs)),"common_parameter_differences_not_shape_distance"=>shape_same_parameter(fs,gs),"H_before"=>db.H,"H_after"=>d.H,"energy_before"=>db.E,"energy_after"=>d.E,"length_before"=>db.L,"length_after"=>d.L,"mesh"=>mesh_stats(gs;floor=.004))
            serialize(joinpath(STUDY,"inputs",key*".jls"),gs)
            export_geometry(key,gs)
            println(key," ",audits[key]);flush(stdout)
            save_toml(joinpath(STUDY,"analysis/reconstruction.toml"),audits)
            stopped() && error("Resource deadline")
        end
    end
    # Independent direct target computation from the finest alternate grid.
    gs=reps["floor0p004_b"];rr=direct_targets(gs,times,p)
    op=maximum(norm(v-w) for (v,w) in zip(ref.velocities,rr.velocities))
    save_toml(joinpath(STUDY,"analysis/operator_spotcheck.toml"),Dict("max_velocity_difference"=>op,"relative_L2"=>sqrt(sum(sum(abs2,v-w) for (v,w) in zip(ref.velocities,rr.velocities))/sum(sum(abs2,v) for v in ref.velocities)),"target_shape_error"=>rr.shape_error,"nodes"=>rr.nodes))
    save_toml(joinpath(STUDY,"analysis/environment.toml"),identity())
end
main()
