include("study_helpers.jl")
function main()
    source=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"));target=deserialize(joinpath(STUDY,"inputs/targets.jls"));p=kbparams()
    results=Dict{String,Any}();selected=String[]
    for letter in ("a","b")
        fs=deserialize(joinpath(STUDY,"inputs/floor0p004_"*letter*".jls"));records=Any[]
        # Selection uses velocity/geometry only; H is logged but never selected on.
        for pass=0:5
            a=physical_fields(fs,p,SPEC);m=interp_metrics(fs,a,target.times,target.velocities)
            push!(records,Dict("pass"=>pass,"metrics"=>m,"mesh"=>mesh_stats(fs;floor=.004)))
            println(letter," pass ",pass," ",m);flush(stdout)
            if m["normal_relative_L2"]<=.008 && m["normal_max_over_peak"]<=.02;break;end
            f=only(fs);vf=velocity_spline(f,a.vs[1]);peak=maximum(norm(v-dot(v,normalize(f(t,Derivative(1))))*normalize(f(t,Derivative(1)))) for (t,v) in zip(target.times,target.velocities))
            todo=Set{Int}()
            for (t,v) in zip(target.times,target.velocities)
                u=normalize(f(t,Derivative(1)));dv=vf(t)-v
                if norm(dv-dot(dv,u)*u)>.003peak
                    j=clamp(searchsortedlast(collect(knots(f))[1:length(f)],t),1,length(f))
                    mpoint=f(j,.5)
                    min(norm(mpoint-f[j]),norm(f[j+1]-mpoint))>=.004 && push!(todo,j)
                end
            end
            isempty(todo) && break
            @assert length(f)+length(todo)<=1024
            for i in sort(collect(todo);rev=true);Filaments.insert_node!(f,i,.5);end
            Filaments.update_after_changing_nodes!(f;removed=false)
            stopped() && error("Resource deadline")
        end
        name="resolved_"*letter;push!(selected,name)
        serialize(joinpath(STUDY,"inputs",name*".jls"),fs)
        results[name]=Dict{String,Any}("passes"=>records,"shape_errors"=>shape_same_parameter(source,fs))
    end
    # Fresh denser targets include all original targets and the intervening points.
    f=only(source);ls=arclengths(f)
    times=[arc_location(f,s,ls) for c in target.centers for s in range(c-.25,c+.25;length=257)[1:end-1]]
    seconds=@elapsed ref=direct_targets(source,times,p)
    serialize(joinpath(STUDY,"inputs/validation_targets.jls"),(;times,velocities=ref.velocities,centers=target.centers))
    for name in selected
        fs=deserialize(joinpath(STUDY,"inputs",name*".jls"));a=physical_fields(fs,p,SPEC)
        results[name]["validation_512"]=interp_metrics(fs,a,times,ref.velocities)
        results[name]["validation_256"]=interp_metrics(fs,a,times,ref.velocities;subset=1:2:length(times))
        results[name]["validation_128"]=interp_metrics(fs,a,times,ref.velocities;subset=1:4:length(times))
        results[name]["mesh"]=mesh_stats(fs;floor=.004)
        d=field_diagnostics(fs,a.vs,a.psi,p);results[name]["diagnostics"]=Dict(pairs(d))
        export_geometry(name,fs)
        open(joinpath(STUDY,"analysis",name*"_velocity.csv"),"w") do io
            println(io,"parameter,arc_relative,x,y,z,vx,vy,vz,ix,iy,iz,kappa")
            vf=velocity_spline(only(fs),a.vs[1])
            for (k,t) in enumerate(times);println(io,join((t,-.25+mod(k-1,256)*.5/256,f(t)...,ref.velocities[k]...,vf(t)...,f(t,CurvatureScalar())),','));end
        end
        rr=direct_targets(fs,times,p)
        results[name]["operator_direct_relative"]=sqrt(sum(sum(abs2,v-w) for (v,w) in zip(ref.velocities,rr.velocities))/sum(sum(abs2,v) for v in ref.velocities))
        for policy in ("native","fixed")
            gs=deepcopy(fs);zeros=map(f->fill(zero(eltype(f)),length(f)),fs)
            if policy=="native";TS.advect_filaments!(gs,zeros,0.)
            else;TS.advect_filaments!(gs,zeros,0.;fbase=fs);end
            aa=physical_fields(gs,p,SPEC);dd=field_diagnostics(gs,aa.vs,aa.psi,p)
            key=name*"_zero_"*policy;serialize(joinpath(STUDY,"inputs",key*".jls"),gs);export_geometry(key,gs)
            tangentdiff=maximum(norm(normalize(g[i,Derivative(1)])-normalize(f[i,Derivative(1)])) for (f,g) in zip(fs,gs) for i in eachindex(f))
            kappadiff=maximum(abs(g[i,CurvatureScalar()]-f[i,CurvatureScalar()]) for (f,g) in zip(fs,gs) for i in eachindex(f))
            results[name]["zero_"*policy]=Dict("node_change"=>maximum(norm(g[i]-f[i]) for (f,g) in zip(fs,gs) for i in eachindex(f)),"knot_change"=>maximum(abs.(collect(knots(only(gs)))-collect(knots(only(fs))))),"H_before"=>d.H,"H_after"=>dd.H,"energy_before"=>d.E,"energy_after"=>dd.E,"length_before"=>d.L,"length_after"=>dd.L,"tangent_at_common_node_change"=>tangentdiff,"curvature_at_common_node_change"=>kappadiff,"common_parameter_differences_not_shape_distance"=>shape_same_parameter(fs,gs))
        end
        println(name," validated ",results[name]["validation_512"]);flush(stdout)
    end
    results["reference"]=Dict("nodes"=>ref.nodes,"shape_error"=>ref.shape_error,"wall_seconds"=>seconds)
    save_toml(joinpath(STUDY,"analysis/velocity_refinement.toml"),results)
end
main()
