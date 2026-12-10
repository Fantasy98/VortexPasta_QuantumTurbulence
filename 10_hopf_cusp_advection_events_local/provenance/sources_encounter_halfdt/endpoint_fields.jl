include("study_helpers.jl")
function main()
    source=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"));targets=deserialize(joinpath(STUDY,"inputs/targets.jls"));fractions=targets.centers/sum(arclengths(only(source)))
    metrics_file=joinpath(STUDY,"analysis/endpoint_field_metrics.toml")
    result=isfile(metrics_file) ? TOML.parsefile(metrics_file) : Dict{String,Any}();p=kbparams()
    for name in ARGS
        cp=deserialize(joinpath(STUDY,"runs",name,"final.jls"));fs=cp.fs;f=only(fs);ls=arclengths(f)
        times=[arc_location(f,s,ls) for c in fractions*sum(ls) for s in range(c-.25,c+.25;length=257)[1:end-1]]
        rr=direct_targets(fs,times,p);a=physical_fields(fs,p,SPEC);vf=velocity_spline(f,a.vs[1])
        result[name]=Dict("time"=>cp.time.t,"nodes"=>length(f),"targets"=>512,"full"=>interp_metrics(fs,a,times,rr.velocities),"half"=>interp_metrics(fs,a,times,rr.velocities;subset=1:2:length(times)),"quarter"=>interp_metrics(fs,a,times,rr.velocities;subset=1:4:length(times)))
        open(joinpath(STUDY,"analysis",name*"_endpoint_fields.csv"),"w") do io
            println(io,"parameter,arc_relative,x,y,z,vx,vy,vz,ix,iy,iz,tx,ty,tz,kappa")
            for (k,t) in enumerate(times)
                println(io,join((t,-.25+mod(k-1,256)*.5/256,f(t)...,rr.velocities[k]...,vf(t)...,normalize(f(t,Derivative(1)))...,f(t,CurvatureScalar())),','))
            end
        end
        save_toml(joinpath(STUDY,"analysis/endpoint_field_metrics.toml"),result)
        println(name," ",result[name]["full"]);flush(stdout)
        stopped() && break
    end
end
main()
