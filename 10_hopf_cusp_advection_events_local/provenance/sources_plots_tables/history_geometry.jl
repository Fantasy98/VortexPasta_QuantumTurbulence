include("study_helpers.jl")
function main()
    meta=Dict{String,Any}()
    for name in ("resolved_a_fixed_requested","resolved_b_fixed_requested")
        dir=joinpath(STUDY,"runs",name);states=sort(filter(f->startswith(f,"checkpoint_") && endswith(f,".jls"),readdir(dir)))
        for file in states
            cp=deserialize(joinpath(dir,file));key=name*"_"*splitext(file)[1]
            export_geometry(key,cp.fs;n=4096)
            meta[key]=Dict("run"=>name,"time"=>cp.time.t,"step"=>cp.time.nstep,"nodes"=>sum(length,cp.fs),"samples"=>4096)
            stopped() && error("Resource deadline")
        end
    end
    save_toml(joinpath(STUDY,"analysis/history_geometry_index.toml"),meta)
end
main()
