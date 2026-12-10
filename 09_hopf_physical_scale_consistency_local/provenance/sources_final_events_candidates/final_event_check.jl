include("dynamics.jl")
function main()
    io=open(joinpath(STUDY,"analysis/final_event_refinement.csv"),"w")
    println(io,"case,factor,minimum_distance,approaching_local_minima")
    for name in ("physical_original_common","physical_inserted_common","baseline_inserted_common")
        dir=joinpath(STUDY,"runs",name);cp=deserialize(joinpath(dir,"final.jls"));cfg=TOML.parsefile(joinpath(dir,"case.toml"))
        a=cfg["operator"]=="physical" ? physical_fields(cp.fs,kbparams(),PhysicalLocal(.004)) : fresh_fields(cp.fs,kbparams())
        candidates=open(joinpath(STUDY,"analysis",name*"_candidates.csv"),"w")
        println(candidates,"factor,i,zeta_i,j,zeta_j,chord_distance,approach,chord_cosine,arclength_gap")
        for factor in (4,8,16)
            m=event_monitor(cp.fs,a.vs;factor,candidates_io=candidates)
            println(io,join((name,factor,m.distance,m.relevant),','));flush(io)
        end
        close(candidates)
    end
    close(io)
end
main()
