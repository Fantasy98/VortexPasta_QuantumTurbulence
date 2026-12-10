include("dynamics.jl")
function main()
    io=open(joinpath(STUDY,"analysis/final_event_refinement.csv"),"w")
    println(io,"case,factor,minimum_distance,approaching_local_minima")
    for name in ("physical_original_common","physical_inserted_common","baseline_inserted_common")
        dir=joinpath(STUDY,"runs",name);cp=deserialize(joinpath(dir,"final.jls"));cfg=TOML.parsefile(joinpath(dir,"case.toml"))
        a=cfg["operator"]=="physical" ? physical_fields(cp.fs,kbparams(),PhysicalLocal(.004)) : fresh_fields(cp.fs,kbparams())
        for factor in (4,8,16)
            m=event_monitor(cp.fs,a.vs;factor)
            println(io,join((name,factor,m.distance,m.relevant),','));flush(io)
        end
    end
    close(io)
end
main()
