include("dynamics.jl")
io=open(joinpath(STUDY,"analysis/event_stationarity_audit.csv"),"w")
println(io,"state,factor,minimum_nonlocal_distance,all_close_segment_pairs,most_negative_approach,approaching_local_minima")
for state in ("initial","final")
    cp=deserialize(joinpath(STUDY,"runs/physical_original",state*".jls"));fs=cp.fs
    a=physical_fields(fs,kbparams(),PhysicalLocal(.004))
    candidates=open(joinpath(STUDY,"analysis/event_"*state*"_candidates.csv"),"w")
    println(candidates,"factor,i,zeta_i,j,zeta_j,chord_distance,approach,chord_cosine,arclength_gap")
    for factor in (2,4,8,16)
        m=event_monitor(fs,a.vs;factor,candidates_io=candidates)
        println(io,join((state,factor,m.distance,m.near,m.approachmin,m.relevant),','));flush(io)
        println(state," factor=",factor," ",m);flush(stdout)
    end
    close(candidates)
end
close(io)
