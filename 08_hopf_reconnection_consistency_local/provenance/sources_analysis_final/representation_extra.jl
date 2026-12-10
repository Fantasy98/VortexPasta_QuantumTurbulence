include("common.jl")
include("audit_helpers.jl")
function velocity_filaments(fs,vs)
    map(fs,vs) do f,v
        g=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)))
        copyto!(nodes(g),v);Filaments.update_coefficients!(g;knots=knots(f));g
    end
end
function main_extra()
    src=joinpath(STUDY,"..","07_hopf_reconnection_consistency_local","analysis")
    io=open(joinpath(STUDY,"analysis","interpolation_decomposition.csv"),"w")
    println(io,"state,H_original,H_inserted,H_original_velocity_preserved,H_new_common_node_velocities,field_change_at_original_nodes,enriched_interpolation_remainder,matched_length_delta_H,matched_length_normal_velocity_relative,matched_length_core_min,matched_length_curvature_max")
    jq=open(joinpath(STUDY,"analysis","separate_quadrature.csv"),"w")
    println(jq,"state,representation,source_q,near_q,delta_H,normal_velocity_relative,diagnostic_q16_minus_q10")
    for state in ("precut","postcut","evolved")
        stopped()&&break
        fs=deserialize(joinpath(src,state*"_original.jls"));gs=deserialize(joinpath(src,state*"_inserted.jls"))
        p=kbparams();a=evaluate_audit(fs,p);b=evaluate_audit(gs,p)
        va=velocity_filaments(fs,a.vs);vp=insert_midpoints(va)
        hp=Diagnostics.helicity(gs,vp,p;quad=GaussLegendre(10))/GAMMA^2
        @assert abs(hp-a.h)<1e-11
        common=map(enumerate(fs)) do (l,f)
            [b.vs[l][findfirst(k->abs(knots(gs[l])[k]-knots(f)[i])<1e-12,eachindex(gs[l]))] for i in eachindex(f)]
        end
        hc=Diagnostics.helicity(fs,common,p;quad=GaussLegendre(10))/GAMMA^2
        matched=evaluate_audit(gs,kbparams(;frac=.4);frac=.4)
        v=shared_velocity(fs,gs,a,matched);matched_v=v
        println(io,join((state,a.h,b.h,hp,hc,hc-a.h,b.h-hc,matched.h-a.h,v.normal_rel,matched.local_core_min,matched.local_curvature_max),','));flush(io)
        open(joinpath(STUDY,"analysis",state*"_common_velocity.csv"),"w") do out
            println(out,"loop,node,t,x,y,z,curvature,normal_difference,tangential_difference,normal_speed_original,normal_speed_inserted")
            for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f)
                t=knots(f)[i];j=findfirst(k->abs(knots(g)[k]-t)<1e-12,eachindex(g));tt=normalize(f[i,Derivative(1)])
                dv=b.vs[l][j]-a.vs[l][i];vn=a.vs[l][i]-dot(a.vs[l][i],tt)*tt;wn=b.vs[l][j]-dot(b.vs[l][j],tt)*tt
                println(out,join((l,i,t,f[i]...,f[i,CurvatureScalar()],norm(wn-vn),dot(dv,tt),norm(vn),norm(wn)),','))
            end
        end
        if state=="postcut"
            for (rep,shapes,base) in (("original",fs,a),("inserted",gs,b)),(q,qn) in ((16,10),(10,24))
                cur=evaluate_audit(shapes,kbparams(;q,qnear=qn));v=shared_velocity(shapes,shapes,base,cur)
                println(jq,join((state,rep,q,qn,cur.h-base.h,v.normal_rel,cur.h16-cur.h),','));flush(jq)
            end
        end
        println(state," interpolation decomposition: ",hc-a.h," ",b.h-hc," matched-length normal sensitivity ",matched_v.normal_rel);flush(stdout)
    end
    close(io);close(jq)
    RC=VortexPasta.Reconnections
    fs=deserialize(joinpath(src,"precut_original.jls"));a=fresh_fields(fs,kbparams());vf=velocity_filaments(fs,a.vs)
    crit=ReconnectFast(.06;nthreads=1,max_passes=2,use_velocity=true);cache=RC.init_cache(crit,fs,(BOX,BOX,BOX));RC._update_cache!(cache,fs,vf)
    counts=[Threads.Atomic{Int}(0) for _ in 1:Threads.maxthreadid()]
    RC.CellLists.foreach_pair(cache.cl,cache.nodes;folded=Val(true)) do _,i,j
        Threads.atomic_add!(counts[Threads.threadid()],1)
    end
    save_toml(joinpath(STUDY,"analysis","celllist_threads.toml"),Dict("configured_reconnection_threads"=>1,"callback_counts_by_thread_id"=>[c[] for c in counts],"note"=>"Installed serial fast reconnection calls this internally threaded CellLists iterator. No change to installed code or rule in initial pair; thread-count setting alone does not establish serial ordering."))
    save_toml(joinpath(STUDY,"analysis","environment.toml"),identity())
end
main_extra()
