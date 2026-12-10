include("fast_gate_copy.jl")
const RC=VortexPasta.Reconnections
periodic(r)=r-BOX*round.(r/BOX)
function audit_rules(name,fs,a)
    f=only(fs);vs=[velocity_spline(f,a.vs[1])];Ls=(BOX,BOX,BOX)
    fast=RC.ReconnectFast(.06;nthreads=1,max_passes=1,use_velocity=true,decrease_length=true)
    cache=RC.init_cache(fast,deepcopy(fs),Ls);RC._update_cache!(cache,fs,vs)
    candidates=Set{Tuple{Int,Int}}();lk=ReentrantLock()
    RC.CellLists.foreach_pair(cache.cl,cache.nodes;folded=Val(true)) do _,i,j
        lock(lk) do;push!(candidates,minmax(i,j));end
    end
    counts=Dict{String,Int}();actual=Dict{String,Int}();checked=0
    open(joinpath(STUDY,"analysis",name*"_fast_gates.csv"),"w") do io
        println(io,"i,j,gate,in_cell_candidates,node_distance,approach_dot,length_before,length_after,cos_angle")
        for i in eachindex(f),j=i+1:length(f)
            kw=(;Ls=cache.Ls,node_prev=cache.node_prev,node_next=cache.node_next)
            r=RC.audit_fast_gate(fast,cache.nodes,cache.velocities,i,j;kw...)
            native=RC.should_reconnect(fast,cache.nodes,cache.velocities,i,j;kw...)
            @assert (native!==nothing)==(r.gate=="accepted")
            native!==nothing && @assert native==r.info
            checked+=1;counts[r.gate]=get(counts,r.gate,0)+1
            incell=(i,j) in candidates
            incell && (actual[r.gate]=get(actual,r.gate,0)+1)
            get(r.metrics,"node_distance",Inf)>.12 && continue
            println(io,join((i,j,r.gate,incell,(get(r.metrics,k,NaN) for k in ("node_distance","approach_dot","length_before","length_after","cos_angle"))...),','))
        end
    end
    dist=RC.ReconnectBasedOnDistance(.06;max_passes=1,use_velocity=true,decrease_length=true)
    dc=RC.init_cache(dist,deepcopy(fs),Ls);accepted=RC.find_reconnection_pairs!(dc,fs,vs)
    dcounts=Dict{String,Int}();ls=arclengths(f);cs=cumsum(ls).-ls/2;tot=sum(ls)
    open(joinpath(STUDY,"analysis",name*"_distance_gates.csv"),"w") do io
        println(io,"i,j,gate,chord_distance,curved_distance,approach_dot,length_before,length_after,cos_angle,installed_geometry_pass")
        for i in eachindex(f),j=i+1:length(f)
            da=abs(cs[i]-cs[j]);min(da,tot-da)<.2 && continue
            w=periodic(f[i]-f[j]);u=periodic(f[i+1]-f[i]);v=periodic(f[j+1]-f[j])
            norm(w+(u-v)/2)-(norm(u)+norm(v))/2>.12 && continue
            chord=closest_segments(w,u,v)[1];chord>.12 && continue
            info=RC.should_reconnect(dist,f,f,i,j;periods=Ls,can_return_nothing=Val(false))
            tx=f(i,info.ζx,Derivative(1));ty=f(j,info.ζy,Derivative(1));ca=dot(tx,ty)/norm(tx)/norm(ty)
            approach=dot(info.d⃗,vs[1](i,info.ζx)-vs[1](j,info.ζy))
            gate=info.d²>.06^2 ? "curved_distance" : info.length_after>info.length_before ? "length" : ca>=.97 ? "angle" : approach>0 ? "approach" : "accepted"
            native=RC.should_reconnect(dist,f,f,i,j;periods=Ls)
            @assert (native!==nothing)==(gate in ("approach","accepted"))
            dcounts[gate]=get(dcounts,gate,0)+1
            println(io,join((i,j,gate,chord,sqrt(info.d²),approach,info.length_before,info.length_after,ca,native!==nothing),','))
        end
    end
    result=Dict{String,Any}("fast_all_pair_counts"=>counts,"fast_actual_cell_counts"=>actual,"fast_checked_pairs"=>checked,"distance_near_counts"=>dcounts,"distance_actual_candidate_count"=>length(accepted))
    # Read-only acceptance audit: no mutation or callbacks are invoked.
    return result
end
