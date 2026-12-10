include("dynamics.jl")
include("audit_helpers.jl")
include("fast_gate_copy.jl")
const RC=VortexPasta.Reconnections
function velocity_filaments(fs,vs)
    map(fs,vs) do f,v
        g=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)))
        copyto!(nodes(g),v)
        Filaments.update_coefficients!(g;knots=knots(f))
        g
    end
end
function main_gates()
    base=joinpath(STUDY,"..","07_hopf_reconnection_consistency_local","analysis")
    summary=Dict{String,Any}()
    for state in ("approach","precut"),rep in ("original","inserted")
        stopped()&&break
        fs=deserialize(joinpath(base,state*"_"*rep*".jls"));p=kbparams();a=fresh_fields(fs,p)
        vs=velocity_filaments(fs,a.vs);n1=length(fs[1]);f,g=fs
        fast=ReconnectFast(.06;nthreads=1,max_passes=2,use_velocity=true)
        c=RC.init_cache(fast,fs,(BOX,BOX,BOX));RC._update_cache!(c,fs,vs)
        candidates=Set{Tuple{Int,Int}}();lk=ReentrantLock()
        RC.CellLists.foreach_pair(c.cl,c.nodes;folded=Val(true)) do _,i,j
            lock(lk) do;push!(candidates,minmax(i,j));end
        end
        counts=Dict{String,Int}();actual_counts=Dict{String,Int}();checked=0
        open(joinpath(STUDY,"analysis",state*"_"*rep*"_fast_gates.csv"),"w") do io
            println(io,"i,j,gate,in_cell_candidates,node_distance,approach_dot,length_before,length_after,cos_angle,chord_distance,curved_distance")
            for i in eachindex(f),j0 in eachindex(g)
                j=n1+j0
                kw=(;Ls=c.Ls,node_prev=c.node_prev,node_next=c.node_next)
                r=RC.audit_fast_gate(fast,c.nodes,c.velocities,i,j;kw...)
                original=RC.should_reconnect(fast,c.nodes,c.velocities,i,j;kw...)
                @assert (original!==nothing)==(r.gate=="accepted")
                if original!==nothing;@assert original==r.info;end
                checked+=1;counts[r.gate]=get(counts,r.gate,0)+1
                actual=(i,j) in candidates
                if actual;actual_counts[r.gate]=get(actual_counts,r.gate,0)+1;end
                m=r.metrics
                get(m,"node_distance",Inf)>.12 && continue
                cd=NaN;curved=NaN
                if haskey(m,"selected_indices")
                    ii,_,jj,_=m["selected_indices"];jj-=n1
                    x=f[ii];y=x+periodic(g[jj]-x)
                    cd=segment_distance(x,periodic(f[ii+1]-x),y,periodic(g[jj+1]-g[jj]))
                    curved=norm(Filaments.find_min_distance(f,g,ii,jj;periods=(BOX,BOX,BOX),maxiter=50,rtol=1e-12).d⃗)
                end
                println(io,join((i,j0,r.gate,actual,(get(m,k,NaN) for k in ("node_distance","approach_dot","length_before","length_after","cos_angle"))...,cd,curved),','))
            end
        end
        dist=ReconnectBasedOnDistance(.06;max_passes=1,use_velocity=true,decrease_length=true)
        dc=RC.init_cache(dist,fs,(BOX,BOX,BOX));accepted=RC.find_reconnection_pairs!(dc,fs,vs)
        dcounts=Dict{String,Int}()
        open(joinpath(STUDY,"analysis",state*"_"*rep*"_distance_gates.csv"),"w") do io
            println(io,"i,j,gate,chord_distance,curved_distance,approach_dot,length_before,length_after,cos_angle,installed_geometry_pass")
            for i in eachindex(f),j in eachindex(g)
                x=f[i];y=x+periodic(g[j]-x)
                cd=segment_distance(x,periodic(f[i+1]-x),y,periodic(g[j+1]-g[j]))
                cd>.12 && continue # explicitly bounded close-strand diagnostic, not the installed finder
                info=RC.should_reconnect(dist,f,g,i,j;periods=(BOX,BOX,BOX),can_return_nothing=Val(false))
                tx=f(i,info.ζx,Derivative(1));ty=g(j,info.ζy,Derivative(1));ca=dot(tx,ty)/norm(tx)/norm(ty)
                approach=dot(info.d⃗,vs[1](i,info.ζx)-vs[2](j,info.ζy))
                gate=info.d²>.06^2 ? "curved_distance" : info.length_after>info.length_before ? "length" : ca>=.97 ? "angle" : approach>0 ? "approach" : "accepted"
                original=RC.should_reconnect(dist,f,g,i,j;periods=(BOX,BOX,BOX))
                @assert (original!==nothing)==(gate in ("approach","accepted"))
                dcounts[gate]=get(dcounts,gate,0)+1
                println(io,join((i,j,gate,cd,sqrt(info.d²),approach,info.length_before,info.length_after,ca,original!==nothing),','))
            end
        end
        key=state*"_"*rep
        summary[key]=Dict("fast_all_crossloop_counts"=>counts,"fast_cell_candidate_counts"=>actual_counts,"fast_checked_against_installed"=>checked,"distance_near_chord_counts"=>dcounts,"distance_actual_candidate_count"=>length(accepted),"distance_scan_chord_cutoff"=>.12)
        for (method,crit) in (("fast",fast),("distance",dist))
            dir=joinpath(STUDY,"analysis","gates_"*key*"_"*method);mkdir(dir);RUN_DIR[]=dir
            before=deepcopy(fs);after=deepcopy(fs)
            CURRENT[]=(;fs=after,t=0.,dt=0.,nstep=0)
            CUT_IO[]=open(joinpath(dir,"cuts.csv"),"w")
            println(CUT_IO[],"t_before,t_after,step,i1,i2,j1,j2,cos_angle,angle_degrees,segment_i,segment_j,cut_segment_distance,kappa_i,kappa_j,kappa_ds_i,kappa_ds_j,length_before,length_after")
            result=RC.reconnect!(RC.init_cache(crit,after,(BOX,BOX,BOX)),after,vs)
            close(CUT_IO[])
            aa=fresh_fields(after,p)
            da=field_diagnostics(before,a.vs,a.psi,p);db=field_diagnostics(after,aa.vs,aa.psi,p)
            dense_write(joinpath(dir,"before_dense.csv"),before);dense_write(joinpath(dir,"after_dense.csv"),after)
            serialize(joinpath(dir,"after.jls"),after)
            summary[key][method*"_operation"]=Dict("result"=>Dict(string(k)=>v for (k,v) in pairs(result)),"H_before"=>da.H,"H_after"=>db.H,"delta_H"=>db.H-da.H,"spline_length_before"=>da.L,"spline_length_after"=>db.L,"polygon_length_before"=>sum(norm(h[i+1]-h[i]) for h in before for i in eachindex(h)),"polygon_length_after"=>sum(norm(h[i+1]-h[i]) for h in after for i in eachindex(h)))
        end
        save_toml(joinpath(STUDY,"analysis","gate_summary.toml"),summary)
        println(key," ",summary[key]);flush(stdout)
    end
end
main_gates()
