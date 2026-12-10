include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")

function export_arclength(file,fs;n=8192)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,f) in enumerate(fs)
            q=GaussLegendre(20);ls=[arcpart(f,j,0.,1.,q) for j in eachindex(f)];total=sum(ls);cs=[0.;cumsum(ls)]
            for k=0:n-1
                target=k*total/n;j=min(searchsortedlast(cs,target),length(f));remaining=target-cs[j]
                if remaining<=1e-14;z=0.
                else
                    lo=0.;hi=1.;z=remaining/ls[j]
                    for it=1:35
                        err=arcpart(f,j,0.,z,q)-remaining
                        abs(err)<2e-13 && break
                        if err>0;hi=z;else;lo=z;end
                        v=(knots(f)[j+1]-knots(f)[j])*norm(f(j,z,Derivative(1)))
                        zz=z-err/v;z=lo<zz<hi ? zz : (lo+hi)/2
                    end
                end
                println(io,join((l,k+1,f(j,z)...),','))
            end
        end
    end
end
function export_spline_segments(file,fs)
    # Six exact evaluations uniquely determine each degree-five segment.
    open(file,"w") do io
        println(io,"loop,segment,zeta,t0,t1,x,y,z")
        for (l,f) in enumerate(fs),i in eachindex(f),z in range(0,1;length=6)
            println(io,join((l,i,z,knots(f)[i],knots(f)[i+1],f(i,z)...),','))
        end
    end
end
function main()
    dest=joinpath(STUDY,"analysis/geometry");mkpath(dest)
    fs=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"))
    export_arclength(joinpath(dest,"shared_initial.csv"),fs)
    export_spline_segments(joinpath(dest,"shared_initial_segments.csv"),fs)
    out=open(joinpath(STUDY,"analysis/final_fields.csv"),"w")
    println(out,"case,loop,node,t,x,y,z,kappa,vx,vy,vz,tx,ty,tz,h_over_a,h_kappa")
    meta=Dict{String,Any}()
    for name in ("physical_original","physical_original_common","physical_inserted_common","baseline_original_common","baseline_inserted_common","physical_original_halfdt_common")
        dir=joinpath(STUDY,"runs",name);isfile(joinpath(dir,"final.jls")) || continue
        cp=deserialize(joinpath(dir,"final.jls"));fs=cp.fs;p=kbparams();cfg=TOML.parsefile(joinpath(dir,"case.toml"))
        a=cfg["operator"]=="physical" ? physical_fields(fs,p,PhysicalLocal(cfg["half_length"])) : fresh_fields(fs,p)
        for (l,f) in enumerate(fs),i in eachindex(f)
            tt=normalize(f[i,Derivative(1)]);h=cfg["operator"]=="physical" ? cfg["half_length"] : NaN
            println(out,join((name,l,i,knots(f)[i],f[i]...,f[i,CurvatureScalar()],a.vs[l][i]...,tt...,h/CORE,h*f[i,CurvatureScalar()]),','))
        end
        export_arclength(joinpath(dest,name*".csv"),fs)
        export_spline_segments(joinpath(dest,name*"_segments.csv"),fs)
        meta[name]=Dict("time"=>cp.time.t,"nodes"=>sum(length,fs),"H_signed"=>field_diagnostics(fs,a.vs,a.psi,p).H)
    end
    close(out);save_toml(joinpath(STUDY,"analysis/geometry_times.toml"),meta)
end
main()
