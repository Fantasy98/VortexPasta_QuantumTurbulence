include("common.jl")
function main_fields()
    for name in ("fast_shared","distance_shared","distance_inserted")
        dir=joinpath(STUDY,"runs",name);isfile(joinpath(dir,"completion.toml"))||continue
        files=filter(f->occursin(r"operation_.*_refined.jls$",f),readdir(dir;join=true))
        push!(files,joinpath(dir,"final.jls"))
        for file in files
            stopped()&&return
            state=deserialize(file);fs=endswith(file,"final.jls") ? state.fs : state
            a=fresh_fields(fs,kbparams())
            open(replace(file,".jls"=>"_fields.csv"),"w") do io
                println(io,"loop,node,x,y,z,vx,vy,vz,normal_vx,normal_vy,normal_vz,normal_speed,curvature,local_min_over_core,local_max_over_core,local_min_times_curvature,local_max_times_curvature")
                for (l,f) in enumerate(fs),i in eachindex(f)
                    tt=normalize(f[i,Derivative(1)]);v=a.vs[l][i];vn=v-dot(v,tt)*tt;k=f[i,CurvatureScalar()]
                    ls=BiotSavart._compute_subsegment_lengths(f,i,GaussLegendre(16),BiotSavart.lia_integration_limits(.2))
                    println(io,join((l,i,f[i]...,v...,vn...,norm(vn),k,minimum(ls)/CORE,maximum(ls)/CORE,minimum(ls)*k,maximum(ls)*k),','))
                end
            end
        end
    end
end
main_fields()
