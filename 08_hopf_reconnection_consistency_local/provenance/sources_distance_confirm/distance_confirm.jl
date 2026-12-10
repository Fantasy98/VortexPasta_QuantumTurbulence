include("common.jl")
function main_confirm()
    pars=readdlm(joinpath(STUDY,"analysis","continuous_distance_parameters.csv"),',';skipstart=1)
    open(joinpath(STUDY,"analysis","continuous_distance_exact_spline.csv"),"w") do io
        println(io,"run,independent_distance,original_spline_distance,difference,curved_angle_degrees,loop_i,node_i,loop_j,node_j")
        for row in eachrow(pars)
            name,file,zi,zj,dind=row
            dir=joinpath(STUDY,"runs",name)
            filepre=only(filter(f->occursin(r"operation_.*_advected.jls$",f),readdir(dir;join=true)))
            fs=deserialize(filepre);samples=readdlm(joinpath(STUDY,file),',';skipstart=1)
            function locate(k)
                target=Vec3(samples[findfirst(==(k),samples[:,1]),3:5])
                dist(f,i)=norm((f[i]-target).-BOX.*round.((f[i]-target)./BOX))
                best=argmin(first,[(dist(f,i),l,i) for (l,f) in enumerate(fs) for i in eachindex(f)])
                @assert best[1]<1e-12;best[2],best[3]
            end
            l,i=locate(1);m,j=locate(2);f,g=fs[l],fs[m]
            dv=f(i,zi)-g(j,zj);dv=dv.-BOX.*round.(dv./BOX);d=norm(dv)
            tx=f(i,zi,Derivative(1));ty=g(j,zj,Derivative(1));angle=acosd(clamp(dot(tx,ty)/norm(tx)/norm(ty),-1.,1.))
            @assert abs(d-dind)<1e-12
            println(io,join((name,dind,d,d-dind,angle,l,i,m,j),','));flush(io)
        end
    end
end
main_confirm()
