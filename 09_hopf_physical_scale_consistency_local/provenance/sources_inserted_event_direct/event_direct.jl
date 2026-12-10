include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")
function main()
name=isempty(ARGS) ? "physical_original" : ARGS[1]
cp=deserialize(joinpath(STUDY,"runs",name,"final.jls"));f=only(cp.fs)
candidate_file=isempty(ARGS) ? "event_final_candidates.csv" : name*"_candidates.csv"
c=readdlm(joinpath(STUDY,"analysis",candidate_file),',';skipstart=1)
r=c[end,:];i=Int(r[2]);j=Int(r[4]);s=r[3];t=r[5]
ta=(1-s)*knots(f)[i]+s*knots(f)[i+1];tb=(1-t)*knots(f)[j]+t*knots(f)[j+1]
for iteration=1:30
    rr=f(ta)-f(tb);u=f(ta,Derivative(1));v=f(tb,Derivative(1));uu=f(ta,Derivative(2));vv=f(tb,Derivative(2))
    grad=[dot(rr,u),-dot(rr,v)];H=[dot(u,u)+dot(rr,uu) -dot(u,v);-dot(u,v) dot(v,v)-dot(rr,vv)]
    maximum(abs,grad)<1e-13 && break
    step=H\grad;scale=1.
    while scale>2.0^-20 && sum(abs2,f(ta-scale*step[1])-f(tb-scale*step[2]))>sum(abs2,rr)
        scale/=2
    end
    ta-=scale*step[1];tb-=scale*step[2]
end
rr=f(ta)-f(tb);u=f(ta,Derivative(1));v=f(tb,Derivative(1))
g=deepcopy(f)
for time in sort([ta,tb];rev=true)
    idx=searchsortedlast(collect(knots(g))[1:length(g)],time)
    z=(time-knots(g)[idx])/(knots(g)[idx+1]-knots(g)[idx])
    if 1e-10<z<1-1e-10;Filaments.insert_node!(g,idx,z);Filaments.update_after_changing_nodes!(g;removed=false);end
end
ia=argmin([abs(knots(g)[i]-ta) for i in eachindex(g)]);ib=argmin([abs(knots(g)[i]-tb) for i in eachindex(g)])
@assert norm(g[ia]-f(ta))<1e-10 && norm(g[ib]-f(tb))<1e-10
a=physical_fields([g],kbparams(),PhysicalLocal(.004));dv=a.vs[1][ia]-a.vs[1][ib]
H=[dot(u,u)+dot(rr,f(ta,Derivative(2))) -dot(u,v);-dot(u,v) dot(v,v)-dot(rr,f(tb,Derivative(2)))]
result=Dict("time"=>cp.time.t,"distance"=>norm(rr),"tangent_cosine"=>dot(u,v)/(norm(u)*norm(v)),"stationarity_residual"=>maximum(abs,[dot(rr,u),dot(rr,v)]),"minimum_hessian_eigenvalue"=>eigmin(Symmetric(H)),"direct_velocity_approach"=>dot(rr,dv),"polyline_interpolated_approach"=>r[7],"shape_error"=>shared_shape_error([f],[g]),"parameter_a"=>ta,"parameter_b"=>tb,"field_nodes"=>length(g))
save_toml(joinpath(STUDY,"analysis",isempty(ARGS) ? "event_direct.toml" : name*"_event_direct.toml"),result);println(result)
end
main()
