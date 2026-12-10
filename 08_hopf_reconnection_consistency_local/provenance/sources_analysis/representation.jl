include("common.jl")

function insert_midpoints(fs)
    out=deepcopy(fs)
    @assert 2sum(length,out)<=1024
    for f in out
        for i in reverse(eachindex(f));Filaments.insert_node!(f,i,0.5);end
        Filaments.update_after_changing_nodes!(f;removed=false)
    end
    out
end
function shared_shape_error(fs,gs)
    maximum(norm(f(t)-g(t)) for (f,g) in zip(fs,gs) for i in eachindex(f) for z in (0.,.125,.25,.5,.75,.875) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],))
end
function shared_velocity(fs,gs,a,b)
    dv2=0.;ref2=0.;dn2=0.;rn2=0.;dt2=0.;maxn=0.
    for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f)
        t=knots(f)[i];j=findfirst(k->abs(knots(g)[k]-t)<1e-12,eachindex(g))
        @assert j!==nothing
        tangent=normalize(f[i,Derivative(1)])
        dv=b.vs[l][j]-a.vs[l][i];v=a.vs[l][i]
        dn=dv-dot(dv,tangent)*tangent;vn=v-dot(v,tangent)*tangent
        dv2+=sum(abs2,dv);ref2+=sum(abs2,v);dn2+=sum(abs2,dn);rn2+=sum(abs2,vn);dt2+=dot(dv,tangent)^2;maxn=max(maxn,norm(dn))
    end
    (;vrel=sqrt(dv2/ref2),normal_rel=sqrt(dn2/rn2),tangent_rel_total=sqrt(dt2/ref2),max_normal=maxn)
end
function evaluate_audit(fs,p;frac=.2)
    a=fresh_fields(fs,p)
    h=Diagnostics.helicity(fs,a.vs,p;quad=GaussLegendre(10))/GAMMA^2
    h16=Diagnostics.helicity(fs,a.vs,p;quad=GaussLegendre(16))/GAMMA^2
    hn=Diagnostics.helicity(fs,a.vs,p;quad=nothing)/GAMMA^2
    lia=map(similar∘nodes,fs)
    BiotSavart.compute_on_nodes!((velocity=lia,),a.cache,fs;LIA=Val(:only))
    hl=Diagnostics.helicity(fs,lia,p;quad=GaussLegendre(16))/GAMMA^2
    hln=Diagnostics.helicity(fs,lia,p;quad=nothing)/GAMMA^2
    ls=[minimum(BiotSavart._compute_subsegment_lengths(f,i,GaussLegendre(16),BiotSavart.lia_integration_limits(frac))) for f in fs for i in eachindex(f)]
    ks=[maximum(f(i,z,CurvatureScalar()) for z in (0.,.25,.5,.75,1.)) for f in fs for i in eachindex(f)]
    (;a...,h,h16,hn,hl,hln,local_core_min=minimum(ls)/CORE,local_curvature_max=maximum(ls.*ks))
end
function export_common(file,fs,gs;factor=12)
    open(file,"w") do io
        println(io,"loop,node,x,y,z")
        for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f),j=0:factor-1
            t=(1-j/factor)*knots(f)[i]+j/factor*knots(f)[i+1]
            println(io,join((l,(i-1)*factor+j+1,g(t)...),','))
        end
    end
end
function main_representation()
    old=joinpath(STUDY,"..","06_hopf_pra_target_local","runs","curvature_floor128")
    files=[("approach","curve_00002834.jls"),("precut","operation_00002963_advected.jls"),("postcut","operation_00002963_reconnected.jls"),("evolved","curve_00004988.jls")]
    settings=[("base",10,10,.2),("q16",16,16,.2),("local04",16,16,.4),("local01",16,24,.1)]
    io=open(joinpath(STUDY,"analysis","representation.csv"),"w")
    println(io,"state,setting,source_q,near_q,fraction,nodes_original,nodes_inserted,shape_error,H_original,H_inserted,delta_H,H_original_q16,H_inserted_q16,H_original_nodal,H_inserted_nodal,LIA_H_original,LIA_H_inserted,LIA_H_original_nodal,LIA_H_inserted_nodal,velocity_relative,normal_velocity_relative,tangent_difference_relative_total,max_normal_difference,original_local_core_min,inserted_local_core_min,original_local_curvature_max,inserted_local_curvature_max")
    io2=open(joinpath(STUDY,"analysis","field_setting_sensitivity.csv"),"w")
    println(io2,"state,representation,setting,delta_H_from_base,normal_velocity_relative_from_base,velocity_relative_from_base")
    for (tag,name) in files
        stopped()&&break
        fs=deserialize(joinpath(old,name));gs=insert_midpoints(fs);err=shared_shape_error(fs,gs);@assert err<1e-11
        export_common(joinpath(STUDY,"analysis",tag*"_original_common.csv"),fs,fs)
        export_common(joinpath(STUDY,"analysis",tag*"_inserted_common.csv"),fs,gs)
        serialize(joinpath(STUDY,"analysis",tag*"_original.jls"),fs)
        serialize(joinpath(STUDY,"analysis",tag*"_inserted.jls"),gs)
        base_a=nothing;base_b=nothing
        for (setting,q,qn,frac) in settings
            stopped()&&break
            p=kbparams(;q,qnear=qn,frac)
            a=evaluate_audit(fs,p;frac);b=evaluate_audit(gs,p;frac)
            v=shared_velocity(fs,gs,a,b)
            println(io,join((tag,setting,q,qn,frac,sum(length,fs),sum(length,gs),err,a.h,b.h,b.h-a.h,a.h16,b.h16,a.hn,b.hn,a.hl,b.hl,a.hln,b.hln,v.vrel,v.normal_rel,v.tangent_rel_total,v.max_normal,a.local_core_min,b.local_core_min,a.local_curvature_max,b.local_curvature_max),','));flush(io)
            if setting=="base";base_a=a;base_b=b;else
                for (rep,cur,base,shapes) in (("original",a,base_a,fs),("inserted",b,base_b,gs))
                    vs=shared_velocity(shapes,shapes,base,cur)
                    println(io2,join((tag,rep,setting,cur.h-base.h,vs.normal_rel,vs.vrel),','));flush(io2)
                end
            end
            println(tag," ",setting," dH=",b.h-a.h," normal relative=",v.normal_rel," shape=",err);flush(stdout)
        end
        GC.gc()
    end
    close(io);close(io2)
    save_toml(joinpath(STUDY,"analysis","representation_environment.toml"),identity())
end
if abspath(PROGRAM_FILE)==@__FILE__;main_representation();end
