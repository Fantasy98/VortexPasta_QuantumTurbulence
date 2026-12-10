include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")

function physical_target_parameters(f,fractions)
    q=GaussLegendre(20);ls=[arcpart(f,j,0.,1.,q) for j in eachindex(f)];cs=[0.;cumsum(ls)];total=sum(ls)
    map(fractions) do frac
        target=frac*total;j=min(searchsortedlast(cs,target),length(f));rem=target-cs[j]
        lo=0.;hi=1.;z=rem/ls[j]
        for k=1:40
            err=arcpart(f,j,0.,z,q)-rem;abs(err)<1e-13 && break
            if err>0;hi=z;else;lo=z;end
            dz=err/((knots(f)[j+1]-knots(f)[j])*norm(f(j,z,Derivative(1))))
            zz=z-dz;z=lo<zz<hi ? zz : (lo+hi)/2
        end
        (1-z)*knots(f)[j]+z*knots(f)[j+1]
    end
end
function main()
    source=only(deserialize(joinpath(STUDY,"inputs/shared_postcut.jls")));q=GaussLegendre(20)
    ls=[arcpart(source,j,0.,1.,q) for j in eachindex(source)];cs=[0.;cumsum(ls)]
    # Fixed shared physical arclength fractions around the two cusp neighborhoods.
    indices=sortperm([source[i,CurvatureScalar()] for i in eachindex(source)];rev=true)[1:8]
    fractions=sort(unique(mod.([(cs[i]+z*ls[i])/sum(ls) for i in indices for z in (0.,.25,.5,.75)],1.)))
    out=open(joinpath(STUDY,"analysis/final_common_location_velocities.csv"),"w")
    println(out,"case,fraction,x,y,z,vx,vy,vz,tx,ty,tz,native_interp_vx,native_interp_vy,native_interp_vz")
    for name in ("physical_original_common","physical_inserted_common","baseline_original_common","baseline_inserted_common","physical_original_halfdt_common")
        dir=joinpath(STUDY,"runs",name);cp=deserialize(joinpath(dir,"final.jls"));f=only(cp.fs);cfg=TOML.parsefile(joinpath(dir,"case.toml"))
        times=physical_target_parameters(f,fractions);g=deepcopy(f)
        a=cfg["operator"]=="physical" ? physical_fields([f],kbparams(),PhysicalLocal(.004)) : fresh_fields([f],kbparams())
        vf=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)));copyto!(nodes(vf),a.vs[1]);Filaments.update_coefficients!(vf;knots=knots(f))
        for t in reverse(times)
            i=min(searchsortedlast(collect(knots(g))[1:length(g)],t),length(g));z=(t-knots(g)[i])/(knots(g)[i+1]-knots(g)[i])
            if 1e-10<z<1-1e-10;Filaments.insert_node!(g,i,z);Filaments.update_after_changing_nodes!(g;removed=false);end
        end
        @assert length(g)<=1024 && shared_shape_error([f],[g])<1e-11
        b=cfg["operator"]=="physical" ? physical_fields([g],kbparams(),PhysicalLocal(.004)) : fresh_fields([g],kbparams())
        for (frac,t) in zip(fractions,times)
            i=argmin([abs(knots(g)[j]-t) for j in eachindex(g)]);@assert abs(knots(g)[i]-t)<1e-10
            tt=normalize(g[i,Derivative(1)])
            println(out,join((name,frac,g[i]...,b.vs[1][i]...,tt...,vf(t)...),','))
        end
    end
    close(out)
end
main()
