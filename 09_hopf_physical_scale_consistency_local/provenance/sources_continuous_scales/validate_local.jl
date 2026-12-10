include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")

function vf_interpolants(fs,vs)
    map(fs,vs) do f,v
        g=Filaments.similar_filament(f;nderivs=Val(0),offset=zero(eltype(f)))
        copyto!(nodes(g),v);Filaments.update_coefficients!(g;knots=knots(f));g
    end
end
function shape_metrics(fs,gs)
    errors=[maximum(norm(f(t,Derivative(d))-g(t,Derivative(d))) for (f,g) in zip(fs,gs) for i in eachindex(f) for z in (0.,.125,.25,.5,.75,.875) for t in ((1-z)*knots(f)[i]+z*knots(f)[i+1],)) for d=0:2]
    Dict("position_error"=>errors[1],"derivative1_error"=>errors[2],"derivative2_error"=>errors[3],
         "nodes_original"=>sum(length,fs),"nodes_inserted"=>sum(length,gs),
         "original_knots_present"=>all(any(abs(knots(g)[j]-knots(f)[i])<1e-13 for j in eachindex(g)) for (f,g) in zip(fs,gs) for i in eachindex(f)),
         "inserted_below_floor_count"=>sum(norm(f[i+1]-f[i])<.016 for f in gs for i in eachindex(f)),
         "original_below_floor_count"=>sum(norm(f[i+1]-f[i])<.016 for f in fs for i in eachindex(f)))
end
function scales(file,fs,hs)
    open(file,"w") do io
        println(io,"loop,segment,zeta,kappa,h,h_over_a,h_kappa,binormal_variation_h")
        for (l,f) in enumerate(fs),i in eachindex(f),z in (0.,.125,.25,.375,.5,.625,.75,.875)
            # Shape-preserving insertion makes the off-node location an exact
            # target of the same neighborhood routine. No geometry refit.
            g=deepcopy(f);idx=i
            if z>0;Filaments.insert_node!(g,i,z);Filaments.update_after_changing_nodes!(g;removed=false);idx=i+1;end
            q=GaussLegendre(10);lens=[arcpart(g,j,0.,1.,q) for j in eachindex(g)]
            d=g[idx,Derivative(1)];dd=g[idx,Derivative(2)];b=cross(d,dd)/norm(d)^3
            for h in hs
                variation=0.
                for sign in (-1,1),fac in (.25,.5,.75,1.)
                    j,zz=arc_boundary(g,idx,fac*h,sign,q,lens);j=mod1(j,length(g))
                    v=g(j,zz,Derivative(1));w=g(j,zz,Derivative(2))
                    variation=max(variation,h*norm(cross(v,w)/norm(v)^3-b))
                end
                println(io,join((l,i,z,norm(b),h,h/CORE,h*norm(b),variation),','))
            end
        end
    end
end
function main()
    fs=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"));gs=insert_midpoints(fs)
    serialize(joinpath(STUDY,"inputs/shared_inserted.jls"),gs)
    save_toml(joinpath(STUDY,"analysis/shape_preservation.toml"),shape_metrics(fs,gs))
    @assert shared_shape_error(fs,gs)<1e-11
    ring=[arclength_filament(define_curve(Ring();scale=1.,translate=(π,π,π)),32)]
    io=open(joinpath(STUDY,"analysis/operator.csv"),"w")
    println(io,"state,h,normal_relative,tangential_relative_total,max_normal,H_original,H_inserted,energy_original,energy_inserted,tight_normal_relative,tight_psi_relative,shell_velocity_max,shell_psi_max,longrange_common_max,interpolant_normal_relative")
    curves=("ring"=>ring,"postcut"=>fs)
    for (state,original) in curves
        inserted=insert_midpoints(original);p=kbparams();base=fresh_fields(original,p)
        insbase=fresh_fields(inserted,p);baseline=shared_velocity(original,inserted,base,insbase)
        save_toml(joinpath(STUDY,"analysis",state*"_baseline.toml"),Dict("normal_relative"=>baseline.normal_rel,"H_original"=>field_diagnostics(original,base.vs,base.psi,p).H,"H_inserted"=>field_diagnostics(inserted,insbase.vs,insbase.psi,p).H))
        # Retained Fourier contribution independently computed on both grids.
        la=map(similar∘nodes,original);lb=map(similar∘nodes,inserted)
        BiotSavart.compute_on_nodes!((velocity=la,),base.cache,original;shortrange=false)
        BiotSavart.compute_on_nodes!((velocity=lb,),insbase.cache,inserted;shortrange=false)
        lr=maximum(norm(la[l][i]-lb[l][findfirst(j->abs(knots(g)[j]-knots(f)[i])<1e-12,eachindex(g))]) for (l,(f,g)) in enumerate(zip(original,inserted)) for i in eachindex(f))
        hs=state=="ring" ? (.004,.008,.016,.3) : (.004,.008,.016)
        results=Dict{Float64,Any}()
        for h in hs
            stopped() && error("Cooperative stop during frozen tests")
            a=physical_fields(original,p,PhysicalLocal(h));b=physical_fields(inserted,p,PhysicalLocal(h))
            tight=physical_fields(original,p,PhysicalLocal(h;q=20,panels=8))
            v=shared_velocity(original,inserted,a,b);vt=shared_velocity(original,original,a,tight)
            psirel=sqrt(sum(sum(abs2,tight.psi[l][i]-a.psi[l][i]) for (l,f) in enumerate(original) for i in eachindex(f))/sum(sum(abs2,a.psi[l][i]) for (l,f) in enumerate(original) for i in eachindex(f)))
            maxv=0.;maxp=0.
            for f in original
                lens=[arcpart(f,j,0.,1.,GaussLegendre(20)) for j in eachindex(f)]
                for i in eachindex(f)
                    min(lens[mod1(i-1,length(f))],lens[i])>h || continue
                    v1,w1=node_correction(f,i,p,PhysicalLocal(h;q=20,panels=8),lens)
                    v2,w2=shell_reference(f,i,p,PhysicalLocal(h;q=20,panels=8))
                    maxv=max(maxv,norm(v2-v1));maxp=max(maxp,norm(w2-w1))
                end
            end
            va=vf_interpolants(original,a.vs);vb=vf_interpolants(inserted,b.vs);dn=0.;rn=0.
            for (l,f) in enumerate(original),i in eachindex(f),z in (.125,.25,.5,.75,.875)
                t=(1-z)*knots(f)[i]+z*knots(f)[i+1];tt=normalize(f(t,Derivative(1)));u=va[l](t);d=vb[l](t)-u
                dn+=sum(abs2,d-dot(d,tt)*tt);rn+=sum(abs2,u-dot(u,tt)*tt)
            end
            da=field_diagnostics(original,a.vs,a.psi,p);db=field_diagnostics(inserted,b.vs,b.psi,p)
            println(io,join((state,h,v.normal_rel,v.tangent_rel_total,v.max_normal,da.H,db.H,da.E,db.E,vt.normal_rel,psirel,maxv,maxp,lr,sqrt(dn/rn)),','));flush(io)
            results[h]=a
            println(state," h=",h," representation normal=",v.normal_rel," tight=",vt.normal_rel," H difference=",db.H-da.H);flush(stdout)
        end
        open(joinpath(STUDY,"analysis",state*"_length_sensitivity.csv"),"w") do out
            println(out,"h1,h2,normal_relative,tangential_relative_total,max_normal,delta_H,delta_energy")
            for (h1,h2) in ((.004,.008),(.008,.016))
                a=results[h1];b=results[h2];v=shared_velocity(original,original,a,b)
                da=field_diagnostics(original,a.vs,a.psi,p);db=field_diagnostics(original,b.vs,b.psi,p)
                println(out,join((h1,h2,v.normal_rel,v.tangent_rel_total,v.max_normal,db.H-da.H,db.E-da.E),','))
            end
        end
    end
    close(io)
    # Direct field comparisons at off-original-node locations: insert original
    # quarter points in BOTH representations (556 and 834 nodes).
    aa=deepcopy(fs);bb=deepcopy(gs)
    for (f,g) in zip(aa,bb)
        for i in reverse(eachindex(f));Filaments.insert_node!(g,2i-1,.5);Filaments.insert_node!(f,i,.25);end
        Filaments.update_after_changing_nodes!(f;removed=false);Filaments.update_after_changing_nodes!(g;removed=false)
    end
    a=physical_fields(aa,kbparams(),PhysicalLocal(.008));b=physical_fields(bb,kbparams(),PhysicalLocal(.008))
    v=shared_velocity(aa,bb,a,b)
    save_toml(joinpath(STUDY,"analysis/common_locations.toml"),Dict("nodes_a"=>sum(length,aa),"nodes_b"=>sum(length,bb),"shape_error"=>shared_shape_error(aa,bb),"normal_relative"=>v.normal_rel,"tangential_relative_total"=>v.tangent_rel_total,"max_normal"=>v.max_normal))
    scales(joinpath(STUDY,"analysis/postcut_scales.csv"),fs,(.004,.008,.016))
    export_common(joinpath(STUDY,"analysis/shared_original_dense.csv"),fs,fs;factor=24)
    export_common(joinpath(STUDY,"analysis/shared_inserted_dense.csv"),fs,gs;factor=24)
    save_toml(joinpath(STUDY,"analysis/environment.toml"),identity())
end
main()
