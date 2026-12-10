include("common.jl")
include("audit_helpers.jl")
include("physical_local.jl")
function main()
    fs=deserialize(joinpath(STUDY,"inputs/shared_postcut.jls"));gs=insert_midpoints(fs)
    io=open(joinpath(STUDY,"analysis/streamfunction_representation.csv"),"w")
    println(io,"h,common_node_relative,common_node_max,energy_original,energy_inserted")
    for h in (.004,.008,.016)
        a=physical_fields(fs,kbparams(),PhysicalLocal(h));b=physical_fields(gs,kbparams(),PhysicalLocal(h))
        d2=0.;r2=0.;mx=0.
        for (l,(f,g)) in enumerate(zip(fs,gs)),i in eachindex(f)
            j=findfirst(k->abs(knots(g)[k]-knots(f)[i])<1e-12,eachindex(g));dv=b.psi[l][j]-a.psi[l][i]
            d2+=sum(abs2,dv);r2+=sum(abs2,a.psi[l][i]);mx=max(mx,norm(dv))
        end
        println(io,join((h,sqrt(d2/r2),mx,field_diagnostics(fs,a.vs,a.psi,kbparams()).E,field_diagnostics(gs,b.vs,b.psi,kbparams()).E),','));flush(io)
    end
    close(io)
end
main()
