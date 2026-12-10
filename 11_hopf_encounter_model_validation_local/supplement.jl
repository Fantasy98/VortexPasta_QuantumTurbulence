include("frozen.jl")
function supplement()
    p=kbparams();tab=readdlm(joinpath(STUDY,"inputs/states.csv"),',';skipstart=1)
    open(joinpath(STUDY,"analysis/variant_quadrature.csv"),"w") do io
    open(joinpath(STUDY,"analysis/native_diagnostics.csv"),"w") do dio
        println(io,"state,representation,h,D_q10_panels4,D_q20_panels8,absolute_difference")
        println(dio,"state,representation,h,H_over_Gamma2,energy,length,nodes")
        for row in eachrow(tab)
            stopped() && error("Budget stop")
            name=string(row[1]);cp=deserialize(joinpath(STUDY,"inputs",name*".jls"));fs=cp.fs
            @assert cp.configuration==TOML.parsefile(joinpath(STUDY,"inputs",name*"_config.toml"))
            m=polished_minimum(only(fs),Float64(row[5]),Float64(row[6]))
            for (rep,gs) in (("saved",fs),("inserted",local_insert(fs,m)))
                mm=polished_minimum(only(gs),m.ta,m.tb)
                for h in (.004,.005,.006)
                    if h!=.004
                        a=evaluate(gs,mm,p,PhysicalLocal(h;q=10,panels=4));b=evaluate(gs,mm,p,PhysicalLocal(h;q=20,panels=8))
                        println(io,join((name,rep,h,a.D,b.D,abs(a.D-b.D)),','));flush(io)
                    end
                    a=physical_fields(gs,p,PhysicalLocal(h;q=20,panels=8));d=field_diagnostics(gs,a.vs,a.psi,p)
                    println(dio,join((name,rep,h,d.H,d.E,d.L,sum(length,gs)),','));flush(dio)
                end
            end
            println("supplement ",name);flush(stdout)
        end
    end
    end
end
supplement()
