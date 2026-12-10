include("study_helpers.jl")
function main()
    results=Dict{String,Any}()
    for name in ("resolved_a","resolved_b")
        fs=deserialize(joinpath(STUDY,"inputs",name*".jls"));a=physical_fields(fs,kbparams(),SPEC)
        native=deepcopy(fs);instrumented=deepcopy(fs)
        # Actual installed accepted-step path, in a process without evolve.jl hooks.
        TS.advect_filaments!(native,a.vs,1e-5)
        # Same split used solely for operation accounting in evolve.jl.
        TS.advect_filaments!(instrumented,a.vs,1e-5;fbase=fs)
        foreach(Filaments.update_coefficients!,instrumented)
        errors=shape_same_parameter(native,instrumented)
        exact=all(nodes(f)==nodes(g) && knots(f)==knots(g) && Filaments.coefficients(f)==Filaments.coefficients(g) for (f,g) in zip(native,instrumented))
        @assert exact
        results[name]=Dict("exact_nodes_knots_coefficients"=>exact,"shape_derivative_errors"=>errors,"test"=>"Actual installed accepted advection versus fixed-knot intermediate plus native refit at nonzero displacement; no evolve.jl hooks loaded")
    end
    save_toml(joinpath(STUDY,"analysis/instrumentation_check.toml"),results);println(results)
end
main()
