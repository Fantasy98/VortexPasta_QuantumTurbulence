# Imports, configuration and checkpoint checks only: no solver or output files.
include(joinpath(@__DIR__, "run_eps800_nres128_ngrid64.jl"))

@assert pkgversion(VortexPasta) == v"0.34.19"
@assert CASE.Nres > 0 && CASE.Ngrid > 0 && CASE.nrings > 0
@assert CASE.tsim > 0 && CASE.dt_checkpoint > 0 && CASE.dt_spectra > 0
@assert CASE.ε_target >= 0
@assert CASE.nrun >= 1

Ls = (2π, 2π, 2π)
splitting = KaiserBesselSplitting(; Ls, β = 14, Ns = (CASE.Ngrid, CASE.Ngrid, CASE.Ngrid))
params = ParamsBiotSavart(
    Float64; Γ = 1.0, a = 1e-7, Δ = 1/2, splitting,
    backend_short = CellListsBackend(BACKEND, 2),
    backend_long = NonuniformFFTsBackend(BACKEND; σ = 1.5, m = HalfSupport(4), fftw_flags = FFTW.ESTIMATE),
    quadrature = GaussLegendre(3), quadrature_near_singularity = GaussLegendre(3),
    lia_segment_fraction = 0.2,
)
l_min = 0.75 * Ls[1] / CASE.Nres
@assert isfinite(BiotSavart.kelvin_wave_period(params, l_min))
@assert BiotSavart.kelvin_wave_period(params, l_min) > 0

if CASE.restart !== nothing
    @assert CASE.nrun > 1 "Use nrun > 1 to preserve checkpoint time when continuing."
    @assert isfile(CASE.restart) "The configured restart checkpoint is missing."
    checkpoint = load_checkpoint(CASE.restart, Float64, QuinticSplineMethod(); read_time = true)
    # Construct the problem only; do not initialise the solver or advance time.
    problem = VortexFilamentProblem(checkpoint, CASE.tsim, params)
    @assert problem.tspan[2] > problem.tspan[1]
    println("Restart checkpoint: ", CASE.restart)
    println("Simulation time span: ", problem.tspan)
    println("Restart step: ", checkpoint.time.nstep, "; points: ", sum(length, checkpoint.fs))
else
    println("Simulation time span: ", (0.0, CASE.tsim))
    println("Initial points: ", CASE.nrings * ceil(Int, 2π * (2π/6) / (Ls[1]/CASE.Nres)))
end

println("Setup check passed; no simulation was started.")
println("Julia: ", VERSION, "; VortexPasta: ", pkgversion(VortexPasta))
println("Configuration: ", CASE)
println("Diagnostics: basic statistics, energy/helicity spectra, checkpoints; flux/transfer matrix disabled.")
