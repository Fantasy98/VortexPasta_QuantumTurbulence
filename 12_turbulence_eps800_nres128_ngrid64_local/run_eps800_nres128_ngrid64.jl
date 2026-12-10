# Local CPU setup derived from ../inbox/run_eps800_d8.jl.
# Start using ./run.sh; inspect dependencies without a simulation using ./run.sh --check.

using VortexPasta
using VortexPasta.Filaments
using VortexPasta.Filaments: Vec3
using VortexPasta.FilamentIO
using VortexPasta.PredefinedCurves
using VortexPasta.BiotSavart
using VortexPasta.Forcing
using VortexPasta.Timestepping
using VortexPasta.Timestepping: VortexFilamentSolver
using VortexPasta.Diagnostics: Diagnostics
using Rotations: Rotations
using StableRNGs: StableRNG
using TimerOutputs
using ThreadPinning: ThreadPinning
using InteractiveUtils: InteractiveUtils
using FFTW: FFTW

const BACKEND = CPU()

# Edit this block to change the local case. Nres sets the filament spacing.
# This is a tuple of parameters, which is like a constant value CLASS object in Python. 
# When using it, you can just do CASE.Nres, CASE.Ngrid, etc. to access the values.
const CASE = (;
    Nres=128,
    Ngrid=64,
    nrings=256,
    ε_target=800.0,
    # Continue run 2 from t = 0.048 to total t = 0.2. tsim is ADDITIONAL time.
    tsim=0.2 - 0.048,
    nrun=3,
    # Absolute path remains valid when run.sh copies this script to a new directory.
    restart="/home/yuninw/codes/simulations/vortexPasta/12_turbulence_eps800_nres128_ngrid64_local/runs/run_20261203T193116Z_6Vi3Us/checkpoints/checkpoint_3569.vtkhdf",
    dt_checkpoint=0.004,
    dt_spectra=0.0005,
)

# [YW] A function for Pinning the threads to cores (or affinity mask) for better performance on HPC clusters.
function configure_threads()
    InteractiveUtils.versioninfo()
    if haskey(ENV, "SLURM_JOB_ID") || haskey(ENV, "OAR_JOB_ID")
        ThreadPinning.pinthreads(:affinitymask)
    else
        ThreadPinning.pinthreads(:cores)
    end
    ThreadPinning.threadinfo()
    flush(stdout) # Print thread info to stdout and stderr for debugging purposes
    flush(stderr) # Print thread info to stdout and stderr for debugging purposes
end

# [YW]  abstract type for defining IC 
# VFMInitialCondition is generic type
# `abstract type` starts the definition, and `end` ends it. 
abstract type VFMInitialCondition end

# Introduces a type of parameter named T (abbreviation for "type parameter") 
# that can be used to specify the type of the radius R in the SingleRing struct.
@kwdef struct SingleRing{T} <: VFMInitialCondition
    ```
    Defining the SingleRing Struct is a type of VFMInitialCondition.
    Validate by 
        ring isa VFMInitialCondition
    ```
    R::T # Means that the field R is of type T, which can be any type (e.g., Float64, Int, etc.) specified when creating an instance of SingleRing.
end

# `ring` is of SingleRing type, and the function generates a vector of filaments based on the ring's properties.
function generate_filaments(ring::SingleRing; Ls, l_res, method)
    (; R,) = ring # Destructuring assignment to extract the radius R from the ring object
    T = eltype(Ls) # Get the element type of Ls (e.g., Float64, Int, etc.) and assign it to T
    N = ceil(Int, 2π * R / l_res)
    S = define_curve(Ring(); translate=Ls ./ 2, scale=R)
    f = Filaments.init(S, ClosedFilament{T}, N, method)
    [f]
end

@kwdef struct RandomRings{T} <: VFMInitialCondition
    nrings::Int
    R::T
end

function generate_filaments(rings::RandomRings; Ls, l_res, method)
    (; nrings, R,) = rings
    rng = StableRNG(42)
    N = ceil(Int, 2π * R / l_res)
    map(1:nrings) do _
        T = eltype(Ls)
        translate = Ls .* rand(rng, Vec3{T})
        rotate = rand(rng, Rotations.QuatRotation)
        S = define_curve(Ring(); scale=R, translate, rotate)
        Filaments.init(S, ClosedFilament{T}, N, method)
    end
end

struct LinesZ <: VFMInitialCondition end

function generate_filaments(::LinesZ; Ls, l_res, method)
    T = eltype(Ls)
    S = define_curve(PeriodicLine(r=t -> T(0.01) * cispi(2t)); translate=Ls ./ (4, 4, 2), scale=Ls)
    N = ceil(Int, Ls[3] / l_res)
    f1 = Filaments.init(S, ClosedFilament{T}, N, method)
    f2 = copy(f1)
    nodes(f2) .+= Ref(Vec3{T}(0.5, 0.5, 0) .* Ls)
    f3 = Filaments.similar_filament(f1; offset=(-Filaments.end_to_end_offset(f1)))
    nodes(f3) .= reverse(nodes(f1)) .+ Ref(Vec3{T}(0.5, 0, 0) .* Ls)
    f4 = Filaments.similar_filament(f1; offset=(-Filaments.end_to_end_offset(f1)))
    nodes(f4) .= reverse(nodes(f1)) .+ Ref(Vec3{T}(0, 0.5, 0) .* Ls)
    fs = [f1, f2, f3, f4]
    map(update_coefficients!, fs)
    fs
end

struct LinesXYZ <: VFMInitialCondition end

function generate_filaments(::LinesXYZ; Ls, l_res, method)
    T = eltype(Ls)
    N = ceil(Int, Ls[3] / l_res)  # TODO: update for non-cubic domains
    # Order of application: scale -> rotate -> translate
    scale = Ls  # all curves are scaled equally
    eight = 1/8
    curves = (;
        Sz_pos=define_curve(PeriodicLine(); scale, translate=Ls .* (5eight, 5eight, 0.5), orientation=+1),
        Sz_neg=define_curve(PeriodicLine(); scale, translate=Ls .* (1eight, 1eight, 0.5), orientation=-1),
        Sx_pos=define_curve(PeriodicLine(); scale, rotate=Rotations.RotY(+π / 2), translate=Ls .* (0.5, 3eight, 1eight)),
        Sx_neg=define_curve(PeriodicLine(); scale, rotate=Rotations.RotY(-π / 2), translate=Ls .* (0.5, 7eight, 5eight)),
        Sy_pos=define_curve(PeriodicLine(); scale, rotate=Rotations.RotX(+π / 2), translate=Ls .* (3eight, 0.5, 3eight)),
        Sy_neg=define_curve(PeriodicLine(); scale, rotate=Rotations.RotX(-π / 2), translate=Ls .* (7eight, 0.5, 7eight)),
    )
    collect(map(S -> Filaments.init(S, ClosedFilament{T}, N, method), values(curves)))
end

@kwdef struct TrefoilKnot{T} <: VFMInitialCondition
    R::T
end

function generate_filaments(trefoil::TrefoilKnot; Ls, l_res, method, kws...)
    (; R,) = trefoil
    N = ceil(Int, 4π * R / l_res)  # TODO: what's the total trefoil length?
    T = eltype(Ls)
    S = define_curve(TrefoilKnot(); translate=Ls ./ 2, scale=R)
    [Filaments.init(S, ClosedFilament{T}, N, method; kws...)]
end

struct TaylorGreen <: VFMInitialCondition end

# This TG velocity field is shifted by π/2 in all directions wrt the standard definition.
# (This basically means the transformation cos → -sin, sin → cos)
function taylor_green_velocity(x, y, z)
    sx, cx = sincos(x)
    sy, cy = sincos(y)
    sz = sin(z)
    Vec3(
        cx * sy * sz,
        -sx * cy * sz,
        0,
    )
end

taylor_green_velocity(x⃗::Vec3) = taylor_green_velocity(Tuple(x⃗)...)

function generate_taylor_green_vortices(N, dτ; z=π/2, R=π/4, method)
    map(1:N) do n
        t = 2 * (n + 1/2) / N
        s, c = sincospi(t)
        r⃗ = R * Vec3(c, s, 0)
        x⃗ = Vec3(π, π, z) + r⃗
        ωf = Filaments.curl(taylor_green_velocity)
        f = Filaments.from_vector_field(
            ClosedFilament, ωf, x⃗, dτ, method;
            max_steps=1000,
            nsubsteps=16,
            redistribute=true,
        )
        # dist = Filaments.distance_to_field(ωf, f)
        # @show dist
        # @assert dist < 2e-3
        f
    end
end

function generate_filaments(::TaylorGreen; Ls, l_res, method,)
    # Generate temporary vortices just to initialise the vector of filaments `fs`
    fs = generate_taylor_green_vortices(8, l_res; z=1π/2, R=1π/8, method)
    empty!(fs)  # now it's empty!

    ℓ = 2 * l_res  # typical distance between vortices
    R₁ = ℓ         # radius associated to first layer of vortices
    N₁ = 8         # number of vortices in first layer (→ distance = 2πℓ/N ∼ ℓ)

    for i ∈ 1:1000
        R = i * R₁
        N = i * N₁
        # @assert R < π / 2
        if R > π/2 - R₁  # too large "radius" → too small vortex rings
            break
        end
        for j ∈ (1, 3)
            z = j * π / 2
            fs_ij = generate_taylor_green_vortices(N, l_res; z, R, method)
            append!(fs, fs_ij)
        end
    end

    fs
end

## ==================================================================================================== ##

function spectrum_to_text!(io, ks, Eks...)
    for i in eachindex(ks, Eks...)
        Ek = map(E -> E[i], Eks)
        join(io, (ks[i], Ek...), '\t')
        println(io)
    end
    nothing
end

# This is based on the Diagnostics.energy_flux() implementation.
function coarse_grained_velocity_on_vortices!(vs_filtered, iter::VortexFilamentSolver, kcut::Real)
    cache = iter.cache_bs.longrange
    (; wavenumbers, state,) = BiotSavart.get_longrange_field_fourier(cache)
    @assert state.quantity == :velocity
    @assert state.smoothing_scale == 0
    callback = Diagnostics.DropLargeWavenumbers(kcut, wavenumbers)
    BiotSavart.interpolate_to_physical!(callback, cache)
    BiotSavart.copy_long_range_output!(vs_filtered, cache)
    vs_filtered
end

function run_simulation(
    params::ParamsBiotSavart{T};
    tsim=one(T), forcing,
    dissipation=NoDissipation(),
    dt_checkpoint=tsim / 100,
    dt_spectra=dt_checkpoint,
    statsdir::AbstractString="stats",
    method=QuinticSplineMethod(),
    mode=VortexPasta.Timestepping.DefaultMode(),
    dt_factor=0.5,
    scheme=RK4(),
    initial_condition::VFMInitialCondition,
    restart=nothing,
    nrun=1,
    l_res,  # line resolution
) where {T}
    (; Ls,) = params

    # Define problem
    if restart === nothing  # starting from t = 0
        @info "Starting from initial condition" initial_condition
        checkpoint = nothing
        # Define filaments
        prob = let fs = generate_filaments(initial_condition; Ls, l_res, method)
            VortexFilamentProblem(fs, tsim, params)
        end
    else  # restarting from checkpoint
        @info "Restarting from checkpoint" restart
        checkpoint = load_checkpoint(restart, T, method; read_time=nrun > 1)  # restart from t = 0 if nrun == 1
        prob = VortexFilamentProblem(checkpoint, tsim, params)
        @assert prob.tspan[1] == 0 || nrun > 1
    end
    println('\n', prob)

    time = Ref{T}()
    deltat = Ref{T}()
    vortex_length = Ref{T}()
    npoints = Ref{Int}()
    nfilaments = Ref{Int}()
    timestep = Ref{Int}()
    energy = Ref{T}()
    helicity = Ref{T}()
    reconnection_rate = Ref{T}()  # number of reconnections per unit time
    reconnection_passes = Ref(0)
    ε_forcing = Ref{T}()
    ε_smallscale = Ref{T}()
    ε_dissipation = Ref{T}()
    tsf = TimeSeriesFile()

    t_save_next_checkpoint = Ref(prob.tspan[1])
    t_save_next_spectra = Ref(prob.tspan[1])
    if restart !== nothing
        t_save_next_checkpoint[] += dt_checkpoint
        t_save_next_spectra[] += dt_spectra
    end

    checkpointdir = "checkpoints"
    mkpath(checkpointdir)
    specdir = joinpath(statsdir, "spectra")
    mkpath(statsdir)
    mkpath(specdir)
    statsfiles = (
        "$statsdir/energy.dat" => energy,
        "$statsdir/helicity.dat" => helicity,
        "$statsdir/injection_forcing.dat" => ε_forcing,
        "$statsdir/transfer_smallscale.dat" => ε_smallscale,
        "$statsdir/dissipation.dat" => ε_dissipation,
        "$statsdir/reconnection_rate.dat" => reconnection_rate,
        "$statsdir/reconnection_passes_per_timestep.dat" => reconnection_passes,
        "$statsdir/time.dat" => time,
        "$statsdir/deltat.dat" => deltat,
        "$statsdir/timestep.dat" => timestep,
        "$statsdir/vortex_length.dat" => vortex_length,
        "$statsdir/number_of_points.dat" => npoints,
        "$statsdir/number_of_filaments.dat" => nfilaments,
    )

    accumulated_stats_file = joinpath(statsdir, "accumulated_stats.dat")
    if !isfile(accumulated_stats_file)
        open(accumulated_stats_file, "w") do io
            print(io, "# (1) step  (2) time  (3) filaments_removed_count  (4) filaments_removed_length  (5) reconnection_count  (6) reconnection_length_loss  (7) reconnection_passes\n")
        end
    end

    # Create empty files (removing existing data)
    if restart === nothing
        foreach(splat((fname, _) -> open(_ -> nothing, fname, "w")), statsfiles)
    end

    time[] = 0
    nreconnect_prev = Ref(0)  # number of reconnections up to previous timestep
    nreconnect_passes_prev = Ref(0)

    if checkpoint !== nothing
        time[] = checkpoint.time.t
        nreconnect_prev[] = checkpoint.stats.reconnection_count
        nreconnect_passes_prev[] = checkpoint.stats.reconnection_passes
    end

    function callback(iter)
        local (; fs, vs, vL, t, forcing, dissipation, nstep, to,) = iter
        local is_first_timestep = t == iter.prob.tspan[1]  # true if initial timestep or right after restart
        local quad = GaussLegendre(3)

        let stats = iter.stats
            nreconnect = stats.reconnection_count
            npasses = stats.reconnection_passes
            rec_rate = (nreconnect - nreconnect_prev[]) / (t - time[])
            reconnection_rate[] = (t == time[]) ? zero(rec_rate) : rec_rate
            nreconnect_prev[] = nreconnect
            reconnection_passes[] = npasses - nreconnect_passes_prev[]
            nreconnect_passes_prev[] = npasses
        end

        time[] = t
        deltat[] = iter.dt
        npoints[] = sum(length, iter.fs)
        nfilaments[] = length(iter.fs)
        timestep[] = nstep

        just_after_restart = is_first_timestep && (restart !== nothing)
        is_last_timestep = isapprox(t, iter.prob.tspan[2])

        if just_after_restart || !can_compute_diagnostics(iter)
            return nothing  # do nothing else
        end

        @timeit to "Basic diagnostics" begin
            local Lvort = Diagnostics.filament_length(iter; quad)
            local V = prod(iter.prob.p.Ls)
            local ℓ = sqrt(V / Lvort)
            local E = Diagnostics.kinetic_energy(iter; quad)
            local H = Diagnostics.helicity(iter; quad)
            local ε_inj = if hasproperty(iter, :vf)
                Diagnostics.energy_injection_rate(iter, iter.vf; quad)
            else
                zero(E)
            end
            local ε_diss = if hasproperty(iter, :vdiss)
                -Diagnostics.energy_injection_rate(iter, iter.vdiss; quad)
            else
                zero(E)
            end
            local ε_inf = -Diagnostics.energy_injection_rate(iter, CurvatureVector(); quad)

            vortex_length[] = Lvort
            energy[] = E
            helicity[] = H
            ε_forcing[] = ε_inj
            ε_dissipation[] = ε_diss
            ε_smallscale[] = ε_inf
        end

        @show nstep, t, Lvort, E, npoints[]
        flush(stdout)
        flush(stderr)
        for (fname, ref) in statsfiles
            open(io -> println(io, ref[]), fname, "a")
        end

        # Write accumulated stats (iter.stats)
        let stats = iter.stats
            open(accumulated_stats_file, "a") do io
                println(
                    io,
                    nstep,
                    '\t', t,
                    '\t', stats.filaments_removed_count,
                    '\t', stats.filaments_removed_length,
                    '\t', stats.reconnection_count,
                    '\t', stats.reconnection_length_loss,
                    '\t', stats.reconnection_passes,
                )
            end
        end

        open(io -> println(io, iter.to), "timer_last_run$(nrun).txt", "w")  # write current timer to file

        if !just_after_restart && (t ≥ t_save_next_spectra[] || is_last_timestep)
            t_save_next_spectra[] += dt_spectra

            # Compute and save energy spectra
            ks, Ek, Hk = @timeit to "Energy + helicity spectrum" let
                local ks, Ek = Diagnostics.energy_spectrum(iter)
                local _, Hk = Diagnostics.helicity_spectrum(iter)
                ks, Ek, Hk
            end

            open("$specdir/energy_spectrum_$nstep.dat", "w") do io
                println(io, "# nstep = $nstep, t = $t")
                println(io, "# (1) k\t(2) E(k)\t(3) H(k)")
                spectrum_to_text!(io, ks, Ek, Hk)
            end

            # Note: integral lengthscale requires energy spectrum
            let Lint = Diagnostics.integral_lengthscale(ks, Ek, E, Lvort, iter)
                local outfile = "$statsdir/integral_lengthscale.dat"
                if !isfile(outfile)
                    open(outfile, "w") do io
                        println(io, "# (1) nstep\t(2) time\t(3) integral lengthscale")
                    end
                end
                open(outfile, "a") do io
                    println(io, nstep, '\t', t, '\t', Lint)
                end
            end

            # Fluxes and the shell-transfer matrix are omitted for this cheap local case.
        end

        if !just_after_restart && (t ≥ t_save_next_checkpoint[] || is_last_timestep)
            t_save_next_checkpoint[] += dt_checkpoint
            # local vs_cg = similar(vs)::AbstractVector{<:AbstractFilament}
            # local k_cg = 4.1
            # @timeit to "Coarse-grained velocity on vortices" begin
            #     coarse_grained_velocity_on_vortices!(vs_cg, iter, k_cg)
            #     for (v, f) in zip(vs_cg, fs)
            #         Filaments.update_coefficients!(v; knots = Filaments.knots(f))  # just in case we need to interpolate
            #     end
            # end
            # Compute coarse-grained vorticity and save checkpoint
            local bname = "checkpoint_$(nstep).vtkhdf"
            local ωs_ℓ = similar(vs)
            @timeit to "Coarse-grained vorticity" let cache = iter.cache_bs
                BiotSavart.to_coarse_grained_vorticity!(cache.longrange, ℓ)
                BiotSavart.interpolate_to_physical!(cache.longrange)       # interpolate to vortex positions (result stored in the cache)
                BiotSavart.copy_long_range_output!(ωs_ℓ, cache.longrange)  # copy results from cache to output array
            end
            @timeit to "Save checkpoint" cd(checkpointdir) do
                save_checkpoint(bname, iter; refinement=1) do io
                    # io["UnitTangent"] = UnitTangent()
                    # io["CurvatureVector"] = CurvatureVector()
                    # io["Torsion"] = TorsionScalar()  # this requires QuinticSplineMethod
                    io["vs"] = iter.vs
                    # io["vs_cg (k < $k_cg)"] = vs_cg
                    io["vL"] = iter.vL
                    if hasproperty(iter, :vf)
                        io["v_forcing"] = iter.vf
                    end
                    if hasproperty(iter, :vdiss)
                        io["v_dissipation"] = iter.vdiss
                    end
                    io["vorticity_ell"] = ωs_ℓ
                end
                let linkname = "checkpoint_last_run$(nrun).vtkhdf"
                    rm(linkname; force=true)
                    symlink(bname, linkname)
                end
                tsf[t] = bname
                save("simulation_run$(nrun).vtkhdf.series", tsf)
            end
        end

        nothing
    end

    # Minimal distance between vortex points
    l_min = T(0.75 * l_res)

    dt_kw = BiotSavart.kelvin_wave_period(params, l_min)
    dt = dt_factor * dt_kw  # not really used if adaptivity is enabled

    # Temporal adaptivity criterion (ensures stability)
    adaptivity = AdaptBasedOnSegmentLength(dt_factor) | AdaptBasedOnVelocity(0.5 * l_min)

    # Refinement criterion: make sure the distance between vortex points is in [l_min, 2 * l_min)
    refinement = RefineBasedOnSegmentLength(l_min)

    # Reconnection criterion: reconnect below a distance l_min
    reconnect = ReconnectFast(l_min; max_passes=10)

    iter = init(
        prob, scheme;
        dtmin=1e-9,
        dt, refinement,
        forcing, dissipation, adaptivity, reconnect,
        # fold_periodic = true,
        # step_diagnostics = 10,
        # step_reconnect = 10,
        # step_refinement = 10,
        callback,
        mode,
    )

    println('\n', iter)
    flush(stdout)

    reset_timer!(iter.to)  # avoid including compilation time + allocations in timings
    solve!(iter)
    println(iter.to)

    iter
end

function main()
    Ls = (2π, 2π, 2π)  # domain dimensions

    # Cut-off distance for short-range interactions.
    # This controls performance!!
    # Decrease this if the short-range part takes too much time compared to the long-range part.
    # This should also be decreased if the number of vortex points increases (e.g. by
    # increasing the energy injection rate).
    # rcut = min(Ls...) * 0.014
    Ngrid = CASE.Ngrid
    Ns = (1, 1, 1) .* Ngrid

    T = eltype(Ls)
    # splitting = GaussianSplitting(; Ls, β = 3.5, Ns)   # ~1e-6 accuracy
    splitting = KaiserBesselSplitting(; Ls, β=14, Ns)  # ~1e-6 accuracy (allows smaller rcut than GaussianSplitting)
    params = ParamsBiotSavart(
        T;
        Γ=1.0,   # vortex circulation
        a=1e-7,  # vortex core radius
        Δ=1/2,   # vortex core parameter
        splitting,
        backend_short=CellListsBackend(BACKEND, 2),
        backend_long=NonuniformFFTsBackend(BACKEND; σ=T(1.5), m=HalfSupport(4), fftw_flags=FFTW.ESTIMATE),
        quadrature=GaussLegendre(3),
        quadrature_near_singularity=GaussLegendre(3),
        lia_segment_fraction=0.2,
    )
    println(params)

    # Initial condition if restart = nothing
    initial_condition = RandomRings(nrings=CASE.nrings, R=2π/6)
    # initial_condition = TaylorGreen()

    # ================================================================================ #
    # Initial condition
    # ================================================================================ #

    # Configured in CASE above. nrun > 1 preserves checkpoint time and step count.
    # For a fresh initial condition, use restart = nothing and nrun = 1 in CASE.
    nrun = CASE.nrun
    restart = CASE.restart

    # ================================================================================ #
    # Forcing / energy injection term
    # ================================================================================ #

    # forcing = NoForcing()

    # Forcing based on normal fluid at large scales
    # vn = FourierBandVectorField(undef, params.Ls; kmin = 0.5, kmax = 2.5)
    # forcing = FourierBandForcing(vn; α = 1.0, filtered_vorticity = false)

    # Forcing based on Biot-Savart energetics at large scale
    ε_target = CASE.ε_target
    forcing = FourierBandForcingBS(; kmin=0.5, kmax=2.5, ε_target, modify_length=false)

    # Line resolution (= number of points for a straight filament) -- correlated with energy injection rate!
    Nres = CASE.Nres

    # ================================================================================ #
    # Energy dissipation term
    # ================================================================================ #

    dissipation = NoDissipation()

    # kdiss = 64.0
    # dissipation = SmallScaleDissipationBS(; kdiss, α = 1e-3)

    # dissipation = DissipationBS(α = 1e-3)  # this dissipates at all scales (but mostly at small ones)

    # ================================================================================ #
    # Other parameters
    # ================================================================================ #

    tsim = CASE.tsim
    dt_checkpoint = CASE.dt_checkpoint
    dt_spectra = CASE.dt_spectra  # energy/helicity spectra; no flux/transfer matrix

    method = QuinticSplineMethod()  # line discretisation method
    l_res = Ls[1] / Nres            # actual line resolution

    scheme = RK4()   # temporal scheme
    # scheme = Strang(RK4(), Midpoint(); nsubsteps = 1)
    dt_factor = 0.4  # timestep dt is proportional to this

    statsdir = "stats"  # directory where stats will be saved
    mkpath(statsdir)

    # ================================================================================ #
    # Launch simulation
    # ================================================================================ #

    run_simulation(params; scheme, restart, nrun, tsim, dt_factor, statsdir, dt_checkpoint, dt_spectra, initial_condition, forcing, dissipation, l_res, method)

    nothing
end

if abspath(PROGRAM_FILE) == @__FILE__
    configure_threads()
    main()
end
